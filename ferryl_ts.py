#!/usr/bin/env python3
"""
ferryl_ts.py: LaboratorioLeo Step 3c follow-up. Verified transition states for H-atom abstraction
by ferryl, [Fe(IV)O(H2O)5]2+ (quintet), from
  taurine zwitterion C-S  (the site bacterial TauD attacks),
  taurine zwitterion C-N,
  lysine model (n-butylammonium) C-N,
plus a BENCHMARK: ferryl + acetone (pure H-atom transfer in experiment, Pestovsky & Bakac),
so computed barriers can be checked against a measured rate before they are trusted.

Plan: claude/step3c-ferryl-cs-plan.md.  Reuses step3c_survey.py (same folder) for all chemistry
helpers: B3LYP/def2-SVP, density fitting, IEF-PCM water, quasi-RRHO thermochemistry.

What each system gets (all B3LYP/def2-SVP, IEF-PCM water, 2S=4):
  rc   reactant complex: unconstrained minimisation from the lowest scan point before the peak
  ts   transition state: analytic Hessian at the scan peak -> geomeTRIC TS search (Hessian read from
       file, so no finite differences) -> analytic Hessian at the TS -> verification
       (exactly one imaginary mode, >= 50% of it on C/H/O(oxo), |nu| >= 300 cm-1)
  plus separated reactants (substrate and ferryl optimised in PCM, with frequencies).
Barriers reported: dE(TS - RC) and dG(TS - separated reactants) at 25 and 121 C, 1 M; k(121 C) with the
number of equivalent H on the attacked carbon as the statistical factor.

Usage (on pka-study, in ~/ next to step3c_survey.py, with ~/qenv activated):
  python3 ferryl_ts.py --src step3c_q3a --out ferryl_ts --dry-run
  nohup python3 ferryl_ts.py --src step3c_q3a --out ferryl_ts > ferryl_ts.log 2>&1 &   # shuts VM down at the end
  python3 ferryl_ts.py --src step3c_q3a --out ferryl_ts --summarize --exp-k-acetone <k at 25 C, M-1 s-1>
  touch ferryl_ts/STOP        # graceful stop: finish running jobs, summarise, shut down
  python3 ferryl_ts.py --self-test    # unit tests, no DFT, seconds
  python3 ferryl_ts.py --smoke --out smoke_fts   # tiny STO-3G run of every code path (benchmark system only)
Resuming: rerun the same command; finished jobs are skipped.
"""
import argparse
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import step3c_survey as S   # noqa: E402

VERSION = "1.0 (2026-12-17)"
KCAL = S.HARTREE2KCAL

# acetone (benchmark substrate); geometry is re-optimised in PCM before use
ACETONE = [("C", 0.000, 0.000, 0.180), ("O", 0.000, 0.000, 1.400), ("C", 1.290, 0.000, -0.600),
           ("C", -1.290, 0.000, -0.600), ("H", 1.240, 0.000, -1.690), ("H", 1.860, 0.890, -0.290),
           ("H", 1.860, -0.890, -0.290), ("H", -1.240, 0.000, -1.690), ("H", -1.860, 0.890, -0.290),
           ("H", -1.860, -0.890, -0.290)]

# system: substrate, site, charge of complex, equivalent H on the attacked carbon
SYSTEMS = {
    "taurine_zw_CS": {"sub": "taurine_zw", "site": "CS", "nH": 2, "scan": True},
    "taurine_zw_CN": {"sub": "taurine_zw", "site": "CN", "nH": 2, "scan": True},
    "butylammonium_CN": {"sub": "butylammonium", "site": "CN", "nH": 2, "scan": True},
    "acetone_bench": {"sub": "acetone", "site": "CH3", "nH": 6, "scan": False},
}
SUB_CHARGE = {"taurine_zw": 0, "butylammonium": 1, "acetone": 0, "taurine_anion": -1, "butylamine": 0}
FERRYL_Q, FERRYL_2S = 2, 4
SEED_D_XH, SEED_D_CH = 1.30, 1.25     # acetone TS guess (typical ferryl HAT TS)


# ============================================================================================
# geometry helpers
# ============================================================================================
def acetone_geom():
    return [a[0] for a in ACETONE], np.array([a[1:] for a in ACETONE], float)


def sub_start_geom(name, src):
    """Substrate start geometry: the survey's PCM optimum if available, else the raw builder."""
    if name == "acetone":
        return acetone_geom()
    if src:
        o = S.load_opt(src, name, 0)
        if o:
            return o["syms"], np.array(o["xyz"])
    return S.geom(name)


def ferryl_start_geom(src):
    if src:
        o = S.load_opt(src, "B_ferryl", FERRYL_2S)
        if o:
            return o["syms"], np.array(o["xyz"])
    return S.build_fe_complex(["O", "H2O", "H2O", "H2O", "H2O", "H2O"])


def methyl_site(syms, xyz):
    """Acetone: a methyl carbon and its most exposed H."""
    for i, s in enumerate(syms):
        if s == "C":
            hs = [j for j in S.neighbours(syms, xyz, i) if syms[j] == "H"]
            if len(hs) == 3:
                heavy = [k for k, t in enumerate(syms) if t != "H" and k != i]
                return i, max(hs, key=lambda h: min(np.linalg.norm(xyz[h] - xyz[k]) for k in heavy))
    raise ValueError("no methyl carbon")


def build_complex(sub_geom, fer_geom, c, h, d_xh, d_ch=None):
    """Ferryl oxo on the C-H axis at d(O...H) = d_xh; optionally stretch C-H to d_ch first."""
    ss, sx = sub_geom[0], np.array(sub_geom[1], float).copy()
    rs, rx = fer_geom
    u = S.unit(sx[h] - sx[c])
    if d_ch is not None:
        sx[h] = sx[c] + d_ch * u
    x_idx = next(i for i, s in enumerate(rs) if s == "O" and not S.neighbours(rs, rx, i))
    placed = S.place_fragment(rs, rx, x_idx, sx[h] + d_xh * u, sx[h], S.RAD_TARGET_ANGLE["ferryl"], sx,
                              env_skip=(h,))
    syms, xyz = list(ss) + list(rs), np.vstack([sx, placed])
    groups = {"substrate": list(range(len(ss))), "radical": list(range(len(ss), len(syms))),
              "Fe": [syms.index("Fe")]}
    return syms, xyz, groups, {"C": c, "H": h, "X": len(ss) + x_idx}


def pick_peak(E):
    """Index of the highest interior local maximum (ignores an edge maximum, e.g. the C-S scan whose
    first point lies above an ion-pair rearrangement). None if there is no interior local maximum."""
    cand = [k for k in range(1, len(E) - 1) if E[k] >= E[k - 1] and E[k] >= E[k + 1]]
    return max(cand, key=lambda k: E[k]) if cand else None


def pick_rc(E, peak):
    """Lowest point before the peak (start for the reactant-complex minimisation)."""
    return min(range(0, peak), key=lambda k: E[k]) if peak and peak > 0 else 0


def hessian_matrix(h):
    """PySCF (natm, natm, 3, 3) Hessian -> (3N, 3N) Cartesian matrix in Hartree/Bohr^2 (geomeTRIC format)."""
    n = h.shape[0]
    return np.asarray(h).transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)


# ============================================================================================
# jobs
# ============================================================================================
def build_jobs(cfg):
    jobs = [{"id": "ferryl", "kind": "minfreq", "what": "ferryl", "deps": []}]
    subs = sorted({SYSTEMS[s]["sub"] for s in cfg["systems"]})
    for sub in subs:
        jobs.append({"id": f"sub:{sub}", "kind": "minfreq", "what": sub, "deps": []})
    for s in cfg["systems"]:
        sysd = SYSTEMS[s]
        if sysd["scan"]:
            jobs.append({"id": f"rc:{s}", "kind": "rc", "system": s, "deps": []})
            jobs.append({"id": f"ts:{s}", "kind": "ts", "system": s, "deps": []})
        else:
            dep = [f"sub:{sysd['sub']}", "ferryl"]
            jobs.append({"id": f"seed:{s}", "kind": "seed", "system": s, "deps": dep})
            jobs.append({"id": f"rc:{s}", "kind": "rc", "system": s, "deps": dep})
            jobs.append({"id": f"ts:{s}", "kind": "ts", "system": s, "deps": [f"seed:{s}"]})
    return jobs


def job_dir(out, jid):
    return os.path.join(out, "jobs", jid.replace(":", "__"))


def read_result(out, jid):
    p = os.path.join(job_dir(out, jid), "result.json")
    return json.load(open(p)) if os.path.exists(p) else None


def scan_data(cfg, system):
    sysd = SYSTEMS[system]
    p = os.path.join(cfg["src"], "jobs", f"scanC__{sysd['sub']}__{sysd['site']}__ferryl__4", "result.json")
    if not os.path.exists(p):
        p = p.replace("result.json", "partial.json")
    st = json.load(open(p))
    if not st.get("points"):
        raise RuntimeError(f"no scan points in {p}")
    return st


def seed_geometries(cfg, system, out):
    """(syms, xyz_rc_start, xyz_ts_start, groups, meta, charge)."""
    sysd = SYSTEMS[system]
    if sysd["scan"]:
        st = scan_data(cfg, system)
        E = [p["E"] for p in st["points"]]
        peak = cfg["peak_override"].get(system)
        peak = pick_peak(E) if peak is None else peak
        if peak is None:
            raise RuntimeError(f"{system}: scan has no interior maximum")
        rc = pick_rc(E, peak)
        return (st["syms"], np.array(st["points"][rc]["xyz"]), np.array(st["points"][peak]["xyz"]),
                st["groups"], dict(st["meta"], peak_index=peak, peak_d=st["points"][peak]["d"],
                                   rc_index=rc, rc_d=st["points"][rc]["d"]), st["charge"])
    # benchmark: build from optimised substrate + ferryl
    so = read_result(out, f"sub:{sysd['sub']}")
    fo = read_result(out, "ferryl")
    sg = (so["syms"], np.array(so["xyz"]))
    fg = (fo["syms"], np.array(fo["xyz"]))
    c, h = methyl_site(*sg)
    syms, xyz_rc, groups, meta = build_complex(sg, fg, c, h, 2.0)
    _, xyz_ts, _, _ = build_complex(sg, fg, c, h, SEED_D_XH, SEED_D_CH)
    return syms, xyz_rc, xyz_ts, groups, meta, SUB_CHARGE[sysd["sub"]] + FERRYL_Q


def scf_at(syms, xyz, charge, spin2, cfg, log, dm0=None, stab=True):
    mol = S.make_mol(syms, xyz, charge, spin2, cfg["basis"], log)
    mf = S.make_mf(mol, "B3LYP", "pcm", cfg)
    mf = S.run_scf(mf, dm0)
    if stab and dm0 is None and cfg["stability"]:
        mf, _ = S.stabilize(mf)
    return mol, mf


def fragment_guess(syms, xyz, q, groups, cfg, log):
    """Block-diagonal UKS density from separate SCFs of the substrate (closed shell) and the ferryl (quintet)
    at the complex geometry. Atoms are ordered substrate first, then ferryl, so the AO blocks line up.
    A cold start on the combined complex can oscillate (seen in the STO-3G smoke test)."""
    ns = len(groups["substrate"])
    if list(groups["substrate"]) != list(range(ns)) or syms.index("Fe") < ns:
        raise RuntimeError("fragment guess needs substrate atoms first, then the ferryl")
    q_fer = FERRYL_Q
    _, mfs = scf_at(syms[:ns], xyz[:ns], q - q_fer, 0, cfg, log, stab=False)
    _, mff = scf_at(syms[ns:], xyz[ns:], q_fer, FERRYL_2S, cfg, log, stab=False)
    ds, df = mfs.make_rdm1(), mff.make_rdm1()
    na, nb_ = ds.shape[-1], df.shape[-1]
    dm = np.zeros((2, na + nb_, na + nb_))
    for k in range(2):
        dm[k, :na, :na], dm[k, na:, na:] = ds[k], df[k]
    return dm


def scf_complex(syms, xyz, q, groups, cfg, log):
    """SCF of a substrate-ferryl complex from a fragment guess, with the stability check."""
    mol, mf = scf_at(syms, xyz, q, FERRYL_2S, cfg, log, dm0=fragment_guess(syms, xyz, q, groups, cfg, log), stab=False)
    if cfg["stability"]:
        mf, _ = S.stabilize(mf)
    return mol, mf


def scf_via_easy(syms, xyz_easy, xyz_hard, q, groups, cfg, log):
    """Converge the SCF at a chemically simple geometry (reactant-like), then use that density as the
    guess at a stretched/TS-like geometry, where a cold start often fails (seen in the smoke test)."""
    _, mf0 = scf_complex(syms, np.array(xyz_easy), q, groups, cfg, log)
    mol, mf = scf_at(syms, xyz_hard, q, FERRYL_2S, cfg, log, dm0=mf0.make_rdm1(), stab=False)
    if cfg["stability"]:
        mf, _ = S.stabilize(mf)
    return mol, mf


def hessian_of(mol, mf, cfg):
    """Analytic Hessian. Default: gas phase at the (PCM-optimised) geometry, started from the PCM density.
    The PCM Hessian in PySCF is several times slower (measured: ferryl complex >2x and still running);
    gas-phase frequencies at solution geometries are a standard approximation, used consistently for TSs and
    separated reactants here."""
    if cfg.get("hess_solvent", "gas") == "pcm":
        return mf.Hessian().kernel()
    mfg = S.run_scf(S.make_mf(mol, "B3LYP", "gas", cfg), mf.make_rdm1())
    return mfg.Hessian().kernel()


def freq_block(mol, mf, syms, xyz, spin2, cfg, sigma=1):
    h = hessian_of(mol, mf, cfg)
    freqs, modes = S.freqs_from_hessian(mol, h)
    th = {str(T): S.thermo_qrrho(syms, xyz, freqs, T, spin2 + 1, sigma) for T in (S.T_ROOM, S.T_RETORT)}
    return h, freqs, modes, th


def run_minfreq(job, cfg, jd, log):
    """PCM optimisation + frequencies of a separated reactant (substrate or ferryl)."""
    what = job["what"]
    if what == "ferryl":
        syms, xyz = ferryl_start_geom(cfg["src"])
        q, m, sigma = FERRYL_Q, FERRYL_2S, 1
    else:
        syms, xyz = sub_start_geom(what, cfg["src"])
        q, m, sigma = SUB_CHARGE[what], 0, 1
    mol, mf = scf_at(syms, xyz, q, m, cfg, log)
    conv, mol_opt, mf_last, _ = S.opt_kernel(mf, cfg, maxsteps=cfg["maxsteps"])
    sy, x = S.mol_geom(mol_opt)
    mol, mf = scf_at(sy, x, q, m, cfg, log, dm0=mf_last.make_rdm1(), stab=False)
    _, freqs, _, th = freq_block(mol, mf, sy, x, m, cfg, sigma)
    S.write_xyz(os.path.join(jd, "final.xyz"), sy, x, f"{what} PCM opt")
    return {"status": "ok", "E": float(mf.e_tot), "converged_opt": bool(conv), "syms": sy, "xyz": x.tolist(),
            "charge": q, "spin2": m, "freqs": freqs, "n_imag": sum(f < -cfg["imag_tol"] for f in freqs),
            "thermo": th, "S2": float(mf.spin_square()[0])}


def run_seed(job, cfg, jd, log):
    """Benchmark TS guess: constrained optimisation with d(O...H) and d(C-H) fixed."""
    syms, xyz_rc, xyz, groups, meta, q = seed_geometries(cfg, job["system"], cfg["out"])
    mol, mf = scf_via_easy(syms, xyz_rc, xyz, q, groups, cfg, log)
    cons = os.path.join(jd, "constraints.txt")
    with open(cons, "w") as f:
        f.write(f"$set\ndistance {meta['H'] + 1} {meta['X'] + 1} {SEED_D_XH:.4f}\n"
                f"distance {meta['C'] + 1} {meta['H'] + 1} {SEED_D_CH:.4f}\n")
    conv, mol_opt, mf_last, _ = S.opt_kernel(mf, cfg, constraints=cons, maxsteps=cfg["maxsteps"], loose=True)
    sy, x = S.mol_geom(mol_opt)
    S.write_xyz(os.path.join(jd, "seed.xyz"), sy, x, "TS guess (constrained)")
    return {"status": "ok", "E": float(mf_last.e_tot), "converged_opt": bool(conv), "syms": sy, "xyz": x.tolist(),
            "groups": groups, "meta": meta, "charge": q}


def run_rc(job, cfg, jd, log):
    syms, xyz, _, groups, meta, q = seed_geometries(cfg, job["system"], cfg["out"])
    mol, mf = scf_complex(syms, np.array(xyz), q, groups, cfg, log)
    conv, mol_opt, mf_last, _ = S.opt_kernel(mf, cfg, maxsteps=cfg["maxsteps_rc"])
    sy, x = S.mol_geom(mol_opt)
    mol, mf = scf_at(sy, x, q, FERRYL_2S, cfg, log, dm0=mf_last.make_rdm1(), stab=False)
    d = S.diagnostics(mf, groups, FERRYL_2S, sy, x)
    res = {"status": "ok", "E": float(mf.e_tot), "converged_opt": bool(conv), "syms": sy, "xyz": x.tolist(),
           "groups": groups, "meta": meta, "charge": q, "S2": d["S2"], "spin_groups": d["spin_groups"],
           "d_CH": float(np.linalg.norm(x[meta["C"]] - x[meta["H"]])),
           "d_XH": float(np.linalg.norm(x[meta["X"]] - x[meta["H"]]))}
    if cfg["rc_freq"]:
        _, freqs, _, th = freq_block(mol, mf, sy, x, FERRYL_2S, cfg)
        res.update({"freqs": freqs, "thermo": th})
    S.write_xyz(os.path.join(jd, "rc.xyz"), sy, x, "reactant complex")
    return res


def run_ts(job, cfg, jd, log):
    system = job["system"]
    syms, xyz_rc, xyz, groups, meta, q = seed_geometries(cfg, system, cfg["out"])
    if not SYSTEMS[system]["scan"]:
        sd = read_result(cfg["out"], f"seed:{system}")
        xyz = np.array(sd["xyz"])
    S.write_xyz(os.path.join(jd, "ts_start.xyz"), syms, xyz, json.dumps(meta))
    mol, mf = scf_via_easy(syms, xyz_rc, xyz, q, groups, cfg, log)
    hpath = os.path.join(jd, "hessian_start.txt")
    if not os.path.exists(hpath):
        np.savetxt(hpath, hessian_matrix(hessian_of(mol, mf, cfg)))
    conv, mol_ts, mf_last, _ = S.opt_kernel(mf, cfg, transition=True, hessian="file:" + hpath,
                                           maxsteps=cfg["maxsteps_ts"])
    sy, x = S.mol_geom(mol_ts)
    mol, mf = scf_at(sy, x, q, FERRYL_2S, cfg, log, dm0=mf_last.make_rdm1(), stab=False)
    _, freqs, modes, th = freq_block(mol, mf, sy, x, FERRYL_2S, cfg)
    imag = [(n, f) for n, f in enumerate(freqs) if f < -cfg["imag_tol"]]
    react = [meta["C"], meta["H"], meta["X"]]
    frac, nu = 0.0, None
    if imag:
        n0, nu = min(imag, key=lambda t: t[1])
        disp = (modes[n0] ** 2).sum(axis=1)
        frac = float(disp[react].sum() / disp.sum())
    verified = len(imag) == 1 and frac >= 0.5 and abs(nu) >= 300
    d = S.diagnostics(mf, groups, FERRYL_2S, sy, x)
    S.write_xyz(os.path.join(jd, "ts.xyz"), sy, x, f"TS verified={verified} nu={nu}")
    return {"status": "ok", "E": float(mf.e_tot), "converged_opt": bool(conv), "verified": verified,
            "n_imag": len(imag), "nu_imag": nu, "mode_fraction_on_C_H_X": frac, "freqs": freqs, "thermo": th,
            "syms": sy, "xyz": x.tolist(), "groups": groups, "meta": meta, "charge": q,
            "S2": d["S2"], "spin_groups": d["spin_groups"],
            "d_CH": float(np.linalg.norm(x[meta["C"]] - x[meta["H"]])),
            "d_XH": float(np.linalg.norm(x[meta["X"]] - x[meta["H"]]))}


RUNNERS = {"minfreq": run_minfreq, "seed": run_seed, "rc": run_rc, "ts": run_ts}


def worker_main(jid, out):
    cfg = json.load(open(os.path.join(out, "config.json")))
    cfg["out"] = out
    S.CFG_MEM[0] = cfg["mem_mb"]
    job = next(j for j in build_jobs(cfg) if j["id"] == jid)
    jd = job_dir(out, jid)
    os.makedirs(jd, exist_ok=True)
    log = os.path.join(jd, "pyscf.log")
    from pyscf import lib
    lib.num_threads(cfg["threads"])
    lib.param.TMPDIR = os.path.join(jd, "tmp")
    os.makedirs(lib.param.TMPDIR, exist_ok=True)
    t0 = time.time()
    try:
        res = RUNNERS[job["kind"]](job, cfg, jd, log)
    except Exception as e:
        res = {"status": "failed", "error": repr(e), "traceback": traceback.format_exc()}
    res.update({"job": jid, "wall_s": time.time() - t0, "finished": time.strftime("%Y-%m-%d %H:%M:%S")})
    S.write_json(os.path.join(jd, "result.json"), res)
    shutil.rmtree(lib.param.TMPDIR, ignore_errors=True)
    return 0 if res["status"] == "ok" else 1


# ============================================================================================
# summary
# ============================================================================================
def g_of(r, T):
    return r["E"] * KCAL + r["thermo"][str(T)]["G_corr"]


def write_summary(cfg, out):
    kT_h = lambda T: S.KB * T / S.H_PLANCK   # noqa: E731
    L = ["# Ferryl H-atom abstraction: verified transition states\n",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by ferryl_ts.py {VERSION}. B3LYP/def2-SVP, IEF-PCM water, "
         "ferryl quintet (2S=4). Energies in kcal/mol. dE(TS-RC): electronic, vs the reactant complex. "
         "dG(TS-sep): vs separated, PCM-optimised reactants, quasi-RRHO, 1 M. k includes the number of equivalent "
         "H on the attacked carbon (nH).\n",
         "| System | TS verified | nu (cm-1) | mode on C/H/O | d(C-H) / d(O-H) at TS | spin on substrate at TS | "
         "dE(TS-RC) | dG(TS-sep) 25 C | dG(TS-sep) 121 C | nH | k(121 C), M-1 s-1 |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    fer = read_result(out, "ferryl")
    rows = {}
    for s in cfg["systems"]:
        sysd = SYSTEMS[s]
        ts, rc, sub = read_result(out, f"ts:{s}"), read_result(out, f"rc:{s}"), read_result(out, f"sub:{sysd['sub']}")
        if not ts or ts.get("status") != "ok":
            L.append(f"| {s} | {(ts or {}).get('status', 'not done')} | | | | | | | | | |")
            continue
        dE = (ts["E"] - rc["E"]) * KCAL if rc and rc.get("status") == "ok" else None
        dG = {}
        if fer and fer.get("status") == "ok" and sub and sub.get("status") == "ok":
            for T in (S.T_ROOM, S.T_RETORT):
                dG[T] = g_of(ts, T) - g_of(sub, T) - g_of(fer, T)
        k = (sysd["nH"] * kT_h(S.T_RETORT) * math.exp(-dG[S.T_RETORT] / (S.R_KCAL * S.T_RETORT))
             if S.T_RETORT in dG else None)
        rows[s] = {"dE_TS_RC": dE, "dG25": dG.get(S.T_ROOM), "dG121": dG.get(S.T_RETORT), "k121": k,
                   "verified": ts["verified"]}
        nu = "-" if ts["nu_imag"] is None else f"{ts['nu_imag']:.0f}"
        L.append(f"| {s} | {'yes' if ts['verified'] else 'NO'} | {nu} | {ts['mode_fraction_on_C_H_X']:.2f} | "
                 f"{ts['d_CH']:.2f} / {ts['d_XH']:.2f} | {ts['spin_groups'].get('substrate', 0):+.2f} | "
                 f"{S.fmt(dE)} | {S.fmt(dG.get(S.T_ROOM))} | {S.fmt(dG.get(S.T_RETORT))} | {sysd['nH']} | "
                 f"{'-' if k is None else f'{k:.2e}'} |")
    # benchmark
    L.append("\n## Benchmark: ferryl + acetone (H-atom transfer only, measured at 25 C in 0.1 M HClO4)\n")
    b = rows.get("acetone_bench")
    kexp = cfg.get("exp_k_acetone")
    if b and b["dG25"] is not None and kexp:
        dG_exp = S.R_KCAL * S.T_ROOM * math.log(SYSTEMS["acetone_bench"]["nH"] * kT_h(S.T_ROOM) / kexp)
        err = b["dG25"] - dG_exp
        L.append(f"Measured k = {kexp:.3g} M-1 s-1 -> dG(exp) = {dG_exp:.1f}; computed dG = {b['dG25']:.1f}; "
                 f"error = {err:+.1f} kcal/mol.")
        if abs(err) <= 3:
            L.append("Within 3 kcal/mol: absolute barriers can be used (with this offset noted).")
        else:
            L.append("Off by more than 3 kcal/mol: use taurine-vs-lysine DIFFERENCES only, not absolute barriers "
                     f"(or shift all by {-err:+.1f} as a rough correction).")
    else:
        L.append("Not available yet (needs the acetone TS and the measured rate: rerun --summarize with "
                 "--exp-k-acetone K, K from Pestovsky & Bakac's aqueous Fe(IV) hydrogen-atom/hydride transfer study).")
    # comparison
    L.append("\n## Taurine vs lysine (same method, same ferryl)\n")
    t, l_ = rows.get("taurine_zw_CS"), rows.get("butylammonium_CN")
    if t and l_ and t["dG121"] is not None and l_["dG121"] is not None:
        ddg = t["dG121"] - l_["dG121"]
        L.append(f"dG(taurine C-S) - dG(lysine C-N) at 121 C = {ddg:+.1f} kcal/mol -> per-site rate ratio "
                 f"taurine/lysine = {math.exp(-ddg / (S.R_KCAL * S.T_RETORT)):.2g} "
                 f"(both verified: {t['verified'] and l_['verified']}).")
    else:
        L.append("Not available yet.")
    L.append("\n## Limits\n- Model ferryl is the acid-solution [Fe(IV)O(H2O)5]2+; the Fe(IV) formed at pH 6-7 "
             "was a less efficient oxidant in experiment (Bataineh, Pestovsky & Bakac, Chem. Sci. 2012).\n"
             "- Frequencies (TS check, thermal corrections) are gas-phase at the PCM geometries.\n"
             "- Implicit solvent; one conformer per complex; ferryl concentration in the can unknown.\n"
             "- A verified barrier ranks the pathway; it does not quantify taurine loss per can.\n")
    L.append("\n## Job status\n")
    for j in build_jobs(cfg):
        r = read_result(out, j["id"])
        st = r["status"] if r else "todo"
        extra = f" ({r.get('error', '')[:150]})" if r and st == "failed" else ""
        L.append(f"- `{j['id']}`: {st}{extra}")
    path = os.path.join(out, "summary.md")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")
    S.write_json(os.path.join(out, "summary.json"), rows)
    return path


# ============================================================================================
# orchestrator
# ============================================================================================
def orchestrate(cfg, out):
    jobs = build_jobs(cfg)
    by_id = {j["id"]: j for j in jobs}
    logf = open(os.path.join(out, "progress.log"), "a")

    def log(msg):
        line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()
    state = {}
    for j in jobs:
        r = read_result(out, j["id"])
        state[j["id"]] = "ok" if r and r["status"] == "ok" else "todo"
    log(f"ferryl_ts {VERSION}: {len(jobs)} jobs, {sum(v == 'ok' for v in state.values())} already done; "
        f"{cfg['workers']} workers x {cfg['threads']} threads")
    running, t0, stop, interrupted = {}, time.time(), None, False

    def on_sig(sig, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, on_sig)
    try:
        while True:
            for jid, p in list(running.items()):
                rc = p.poll()
                if rc is None:
                    continue
                del running[jid]
                r = read_result(out, jid)
                if r and r["status"] == "ok":
                    state[jid] = "ok"
                    log(f"done   {jid}  ({r.get('wall_s', 0) / 60:.1f} min)")
                else:
                    state[jid] = "failed"
                    log(f"FAILED {jid}: {(r or {}).get('error', f'exit code {rc}, no result')}")
                try:
                    write_summary(cfg, out)
                except Exception as e:
                    log(f"(summary refresh failed: {e!r})")
            for j in jobs:
                if state[j["id"]] == "todo" and any(state[d] in ("failed", "skipped") for d in j["deps"]):
                    state[j["id"]] = "skipped"
                    log(f"skip   {j['id']} (a dependency failed)")
            if os.path.exists(os.path.join(out, "STOP")) and not stop:
                stop = "STOP file"
                log("STOP file found: no new jobs; waiting for running jobs.")
            if (time.time() - t0) / 3600 > cfg["max_hours"] and not stop:
                stop = f"max wall time {cfg['max_hours']} h"
                log(f"{stop}: terminating running jobs (they restart on the next run).")
                for p in running.values():
                    p.terminate()
            if not stop:
                ready = [j for j in jobs if state[j["id"]] == "todo" and j["id"] not in running
                         and all(state[d] == "ok" for d in j["deps"])]
                ready.sort(key=lambda j: {"ts": 0, "seed": 0, "minfreq": 1, "rc": 2}[j["kind"]])
                for j in ready[: max(0, cfg["workers"] - len(running))]:
                    env = dict(os.environ, OMP_NUM_THREADS=str(cfg["threads"]), MKL_NUM_THREADS=str(cfg["threads"]),
                               OPENBLAS_NUM_THREADS=str(cfg["threads"]))
                    jd = job_dir(out, j["id"])
                    os.makedirs(jd, exist_ok=True)
                    running[j["id"]] = subprocess.Popen(
                        [sys.executable, os.path.abspath(__file__), "--worker", j["id"], "--out", out], env=env,
                        stdout=open(os.path.join(jd, "worker.out"), "a"), stderr=subprocess.STDOUT)
                    log(f"start  {j['id']}")
            if not running:
                todo = [k for k, v in state.items() if v == "todo"]
                if stop or not todo:
                    break
                if not any(all(state[d] == "ok" for d in by_id[k]["deps"]) for k in todo):
                    log(f"{len(todo)} jobs blocked.")
                    break
            time.sleep(cfg["poll_s"])
    except KeyboardInterrupt:
        interrupted = True
        log("Interrupted: terminating workers. No shutdown (rerun to resume).")
        for p in running.values():
            p.terminate()
    finally:
        try:
            log(f"Summary written: {write_summary(cfg, out)}")
        except Exception as e:
            log(f"Summary failed: {e!r}")
        counts = {}
        for v in state.values():
            counts[v] = counts.get(v, 0) + 1
        log(f"Final state: {counts}; wall {(time.time() - t0) / 3600:.2f} h")
        if not interrupted and cfg.get("shutdown_cmd"):
            log(f"Shutting down VM: {' '.join(cfg['shutdown_cmd'])}   (cancel: sudo shutdown -c)")
            subprocess.run(cfg["shutdown_cmd"], check=False)
        elif not interrupted:
            log("Not shutting down (--no-shutdown).")
        logf.close()
    return state


# ============================================================================================
# CLI, dry run, tests
# ============================================================================================
EST_H = {"minfreq_small": (0.3, 0.8), "minfreq_ferryl": (1.0, 2.5), "seed": (1.5, 3.0), "rc": (2.0, 5.0),
         "ts": (5.0, 12.0)}


def dry_run(cfg):
    jobs = build_jobs(cfg)
    print(f"ferryl_ts {VERSION}. src={cfg['src']} out={cfg['out']}; {cfg['workers']} workers x {cfg['threads']} threads")
    for s in cfg["systems"]:
        if SYSTEMS[s]["scan"]:
            try:
                st = scan_data(cfg, s)
                E = [p["E"] for p in st["points"]]
                pk = cfg["peak_override"].get(s, pick_peak(E))
                rc = pick_rc(E, pk)
                rel = [(e - E[0]) * KCAL for e in E]
                print(f"  {s:18s} scan points {len(E)}; TS seed = point {pk} (d={st['points'][pk]['d']:.2f}, "
                      f"{rel[pk]:+.1f}); RC seed = point {rc} (d={st['points'][rc]['d']:.2f}, {rel[rc]:+.1f})")
            except Exception as e:
                print(f"  {s:18s} PROBLEM reading scan: {e!r}")
        else:
            print(f"  {s:18s} benchmark: TS guess built at d(O-H)={SEED_D_XH}, d(C-H)={SEED_D_CH} (no scan)")
    lo = hi = 0.0
    print(f"\n{len(jobs)} jobs:")
    for j in jobs:
        key = ("minfreq_ferryl" if j.get("what") == "ferryl" else "minfreq_small") if j["kind"] == "minfreq" else j["kind"]
        a, b = EST_H[key]
        lo, hi = lo + a, hi + b
        r = read_result(cfg["out"], j["id"])
        print(f"  {j['id']:24s} deps={j['deps']}  est {a:.1f}-{b:.1f} h  {(r or {}).get('status', '')}")
    chain_lo = EST_H["minfreq_ferryl"][0] + EST_H["seed"][0] + EST_H["ts"][0]   # benchmark chain
    chain_hi = EST_H["minfreq_ferryl"][1] + 3 * EST_H["minfreq_small"][1] + EST_H["seed"][1] + EST_H["ts"][1]
    wall_lo, wall_hi = max(lo / cfg["workers"], chain_lo), max(hi / cfg["workers"], chain_hi)
    print(f"\nTotal {lo:.0f}-{hi:.0f} worker-hours; wall ~{wall_lo:.0f}-{wall_hi:.0f} h with {cfg['workers']} workers "
          f"(~${wall_lo * 2.33:.0f}-{wall_hi * 2.33:.0f} at $2.33/h). ROUGH: past runs took 1.6-2.9x their estimates; "
          "these ranges already allow for that.")


def default_cfg(a):
    ncpu = os.cpu_count() or 4
    try:
        mem_kb = int(next(l for l in open("/proc/meminfo") if l.startswith("MemTotal")).split()[1])
    except Exception:
        mem_kb = 16_000_000
    workers = a.workers or max(1, min(4, ncpu // 8))
    threads = a.threads or max(1, ncpu // workers)
    cfg = {"version": VERSION, "src": os.path.abspath(a.src) if a.src else None, "out": os.path.abspath(a.out),
           "systems": a.systems.split(","), "basis": "def2-SVP", "grid": 3, "stability": True,
           "workers": workers, "threads": threads, "mem_mb": int(mem_kb / 1024 * 0.75 / workers),
           "maxsteps": 100, "maxsteps_rc": 150, "maxsteps_ts": 100, "imag_tol": 30.0, "hess_solvent": a.hess_solvent, "rc_freq": a.rc_freq,
           "max_hours": a.max_hours, "poll_s": 10, "exp_k_acetone": a.exp_k_acetone,
           "peak_override": dict((kv.split("=")[0], int(kv.split("=")[1])) for kv in (a.peak or []))}
    cfg["shutdown_cmd"] = None if (a.no_shutdown or a.smoke) else ["sudo", "shutdown", "-h", "+2"]
    if a.smoke:
        cfg.update({"basis": "sto-3g", "systems": ["acetone_bench"], "maxsteps": 8, "maxsteps_rc": 4,
                    "maxsteps_ts": 4, "stability": False, "src": None, "workers": 1, "threads": ncpu})
    return cfg


def self_test():
    import unittest

    class T(unittest.TestCase):
        def test_pick_peak_matches_real_scans(self):
            k = 1 / KCAL   # profiles from step3c_q3a (kcal/mol relative to the first point), 16 Dec 2026
            cs = [0.0, -22.81, -19.98, -14.32, -10.90, -13.60, -30.20]
            cn = [0.0, 1.78, 5.03, 14.45, 15.27, 13.92, -1.12]
            ly = [0.0, 2.30, 7.56, 11.98, 11.18, 8.75, 0.41]
            self.assertEqual(pick_peak([e * k for e in cs]), 4)
            self.assertEqual(pick_rc([e * k for e in cs], 4), 1)
            self.assertEqual(pick_peak([e * k for e in cn]), 4)
            self.assertEqual(pick_rc([e * k for e in cn], 4), 0)
            self.assertEqual(pick_peak([e * k for e in ly]), 3)
            self.assertIsNone(pick_peak([0.0, -1.0, -2.0, -3.0]))

        def test_hessian_layout(self):
            n = 3
            h = np.random.default_rng(0).normal(size=(n, n, 3, 3))
            H = hessian_matrix(h)
            for a in range(n):
                for b in range(n):
                    for i in range(3):
                        for j in range(3):
                            self.assertEqual(H[3 * a + i, 3 * b + j], h[a, b, i, j])

        def test_benchmark_complex(self):
            sg = acetone_geom()
            fg = S.build_fe_complex(["O", "H2O", "H2O", "H2O", "H2O", "H2O"])
            c, h = methyl_site(*sg)
            syms, xyz, groups, meta = build_complex(sg, fg, c, h, SEED_D_XH, SEED_D_CH)
            self.assertAlmostEqual(np.linalg.norm(xyz[meta["C"]] - xyz[meta["H"]]), SEED_D_CH, places=3)
            self.assertAlmostEqual(np.linalg.norm(xyz[meta["X"]] - xyz[meta["H"]]), SEED_D_XH, places=3)
            self.assertEqual(syms[meta["X"]], "O")
            self.assertLessEqual(len(S.neighbours(syms, xyz, meta["X"])), 1)   # oxo: no bonds except maybe H in flight
            nel = sum(S.ZNUC[s] for s in syms) - (SUB_CHARGE["acetone"] + FERRYL_Q)
            self.assertEqual(nel % 2, FERRYL_2S % 2)
            d = np.linalg.norm(xyz[:10, None] - xyz[None, 10:], axis=2)
            d[meta["H"], meta["X"] - 10] = 9
            self.assertGreater(d.min(), 1.5)

        def test_jobs(self):
            cfg = {"systems": list(SYSTEMS)}
            ids = [j["id"] for j in build_jobs(cfg)]
            for must in ("ferryl", "sub:acetone", "sub:taurine_zw", "seed:acetone_bench", "ts:taurine_zw_CS",
                         "rc:butylammonium_CN"):
                self.assertIn(must, ids)
            self.assertEqual(len(ids), len(set(ids)))

        def test_summary_math(self):
            # dG(exp) from a known k: k = nH * kT/h * exp(-dG/RT)
            kT_h = S.KB * S.T_ROOM / S.H_PLANCK
            dG = 15.0
            k = 6 * kT_h * math.exp(-dG / (S.R_KCAL * S.T_ROOM))
            self.assertAlmostEqual(S.R_KCAL * S.T_ROOM * math.log(6 * kT_h / k), dG, places=6)

    r = unittest.TextTestRunner(verbosity=2).run(unittest.TestLoader().loadTestsFromTestCase(T))
    return 0 if r.wasSuccessful() else 1


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="LaboratorioLeo: ferryl H-abstraction transition states")
    p.add_argument("--src", default="step3c_q3a", help="survey folder with the ferryl scans (step3c_q3a)")
    p.add_argument("--out", default="ferryl_ts")
    p.add_argument("--systems", default=",".join(SYSTEMS))
    p.add_argument("--peak", action="append", help="override the TS seed scan point: SYSTEM=index")
    p.add_argument("--rc-freq", action="store_true", help="also frequencies for reactant complexes (+~25%% time)")
    p.add_argument("--hess-solvent", choices=["gas", "pcm"], default="gas",
                   help="Hessians in gas phase at PCM geometries (default, much faster) or full PCM")
    p.add_argument("--exp-k-acetone", type=float, help="measured k(ferryl + acetone), M-1 s-1 at 25 C")
    p.add_argument("--workers", type=int)
    p.add_argument("--threads", type=int)
    p.add_argument("--max-hours", type=float, default=36.0)
    p.add_argument("--no-shutdown", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--summarize", action="store_true")
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--worker", help=argparse.SUPPRESS)
    return p.parse_args(argv)


def main():
    a = parse_args()
    if a.worker:
        sys.exit(worker_main(a.worker, a.out))
    if a.self_test:
        sys.exit(self_test())
    cfg = default_cfg(a)
    out = cfg["out"]
    if a.summarize:
        old = json.load(open(os.path.join(out, "config.json")))
        old["exp_k_acetone"] = a.exp_k_acetone or old.get("exp_k_acetone")
        S.write_json(os.path.join(out, "config.json"), old)
        print(f"summary: {write_summary(old, out)}")
        return
    if a.dry_run:
        dry_run(cfg)
        return
    os.makedirs(out, exist_ok=True)
    cfg_path = os.path.join(out, "config.json")
    if os.path.exists(cfg_path):
        old = json.load(open(cfg_path))
        for k in ("systems", "basis", "src", "rc_freq"):
            if old.get(k) != cfg.get(k):
                print(f"ERROR: setting '{k}' differs from the existing run in {out} ({old.get(k)} vs {cfg.get(k)}). "
                      "Use the same options or a new --out.")
                sys.exit(2)
    S.write_json(cfg_path, cfg)
    orchestrate(cfg, out)


if __name__ == "__main__":
    main()
