#!/usr/bin/env python3
"""
sqd_sugar_feo2.py: LaboratorioLeo Step 3c, stage 2 (classical + hybrid quantum).

System: [Fe(H2O)3(enediolate)(O2)]+ from the Step 3c stage-1 survey (step3c_survey.py).
Question: does an electron move from the sugar, through iron, onto O2 (Fe(III)-superoxide), and in
which spin state? This is the three-partner spin coupling where one determinant fails, so it is
the place where the quantum workflow can earn its place (same discipline as sqd_feo2.py, Step 3b).

Stages (each resumable; outputs in --out):
  classical  (pka-study VM)  BS-UKS reference at each geometry -> unrestricted natural orbitals ->
             ONE shared active space per geometry: Fe 3d + O2 pi/pi* + sugar pi (default 14 orbitals =
             28 qubits) -> spin-pure CASCI for every spin state -> NEVPT2 (the chemistry answer) ->
             UCCSD amplitudes in the active space (seed for the LUCJ circuits).
  submit     (wherever IBM credentials live; dry run by default)  builds LUCJ circuits with
             hardware-realised interaction pairs, transpiles for the backend, prints qubits/depth/
             two-qubit gates/estimated QPU time. Sends ONLY with --submit, with a QPU-time cap.
  analyze    (VM)  pulls the samples (job id, saved file, or --local-sim), runs SQD with the spin
             fixed, the fair random-bitstring null control (equal or larger random subspace) at
             several samples-per-batch, compares with CASCI, and reports spin populations
             (Fe / O2 / sugar), i.e. whether the QPU-derived state shows the electron transfer.

Usage:
  python3 sqd_sugar_feo2.py classical --survey step3c --out sugar_feo2           # VM, shuts down after (GCE only)
  python3 sqd_sugar_feo2.py submit --out sugar_feo2                               # dry run (needs IBM account or --fake-backend)
  python3 sqd_sugar_feo2.py submit --out sugar_feo2 --submit                      # really sends (prints the cap first)
  python3 sqd_sugar_feo2.py analyze --out sugar_feo2 --job <JOB_ID>               # VM
  python3 sqd_sugar_feo2.py analyze --out sugar_feo2 --samples sugar_feo2/samples.npz   # re-analysis, no QPU
  python3 sqd_sugar_feo2.py --self-test                                           # small end-to-end test, local simulator

Honest scope: at 28 qubits exact CASCI exists. The QPU run validates the workflow on the hardest
system so far and adjudicates DFT vs CASCI on the electron-transfer question; it does not beat
classical computing. NEVPT2 gives the energies; SQD energies are not quoted as chemistry.
Requirements: pyscf, numpy; for submit/analyze also qiskit, qiskit-ibm-runtime, qiskit-addon-sqd, ffsim.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import time
import traceback
from functools import partial

import numpy as np

VERSION = "1.0 (2026-12-12)"
HARTREE2KCAL = 627.509474
COV_RAD = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "Fe": 1.32}
ZNUC = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "Fe": 26}
SYSTEMS = {  # survey species -> charge, spin states
    "A_FeEndO2": {"charge": 1, "spins": [0, 2, 4, 6], "label": "[Fe(H2O)3(enediolate)(O2)]+"},
    "A_FeO2": {"charge": 2, "spins": [2, 4, 6], "label": "[Fe(H2O)5(O2)]2+ (water-only control)"},
}
NULL_MARGIN_MHA = 0.5


# ----------------------------------------------------------------------------------- utilities
def write_json(path, obj):
    with open(path + ".tmp", "w") as f:
        json.dump(obj, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    os.replace(path + ".tmp", path)


def read_json(path, default=None):
    return json.load(open(path)) if os.path.exists(path) else default


def read_xyz(path):
    lines = open(path).read().strip().splitlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        syms.append("Fe" if p[0].lower() == "fe" else p[0].capitalize())
        xyz.append([float(v) for v in p[1:4]])
    return syms, np.array(xyz)


def bonded(syms, xyz, i, j):
    if "Fe" in (syms[i], syms[j]):
        return False
    return np.linalg.norm(xyz[i] - xyz[j]) < 1.2 * (COV_RAD[syms[i]] + COV_RAD[syms[j]])


def auto_groups(syms, xyz):
    """Fe / O2 / sugar (organic) / waters from connectivity (same rule as step3c_survey.py)."""
    n, seen, groups = len(syms), set(), {}
    for s in range(n):
        if s in seen:
            continue
        stack, comp = [s], []
        seen.add(s)
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in range(n):
                if j not in seen and bonded(syms, xyz, i, j):
                    seen.add(j)
                    stack.append(j)
        el = sorted(syms[i] for i in comp)
        if "C" in el:
            g = "sugar"
        elif el == ["Fe"]:
            g = "Fe"
        elif el == ["O", "O"]:
            g = "O2"
        elif el == ["H", "H", "O"]:
            g = "waters"
        else:
            g = "other"
        groups.setdefault(g, []).extend(comp)
    return {k: sorted(v) for k, v in groups.items()}


def is_gce():
    try:
        return "Google" in open("/sys/class/dmi/id/product_name").read()
    except Exception:
        return False


def maybe_shutdown(args, log):
    if args.no_shutdown:
        log("Not shutting down (--no-shutdown).")
        return
    if not is_gce():
        log("Not on a Google Compute Engine VM: no shutdown (protects your Mac).")
        return
    log("Shutting down the VM in 2 minutes (cancel: sudo shutdown -c).")
    subprocess.run(["sudo", "shutdown", "-h", "+2"], check=False)


class Logger:
    def __init__(self, out):
        self.f = open(os.path.join(out, "progress.log"), "a")

    def __call__(self, msg):
        line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        self.f.write(line + "\n")
        self.f.flush()


# --------------------------------------------------------------------------- classical stage
def make_mol(syms, xyz, charge, spin2, basis, logfile, mem):
    from pyscf import gto
    mol = gto.Mole()
    mol.atom = [(s, tuple(p)) for s, p in zip(syms, xyz)]
    mol.basis, mol.charge, mol.spin, mol.unit, mol.verbose, mol.max_memory = basis, charge, spin2, "Angstrom", 4, mem
    mol.stdout = open(logfile, "a", buffering=1)
    mol.build()
    return mol


def run_scf(mf, dm0=None):
    mf.kernel(dm0)
    if not mf.converged:
        mf.level_shift, mf.damp = 0.3, 0.5
        mf.kernel(mf.make_rdm1())
    if not mf.converged:
        mf2 = mf.newton()
        mf2.kernel(mf.make_rdm1())
        if mf2.converged:
            return mf2
    return mf


def flip_guess(dm, mol, atoms):
    dma, dmb = dm
    idx = np.concatenate([np.arange(p0, p1) for (_, _, p0, p1) in (mol.aoslice_by_atom()[a] for a in atoms)])
    A, B = dma.copy(), dmb.copy()
    ix = np.ix_(idx, idx)
    A[ix], B[ix] = dmb[ix], dma[ix]
    return np.array([A, B])


def reference_uks(syms, xyz, charge, spin2, groups, args, log_file, chk_seed=None):
    """BS-UKS reference (B3LYP, gas, as the survey). Re-uses the survey wavefunction when available."""
    from pyscf import dft

    def mk(m):
        mol = make_mol(syms, xyz, charge, m, args.basis, log_file, args.mem)
        mf = dft.UKS(mol).density_fit()
        mf.xc, mf.conv_tol, mf.max_cycle, mf.level_shift = "b3lyp", 1e-8, 200, 0.1
        return mol, mf
    mol, mf = mk(spin2)
    origin = "default guess"
    dm0 = None
    if chk_seed and os.path.exists(chk_seed):
        dm0, origin = mf.from_chk(chk_seed), f"survey wavefunction {chk_seed}"
    elif spin2 < 6 and "O2" in groups and "Fe" in groups:
        molh, mfh = mk(6)
        mfh = run_scf(mfh)
        dm0, origin = flip_guess(mfh.make_rdm1(), mol, groups["O2"]), "broken-symmetry guess (O2 flipped from 2S=6)"
    mf = run_scf(mf, dm0)
    for _ in range(2):
        mo, _, stable, _ = mf.stability(return_status=True)
        if stable:
            break
        mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
    return mol, mf, origin


def natural_orbitals(mol, mf):
    S = mol.intor("int1e_ovlp")
    P = mf.make_rdm1()
    P = P[0] + P[1]
    w, U = np.linalg.eigh(S)
    Sh, Smh = U @ np.diag(w ** 0.5) @ U.T, U @ np.diag(w ** -0.5) @ U.T
    occ, v = np.linalg.eigh(Sh @ P @ Sh)
    order = np.argsort(-occ)
    occ, C = occ[order], Smh @ v[:, order]
    Fa, Fb = mf.get_fock()
    eps = np.einsum("pi,pq,qi->i", C, 0.5 * (Fa + Fb), C)
    return C, occ, eps, S


def compositions(mol, C, S, groups):
    """Mulliken fractions of each orbital on Fe d, O2, sugar (and the sugar's chelating O/C=C core)."""
    labels = mol.ao_labels(fmt=False)
    SC = S @ C
    pop = C * SC                       # (nao, nmo)
    fe_d = [k for k, (a, el, sh, _) in enumerate(labels) if el == "Fe" and sh.endswith("d")]
    by_atom = lambda atoms: [k for k, (a, *_r) in enumerate(labels) if a in set(atoms)]
    comp = {"Fe_d": pop[fe_d].sum(0)}
    for g in ("O2", "sugar", "waters"):
        comp[g] = pop[by_atom(groups.get(g, []))].sum(0) if groups.get(g) else np.zeros(C.shape[1])
    return comp


def select_active(occ, eps, comp, nelec, ncas, min_sugar=2, frac_tol=0.02, weight_min=0.3):
    """One shared active space: (1) fractionally occupied UNOs; (2) then core-fragment orbitals
    (Fe d / O2 / sugar weight >= weight_min) closest to the Fermi level, alternating occupied and
    empty; (3) guarantee >= min_sugar sugar-dominated orbitals. Returns (active idx sorted by
    occupation, ncore, nelecas, notes)."""
    nmo = len(occ)
    core_w = comp["Fe_d"] + comp["O2"] + comp["sugar"]
    frac = [i for i in range(nmo) if frac_tol < occ[i] < 2 - frac_tol]
    frac.sort(key=lambda i: abs(occ[i] - 1))
    chosen = frac[:ncas]
    cand_occ = sorted([i for i in range(nmo) if occ[i] >= 2 - frac_tol and core_w[i] >= weight_min],
                      key=lambda i: -eps[i])
    cand_vir = sorted([i for i in range(nmo) if occ[i] <= frac_tol and core_w[i] >= weight_min],
                      key=lambda i: eps[i])
    io = iv = 0
    while len(chosen) < ncas and (io < len(cand_occ) or iv < len(cand_vir)):
        n_o = sum(occ[i] > 1 for i in chosen)
        n_v = len(chosen) - n_o
        take_occ = (n_o <= n_v and io < len(cand_occ)) or iv >= len(cand_vir)
        if take_occ:
            chosen.append(cand_occ[io])
            io += 1
        else:
            chosen.append(cand_vir[iv])
            iv += 1
    notes = []
    is_sugar = lambda i: comp["sugar"][i] >= 0.5
    n_sugar = sum(is_sugar(i) for i in chosen)
    if n_sugar < min_sugar:
        extra = [i for i in cand_occ + cand_vir if is_sugar(i) and i not in chosen]
        extra.sort(key=lambda i: abs(eps[i] - np.median(eps[chosen])))
        removable = [i for i in reversed(chosen) if not is_sugar(i) and i not in frac]
        for e in extra[: min_sugar - n_sugar]:
            if not removable:
                break
            r = removable.pop(0)
            chosen.remove(r)
            chosen.append(e)
            notes.append(f"swapped orbital {r} for sugar orbital {e} (min_sugar={min_sugar})")
    chosen = sorted(set(chosen), key=lambda i: -occ[i])
    ncore = sum(1 for i in range(nmo) if i not in chosen and occ[i] > 1)
    nelecas = nelec - 2 * ncore
    if not (0 < nelecas < 2 * len(chosen)):
        raise RuntimeError(f"bad active space: {nelecas} electrons in {len(chosen)} orbitals")
    return chosen, ncore, nelecas, notes


def label_orbital(comp, i):
    parts = [(comp["Fe_d"][i], "Fe 3d"), (comp["O2"][i], "O2"), (comp["sugar"][i], "sugar"), (comp["waters"][i], "water")]
    parts = sorted(parts, reverse=True)
    return " + ".join(f"{name} {w:.0%}" for w, name in parts if w >= 0.15) or "mixed"


def casci_state(mol, C_ordered, ncore, ncas, nelecas, spin2, groups, args, do_nevpt2, log=print):
    """Spin-pure CASCI for one spin state in the shared active space. Near-degenerate spin states
    (triplet/quintet/septet within a few kcal/mol) make a single-root, spin-penalised Davidson stall
    on a mixed vector, so: try (1 root, shift 0.5) -> (3 roots, 0.2) -> (4 roots, 1.0) and keep the lowest
    CONVERGED root with |<S2> - S(S+1)| < 0.05. If none qualifies the state is marked spin_pure=False
    and is never used for circuits or comparisons."""
    from pyscf import mcscf, scf, fci, ao2mo
    S = spin2 / 2
    target = S * (S + 1)
    na, nb = (nelecas + spin2) // 2, (nelecas - spin2) // 2
    mf_r = scf.RHF(mol)
    mf_r.mo_coeff = C_ordered
    mf_r.mo_occ = np.zeros(C_ordered.shape[1])
    mf_r.mo_occ[:ncore] = 2
    best = None
    for attempt, (nroots, shift) in enumerate([(1, 0.5), (3, 0.2), (4, 1.0)]):
        mc = mcscf.CASCI(mf_r, ncas, (na, nb))
        solver = fci.direct_spin1.FCI(mol)
        solver.max_cycle, solver.max_space, solver.conv_tol, solver.lindep = 500, 30, 1e-8, 1e-12
        solver.nroots = nroots
        mc.fcisolver = fci.addons.fix_spin_(solver, ss=target, shift=shift)
        mc.canonicalization, mc.natorb, mc.verbose = True, False, 4
        mc.kernel(C_ordered)
        cis = mc.ci if nroots > 1 else [mc.ci]
        es = np.atleast_1d(mc.e_tot)
        conv = np.atleast_1d(mc.fcisolver.converged) if hasattr(mc.fcisolver, "converged") else np.ones(nroots, bool)
        if conv.size == 1 and nroots > 1:
            conv = np.repeat(conv, nroots)
        cands = []
        for k, (ci, e) in enumerate(zip(cis, es)):
            ss = mc.fcisolver.spin_square(ci, ncas, (na, nb))[0]
            if bool(conv[k]) and abs(ss - target) < 0.05:
                cands.append((float(e), k, float(ss)))
        log(f"    CASCI 2S={spin2} attempt {attempt + 1} (roots {nroots}, shift {shift}): converged {conv.tolist()}, "
            f"<S2> {[round(float(mc.fcisolver.spin_square(c, ncas, (na, nb))[0]), 3) for c in cis]}")
        if cands:
            e, k, ss = min(cands)
            best = (mc, cis[k], e, ss, k, True, attempt + 1)
            break
        if best is None:
            k = int(np.argmin([abs(mc.fcisolver.spin_square(c, ncas, (na, nb))[0] - target) for c in cis]))
            best = (mc, cis[k], float(es[k]), float(mc.fcisolver.spin_square(cis[k], ncas, (na, nb))[0]), k, False,
                    attempt + 1)
    mc, ci, e, ss, root, pure, attempts = best
    ga, gb = mc.fcisolver.make_rdm1s(ci, ncas, (na, nb))
    C_act = mc.mo_coeff[:, ncore:ncore + ncas]
    Sao = mol.intor("int1e_ovlp")
    sd = np.einsum("ij,ji->i", C_act @ (ga - gb) @ C_act.T, Sao)
    spin_atom = np.zeros(mol.natm)
    for k, (a, *_r) in enumerate(mol.ao_labels(fmt=False)):
        spin_atom[a] += sd[k]
    res = {"spin2": spin2, "E_casci": float(e), "S2": float(ss), "spin_pure": bool(pure), "root": int(root),
           "attempts": attempts, "leading_weight": float(np.max(np.abs(ci) ** 2)), "n_det": int(ci.size),
           "nelec_ab": [na, nb], "spin_groups": {g: float(spin_atom[idx].sum()) for g, idx in groups.items()}}
    h1, ecore = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), ncas)
    if do_nevpt2 and pure:
        try:
            from pyscf import mrpt
            mc.ci = ci if not isinstance(mc.ci, list) else mc.ci
            e2 = mrpt.NEVPT(mc, root=root).kernel()
            res["E_nevpt2"] = float(e + e2)
        except Exception as ex:
            res["nevpt2_error"] = repr(ex)
    return res, (np.asarray(h1), np.asarray(h2), float(ecore))


def uccsd_seed(h1, h2, ecore, ncas, na, nb):
    """UCCSD in the active NO basis (identity orbitals, Aufbau occupation in NO order).
    Amplitudes are only a seed for LUCJ; non-convergence is expected for multireference states."""
    from pyscf import gto, scf, cc, ao2mo
    mol = gto.M(verbose=0)
    mol.nelectron, mol.spin, mol.incore_anyway = na + nb, na - nb, True
    mf = scf.UHF(mol)
    mf.get_hcore = lambda *a: h1
    mf.get_ovlp = lambda *a: np.eye(ncas)
    mf.energy_nuc = lambda *a: ecore
    mf._eri = ao2mo.restore(8, h2, ncas)
    occ_a, occ_b = np.zeros(ncas), np.zeros(ncas)
    occ_a[:na], occ_b[:nb] = 1, 1
    mf.mo_coeff = np.array([np.eye(ncas), np.eye(ncas)])
    mf.mo_occ = np.array([occ_a, occ_b])
    dm = mf.make_rdm1()
    fa, fb = mf.get_fock(dm=dm)
    mf.mo_energy = np.array([np.diag(fa), np.diag(fb)])
    mf.e_tot = mf.energy_tot(dm=dm)
    mf.converged = True
    mycc = cc.UCCSD(mf)
    mycc.max_cycle, mycc.verbose = 60, 0
    try:
        mycc.kernel()
        conv = bool(mycc.converged)
    except Exception:
        conv = False
    return mycc.t1, mycc.t2, conv, float(mf.e_tot)


def survey_geometries(args):
    """[(label, xyz path, reference 2S, chk)] from --geom or from the survey's optimised states."""
    out = []
    for g in args.geom or []:
        lab, rest = g.split("=", 1)
        path, m = rest.rsplit(":", 1)
        out.append((lab, os.path.abspath(path), int(m), None))
    if out:
        return out
    base = os.path.join(args.survey, "jobs")
    states = []
    for m in SYSTEMS[args.system]["spins"]:
        d = os.path.join(base, f"opt__{args.system}__{m}")
        r = read_json(os.path.join(d, "result.json"))
        if r and r.get("status") == "ok" and os.path.exists(os.path.join(d, "final.xyz")):
            states.append((r["E"], m, d))
    if not states:
        raise SystemExit(f"No optimised {args.system} states in {base}. Run step3c_survey.py first or pass --geom.")
    states.sort()
    pick = [s for s in states if s[1] in args.geoms] if args.geoms else states[:2]
    return [(f"geom2S{m}", os.path.join(d, "final.xyz"), m, os.path.join(d, "scf.chk")) for _, m, d in pick]


def stage_classical(args):
    out = args.out
    os.makedirs(out, exist_ok=True)
    log = Logger(out)
    from pyscf import lib
    lib.num_threads(args.threads or os.cpu_count())
    sysinfo = SYSTEMS[args.system]
    geoms = survey_geometries(args)
    log(f"classical stage {VERSION}: {sysinfo['label']}; geometries {[g[0] for g in geoms]}; "
        f"active space {args.ncas} orbitals = {2 * args.ncas} qubits; basis {args.basis}")
    allres = read_json(os.path.join(out, "classical.json"), {"version": VERSION, "system": args.system, "geoms": {}})
    try:
        for lab, path, m_ref, chk in geoms:
            G = allres["geoms"].setdefault(lab, {"xyz_file": path, "ref_spin2": m_ref, "states": {}})
            syms, xyz = read_xyz(path)
            groups = auto_groups(syms, xyz)
            gfile = os.path.join(out, f"{lab}_orbitals.npz")
            logfile = os.path.join(out, f"{lab}_pyscf.log")
            if not os.path.exists(gfile):
                log(f"[{lab}] BS-UKS reference (2S={m_ref})")
                mol, mf, origin = reference_uks(syms, xyz, sysinfo["charge"], m_ref, groups, args, logfile, chk)
                ss = float(mf.spin_square()[0])
                C, occ, eps, S = natural_orbitals(mol, mf)
                comp = compositions(mol, C, S, groups)
                nelec = mol.nelectron
                act, ncore, nelecas, notes = select_active(occ, eps, comp, nelec, args.ncas, args.min_sugar)
                rest = [i for i in range(len(occ)) if i not in act]
                core = [i for i in rest if occ[i] > 1][:ncore]
                virt = [i for i in rest if i not in core]
                C_ord = np.hstack([C[:, core], C[:, act], C[:, virt]])
                np.savez(gfile, C_ord=C_ord, occ=occ, eps=eps, act=np.array(act), ncore=ncore, nelecas=nelecas,
                         **{f"comp_{k}": v for k, v in comp.items()})
                G.update({"uks_E": float(mf.e_tot), "uks_S2": ss, "uks_origin": origin, "groups": groups,
                          "ncore": int(ncore), "ncas": len(act), "nelecas": int(nelecas), "notes": notes,
                          "active": [{"no": int(i), "occ": float(occ[i]), "Fe_d": float(comp["Fe_d"][i]),
                                      "O2": float(comp["O2"][i]), "sugar": float(comp["sugar"][i]),
                                      "label": label_orbital(comp, i)} for i in act]})
                write_json(os.path.join(out, "classical.json"), allres)
                log(f"[{lab}] UKS <S2>={ss:.2f}; active space {nelecas}e/{len(act)}o: " +
                    "; ".join(f"{a['occ']:.2f} {a['label']}" for a in G["active"]))
            d = np.load(gfile)
            C_ord, ncore, nelecas = d["C_ord"], int(d["ncore"]), int(d["nelecas"])
            ncas = len(d["act"])
            mol = make_mol(syms, xyz, sysinfo["charge"], 0 if nelecas % 2 == 0 else 1, args.basis, logfile, args.mem)
            for m in args.spins or sysinfo["spins"]:
                if (nelecas - m) % 2 or m > min(nelecas, 2 * ncas - nelecas):
                    continue
                key = str(m)
                st = G["states"].get(key)
                if st and "E_casci" in st and (args.no_nevpt2 or "E_nevpt2" in st or "nevpt2_error" in st):
                    continue
                log(f"[{lab}] CASCI{'' if args.no_nevpt2 else ' + NEVPT2'} 2S={m}")
                res, (h1, h2, ecore) = casci_state(mol, C_ord, ncore, ncas, nelecas, m, groups, args, not args.no_nevpt2, log)
                if not res["spin_pure"]:
                    log(f"[{lab}] WARNING 2S={m}: no converged spin-pure CASCI root (<S2>={res['S2']:.3f}); "
                        "state excluded from circuits and comparisons")
                np.savez(os.path.join(out, f"{lab}_ham.npz"), h1=h1, h2=h2, ecore=ecore, norb=ncas, nelecas=nelecas)
                G["states"][key] = res
                write_json(os.path.join(out, "classical.json"), allres)
                log(f"[{lab}] 2S={m}: CASCI {res['E_casci']:.6f} <S2>={res['S2']:.3f} leading weight "
                    f"{res['leading_weight']:.3f} (root {res['root']}, attempt {res['attempts']}) NEVPT2 {res.get('E_nevpt2', float('nan')):.6f} spins "
                    + ", ".join(f"{g} {v:+.2f}" for g, v in res["spin_groups"].items()))
            # QPU spin choice: the two lowest states at this geometry (NEVPT2 if available, else CASCI)
            ekey = "E_casci" if args.no_nevpt2 else "E_nevpt2"
            ranked = sorted([s for s in G["states"].values() if s.get("spin_pure", True)],
                            key=lambda s: s.get(ekey, s["E_casci"]))
            qspins = args.qpu_spins or [s["spin2"] for s in ranked[:2]]
            G["qpu_spins"] = qspins
            ham = np.load(os.path.join(out, f"{lab}_ham.npz"))
            for m in qspins:
                sfile = os.path.join(out, f"{lab}_2S{m}_seed.npz")
                if os.path.exists(sfile):
                    continue
                na, nb = (nelecas + m) // 2, (nelecas - m) // 2
                t1, t2, conv, ehf = uccsd_seed(ham["h1"], ham["h2"], float(ham["ecore"]), ncas, na, nb)
                np.savez(sfile, t1a=t1[0], t1b=t1[1], t2aa=t2[0], t2ab=t2[1], t2bb=t2[2], na=na, nb=nb,
                         norb=ncas, converged=conv, e_ref=ehf)
                G.setdefault("seeds", {})[str(m)] = {"uccsd_converged": conv, "E_ref_det": ehf}
                write_json(os.path.join(out, "classical.json"), allres)
                log(f"[{lab}] UCCSD seed 2S={m}: converged={conv} (non-convergence is expected for "
                    f"multireference states; amplitudes are only a circuit seed)")
        write_report(out)
        log("classical stage complete. Next: submit (dry run first).")
    except Exception as e:
        log(f"ERROR: {e!r}\n{traceback.format_exc()}")
        write_report(out)
    finally:
        maybe_shutdown(args, log)


# --------------------------------------------------------------------------- circuits / submit
def circuit_specs(out):
    cl = read_json(os.path.join(out, "classical.json"))
    specs = []
    for lab, G in cl["geoms"].items():
        for m in G.get("qpu_spins", []):
            f = os.path.join(out, f"{lab}_2S{m}_seed.npz")
            if os.path.exists(f):
                specs.append((f"{lab}_2S{m}", lab, int(m), f))
    if not specs:
        raise SystemExit("No circuit seeds found: run the classical stage first.")
    return specs


def build_lucj(seed_file, n_reps, pairs_ab=None):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    d = np.load(seed_file)
    norb, na, nb = int(d["norb"]), int(d["na"]), int(d["nb"])
    pairs_aa = [(p, p + 1) for p in range(norb - 1)]
    pairs_bb = list(pairs_aa)
    if pairs_ab is None:
        pairs_ab = [(p, p) for p in range(0, norb, 4)]
    op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
        (d["t2aa"], d["t2ab"], d["t2bb"]), t1=(d["t1a"], d["t1b"]), n_reps=n_reps,
        interaction_pairs=(pairs_aa, pairs_ab, pairs_bb))
    q = QuantumRegister(2 * norb, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(norb, (na, nb)), q)
    qc.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(op), q)
    qc.measure_all()
    return qc, norb, (na, nb), (pairs_aa, pairs_ab, pairs_bb)


def get_backend(args):
    if args.fake_backend:
        from qiskit_ibm_runtime.fake_provider import FakeFez
        return FakeFez(), None
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc = QiskitRuntimeService()
    return svc.backend(args.backend), svc


def stage_submit(args):
    out = args.out
    log = Logger(out)
    import ffsim
    from qiskit import qpy
    backend, _ = get_backend(args)
    specs = circuit_specs(out)
    isa, rows = [], []
    for name, lab, m, f in specs:
        norb = int(np.load(f)["norb"])
        aa = [(p, p + 1) for p in range(norb - 1)]
        ab_req = [(p, p) for p in range(0, norb, 4)]   # heavy-hex pattern: keeps 3 pairs at 14 orbitals
        # (requesting every diagonal pair made the layout search keep only 1, at the same gate count)
        pm, ab = ffsim.qiskit.generate_lucj_pass_manager(backend, norb, "heavy-hex", (aa, ab_req, aa),
                                                         optimization_level=3, seed_transpiler=7)
        qc, norb, nelec, pairs = build_lucj(f, args.n_reps, pairs_ab=ab)
        t = pm.run(qc)
        ops = t.count_ops()
        n2q = sum(v for k, v in ops.items() if k in ("cz", "ecr", "cx", "rzz"))
        try:
            dur = float(t.estimate_duration(backend.target, unit="s"))
        except Exception:
            dur = 2e-4
        est = args.shots * (dur + 2.5e-4) + 2.0
        rows.append({"name": name, "norb": norb, "nelec": list(nelec), "qubits": len({t.find_bit(q).index for inst in t.data for q in inst.qubits}),
                     "depth": t.depth(), "two_qubit_gates": int(n2q), "ab_pairs": len(ab),
                     "duration_us": dur * 1e6, "est_qpu_s": est})
        isa.append(t)
    tot = sum(r["est_qpu_s"] for r in rows)
    cap = int(max(60, math.ceil(3 * tot)))
    log(f"submit stage on {backend.name}: {len(isa)} circuits x {args.shots} shots, n_reps={args.n_reps}")
    for r in rows:
        log(f"  {r['name']}: {r['nelec'][0]}a/{r['nelec'][1]}b in {r['norb']} orbitals, {r['qubits']} physical qubits, "
            f"depth {r['depth']}, {r['two_qubit_gates']} two-qubit gates, alpha-beta pairs kept {r['ab_pairs']}, "
            f"est. {r['est_qpu_s']:.1f} s QPU")
    log(f"  estimated QPU time {tot:.0f} s; cap (max_execution_time) {cap} s. Compare with the 24-qubit run "
        f"(4 circuits x 20,000 shots, 0.38 RU) to convert to RU.")
    with open(os.path.join(out, "isa_circuits.qpy"), "wb") as fh:
        qpy.dump(isa, fh)
    write_json(os.path.join(out, "submit_plan.json"), {"backend": backend.name, "rows": rows, "cap_s": cap,
                                                         "shots": args.shots, "n_reps": args.n_reps,
                                                         "names": [s[0] for s in specs]})
    if not args.submit:
        log("DRY RUN: nothing sent. Add --submit to send.")
        return
    if args.fake_backend:
        raise SystemExit("Refusing to --submit to a fake backend.")
    from qiskit_ibm_runtime import SamplerV2
    sampler = SamplerV2(mode=backend)
    o = sampler.options
    o.default_shots = args.shots
    o.max_execution_time = cap
    o.dynamical_decoupling.enable = True
    o.dynamical_decoupling.sequence_type = "XY4"
    o.twirling.enable_gates = True
    o.twirling.enable_measure = True
    o.environment.job_tags = ["LaboratorioLeo", "step3c", "sugar_feo2"]
    job = sampler.run(isa)
    write_json(os.path.join(out, "job.json"), {"job_id": job.job_id(), "backend": backend.name,
                                               "names": [s[0] for s in specs], "submitted": time.ctime(),
                                               "shots": args.shots, "cap_s": cap})
    log(f"SUBMITTED job {job.job_id()} on {backend.name}. Then: analyze --job {job.job_id()}")


# --------------------------------------------------------------------------- analyze
def load_samples(args, specs):
    """Returns {name: BitArray}. Saves to samples.npz so re-analysis needs no QPU access."""
    from qiskit.primitives import BitArray
    path = args.samples or os.path.join(args.out, "samples.npz")
    if args.samples or (os.path.exists(path) and not args.job and not args.local_sim):
        d = np.load(path)
        return {n: BitArray(d[f"{n}__arr"], int(d[f"{n}__bits"])) for n, *_r in specs if f"{n}__arr" in d}, "file " + path
    if args.local_sim:
        import ffsim
        res, src = {}, f"local noiseless ffsim simulation (n_reps={args.n_reps})"
        for name, lab, m, f in specs:
            qc, norb, nelec, _ = build_lucj(f, args.n_reps)
            sampler = ffsim.qiskit.FfsimSampler(default_shots=args.shots, seed=11)
            res[name] = sampler.run([qc]).result()[0].data.meas
    else:
        from qiskit_ibm_runtime import QiskitRuntimeService
        jid = args.job or read_json(os.path.join(args.out, "job.json"))["job_id"]
        job = QiskitRuntimeService().job(jid)
        names = read_json(os.path.join(args.out, "job.json"), {}).get("names") or [s[0] for s in specs]
        r = job.result()
        res = {n: r[i].data.meas for i, n in enumerate(names)}
        src = f"IBM job {jid}"
        try:
            write_json(os.path.join(args.out, "job_usage.json"), {"job_id": jid, "usage": job.usage(),
                                                                  "metrics": job.metrics()})
        except Exception:
            pass
    np.savez(os.path.join(args.out, "samples.npz"),
             **{f"{n}__arr": b.array for n, b in res.items()}, **{f"{n}__bits": b.num_bits for n, b in res.items()})
    return res, src


def spin_pops_from_rdm(gamma_a, gamma_b, C_act, S, ao_atoms, groups):
    Ds = C_act @ (gamma_a - gamma_b) @ C_act.T
    sd = np.einsum("ij,ji->i", Ds, S)
    natm = max(ao_atoms) + 1
    at = np.zeros(natm)
    np.add.at(at, ao_atoms, sd)
    return {g: float(at[idx].sum()) for g, idx in groups.items()}


def run_sqd(h1, h2, bits, norb, nelec, spin2, spb, args, seed):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    S = spin2 / 2
    sci = partial(solve_sci_batch, spin_sq=S * (S + 1))
    r = diagonalize_fermionic_hamiltonian(h1, h2, bits, samples_per_batch=spb, norb=norb, nelec=nelec,
                                          num_batches=args.batches, max_iterations=args.iterations,
                                          sci_solver=sci, symmetrize_spin=False, seed=seed)
    st = r.sci_state
    dim = len(st.ci_strs_a) * len(st.ci_strs_b)
    ga, gb = st.rdm(rank=1, spin_summed=False)
    return float(r.energy), int(dim), np.asarray(ga), np.asarray(gb), float(st.spin_square())


def stage_analyze(args):
    out = args.out
    log = Logger(out)
    from qiskit_addon_sqd.counts import generate_bit_array_uniform
    try:
        cl = read_json(os.path.join(out, "classical.json"))
        specs = circuit_specs(out)
        samples, src = load_samples(args, specs)
        log(f"analyze stage {VERSION}: samples from {src}; samples/batch {args.spb}; {args.batches} batches; "
            f"{args.iterations} configuration-recovery iterations")
        A = read_json(os.path.join(out, "analysis.json"), {"source": src, "circuits": {}})
        A["source"] = src
        for name, lab, m, f in specs:
            if name not in samples:
                log(f"  {name}: no samples, skipped")
                continue
            G = cl["geoms"][lab]
            ham = np.load(os.path.join(out, f"{lab}_ham.npz"))
            h1, h2, ecore, norb = ham["h1"], ham["h2"], float(ham["ecore"]), int(ham["norb"])
            seed = np.load(f)
            nelec = (int(seed["na"]), int(seed["nb"]))
            exact = G["states"][str(m)]["E_casci"]
            orb = np.load(os.path.join(out, f"{lab}_orbitals.npz"))
            ncore, C_ord = int(orb["ncore"]), orb["C_ord"]
            C_act = C_ord[:, ncore:ncore + norb]
            syms, xyz = read_xyz(G["xyz_file"])
            mol = make_mol(syms, xyz, SYSTEMS[cl["system"]]["charge"], m, args.basis, os.path.join(out, "analyze_pyscf.log"), args.mem)
            S_ao = mol.intor("int1e_ovlp")
            ao_atoms = [a for (a, *_r) in mol.ao_labels(fmt=False)]
            bits = samples[name]
            nshots = bits.num_shots
            rand = generate_bit_array_uniform(nshots, 2 * norb, rand_seed=1234)
            C = A["circuits"].setdefault(name, {"spin2": m, "geom": lab, "E_casci": exact, "rows": {}})
            # bit-by-bit hardware signal (staircase): ideal HF pattern vs measured
            barr = bits.get_bitstrings()
            ones = np.array([[c == "1" for c in s[::-1]] for s in barr[: min(len(barr), 20000)]]).mean(0)
            C["bit_means"] = {"alpha_occ": float(ones[:nelec[0]].mean()), "alpha_virt": float(ones[nelec[0]:norb].mean()),
                              "beta_occ": float(ones[norb:norb + nelec[1]].mean()),
                              "beta_virt": float(ones[norb + nelec[1]:].mean())}
            for spb in args.spb:
                if str(spb) in C["rows"]:
                    continue
                t0 = time.time()
                eq, dq, ga, gb, ssq = run_sqd(h1, h2, bits, norb, nelec, m, spb, args, seed=7)
                er, dr, *_r = run_sqd(h1, h2, rand, norb, nelec, m, spb, args, seed=7)
                # fair control: random bitstrings with a subspace at least as large as the QPU one
                ermatch, drmatch, s_used = er, dr, spb
                _, _, _, _, ssr = run_sqd(h1, h2, rand, norb, nelec, m, spb, args, seed=7)
                for fac in (1.5, 2, 3, 4, 6):
                    if drmatch >= dq:
                        break
                    s_used = int(spb * fac)
                    ermatch, drmatch, _, _, ssr = run_sqd(h1, h2, rand, norb, nelec, m, s_used, args, seed=7)
                sp = spin_pops_from_rdm(ga, gb, C_act, S_ao, ao_atoms, G["groups"])
                Eq, Er, Erm = eq + ecore, er + ecore, ermatch + ecore
                s_exact = (m / 2) * (m / 2 + 1)
                q_ok, r_ok = abs(ssq - s_exact) < 0.1, abs(ssr - s_exact) < 0.1
                better = drmatch >= dq and (Erm - Eq) * 1000 > NULL_MARGIN_MHA
                if not q_ok:
                    verdict = "QPU result spin-contaminated"
                elif better:
                    verdict = "passed"
                elif not r_ok and Erm < Eq:
                    verdict = "inconclusive (random result spin-contaminated)"
                else:
                    verdict = "not passed"
                passed = verdict == "passed"
                C["rows"][str(spb)] = {"E_qpu": Eq, "dim_qpu": dq, "err_qpu_mHa": (Eq - exact) * 1000, "S2_qpu": ssq,
                                       "E_rand": Er, "dim_rand": dr, "err_rand_mHa": (Er - exact) * 1000,
                                       "E_rand_matched": Erm, "dim_rand_matched": drmatch, "spb_rand_matched": s_used,
                                       "null_passed": bool(passed), "null_verdict": verdict,
                                       "S2_rand_matched": ssr, "spin_groups_qpu": sp, "wall_s": time.time() - t0}
                write_json(os.path.join(out, "analysis.json"), A)
                log(f"  {name} spb={spb}: QPU err {(Eq - exact) * 1000:.2f} mHa (dim {dq}); random err "
                    f"{(Erm - exact) * 1000:.2f} mHa (dim {drmatch}); null control: {verdict}; "
                    f"spins " + ", ".join(f"{g} {v:+.2f}" for g, v in sp.items()))
        write_report(out)
        log("analyze stage complete: report.md")
    except Exception as e:
        log(f"ERROR: {e!r}\n{traceback.format_exc()}")
        write_report(out)
    finally:
        maybe_shutdown(args, log)


# --------------------------------------------------------------------------- report
def write_report(out):
    cl = read_json(os.path.join(out, "classical.json"))
    if not cl:
        return
    an = read_json(os.path.join(out, "analysis.json"), {"circuits": {}})
    plan = read_json(os.path.join(out, "submit_plan.json"))
    job = read_json(os.path.join(out, "job.json"))
    L = [f"# Sugar-triggered O2 activation: classical + hybrid SQD ({SYSTEMS[cl['system']]['label']})\n",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by sqd_sugar_feo2.py {VERSION}.\n"]
    for lab, G in cl["geoms"].items():
        L.append(f"\n## Geometry {lab} (survey B3LYP structure of the 2S={G['ref_spin2']} state)\n")
        if "active" in G:
            L.append(f"Reference BS-UKS <S2> = {G['uks_S2']:.2f} ({G['uks_origin']}). Active space: "
                     f"**{G['nelecas']} electrons in {G['ncas']} orbitals = {2 * G['ncas']} qubits**, shared by all spin states.\n")
            L.append("| # | UNO occupation | character |")
            L.append("|---|---|---|")
            for k, a in enumerate(G["active"]):
                L.append(f"| {k} | {a['occ']:.3f} | {a['label']} |")
            for n_ in G.get("notes", []):
                L.append(f"\nNote: {n_}")
        if G["states"]:
            e0c = min(s["E_casci"] for s in G["states"].values())
            nev = [s["E_nevpt2"] for s in G["states"].values() if "E_nevpt2" in s]
            e0n = min(nev) if nev else None
            L.append("\n| 2S | CASCI (kcal/mol) | NEVPT2 (kcal/mol) | <S2> (spin-pure?) | leading weight | spin Fe | spin O2 | spin sugar | spin waters |")
            L.append("|---|---|---|---|---|---|---|---|---|")
            for k in sorted(G["states"], key=int):
                s = G["states"][k]
                sg = s["spin_groups"]
                n = f"{(s['E_nevpt2'] - e0n) * HARTREE2KCAL:.1f}" if "E_nevpt2" in s and e0n else "-"
                L.append(f"| {k} | {(s['E_casci'] - e0c) * HARTREE2KCAL:.1f} | {n} | {s['S2']:.2f} ({'yes' if s.get('spin_pure', True) else 'NO'}) | {s['leading_weight']:.3f} | "
                         f"{sg.get('Fe', 0):+.2f} | {sg.get('O2', 0):+.2f} | {sg.get('sugar', 0):+.2f} | {sg.get('waters', 0):+.2f} |")
            L.append("\nReading: high-spin Fe(II) + intact triplet O2 gives |spin O2| ~ 2 (parallel) or a ~0 "
                     "net with antiparallel coupling; Fe(III)-superoxide shows Fe ~ +4 (or ~ +3 coupled), "
                     "|spin O2| ~ 1; electron loss from the sugar shows up as spin on the sugar. Leading "
                     "weight < 0.8 means strongly multireference (the water-only triplet was 0.12-0.14).\n")
    if plan:
        L.append(f"\n## Circuits ({plan['backend']}, {plan['shots']} shots each, n_reps {plan['n_reps']})\n")
        L.append("| circuit | qubits | depth | two-qubit gates | est. QPU s |")
        L.append("|---|---|---|---|---|")
        for r in plan["rows"]:
            L.append(f"| {r['name']} | {r['qubits']} | {r['depth']} | {r['two_qubit_gates']} | {r['est_qpu_s']:.1f} |")
        L.append(f"\nCap: {plan['cap_s']} s. " + (f"Submitted: job {job['job_id']} ({job['submitted']})." if job else "Not submitted."))
    if an["circuits"]:
        L.append(f"\n## SQD vs exact CASCI (samples: {an.get('source')})\n")
        L.append("| circuit | samples/batch | QPU error (mHa) | QPU subspace | QPU <S2> | random error, matched (mHa) | "
                 "random subspace | random <S2> | null control | SQD spin Fe / O2 / sugar |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for name, C in an["circuits"].items():
            for spb, r in sorted(C["rows"].items(), key=lambda t: int(t[0])):
                sg = r["spin_groups_qpu"]
                L.append(f"| {name} | {spb} | {r['err_qpu_mHa']:.2f} | {r['dim_qpu']} | {r['S2_qpu']:.2f} | "
                         f"{(r['E_rand_matched'] - C['E_casci']) * 1000:.2f} | {r['dim_rand_matched']} | "
                         f"{r.get('S2_rand_matched', float('nan')):.2f} | {r.get('null_verdict', r['null_passed'])} | "
                         f"{sg.get('Fe', 0):+.2f} / {sg.get('O2', 0):+.2f} / {sg.get('sugar', 0):+.2f} |")
        L.append("")
        for name, C in an["circuits"].items():
            if "bit_means" in C:
                b = C["bit_means"]
                L.append(f"- {name} bit-by-bit signal: alpha occupied {b['alpha_occ']:.0%} / empty {b['alpha_virt']:.0%}; "
                         f"beta occupied {b['beta_occ']:.0%} / empty {b['beta_virt']:.0%} (ideal ~100% / ~0%).")
        L.append(f"\nNull control rule: QPU energy lower than random bitstrings by > {NULL_MARGIN_MHA} mHa at an equal "
                 "or larger random subspace, with both SQD states spin-pure (|<S2> - S(S+1)| < 0.1). A spin-"
                 "contaminated SQD energy is not comparable and is never counted as a pass.\n")
    L.append("\n## Claims allowed / not allowed\n"
             "- OK: the electron-transfer answer (spin and charge on Fe / O2 / sugar) and the spin-state ordering from "
             "CASCI/NEVPT2.\n- OK, only if the null control passes: \"hardware samples carried real signal for the "
             "sugar-iron-oxygen spin coupling at N qubits, and SQD reproduced the CASCI spin picture\".\n"
             "- Not OK: SQD energies or gaps as chemistry; any speed, cost or advantage claim (exact CASCI exists "
             "at this size).\n- Limits: gas-phase cluster, one sugar model, B3LYP geometries.\n")
    with open(os.path.join(out, "report.md"), "w") as f:
        f.write("\n".join(L) + "\n")


# --------------------------------------------------------------------------- self-test
def self_test():
    """End-to-end on a small open-shell model (H2O...O2 + ethylene 'sugar' stand-in, STO-3G, 6 orbitals),
    noiseless local sampling, plus a dry-run transpile on FakeFez."""
    import unittest

    class T(unittest.TestCase):
        def test_select_active_synthetic(self):
            occ = np.array([2, 2, 2, 2, 1.6, 1.0, 1.0, 0.4, 0, 0, 0, 0])
            eps = np.array([-3, -2, -1, -.5, -.4, -.2, -.2, 0, .3, .5, .7, 1.0])
            comp = {"Fe_d": np.array([0, 0, .1, .8, .6, .9, .9, .5, .8, 0, 0, 0.]),
                    "O2": np.array([0, 0, 0, 0, .3, 0, 0, .4, 0, .7, 0, 0.]),
                    "sugar": np.array([0, .9, .8, 0, 0, 0, 0, 0, 0, 0, .9, 0.]), "waters": np.zeros(12)}
            act, ncore, nel, notes = select_active(occ, eps, comp, 12, 8, min_sugar=2)
            self.assertEqual(len(act), 8)
            for i in (4, 5, 6, 7):
                self.assertIn(i, act)
            self.assertGreaterEqual(sum(comp["sugar"][i] >= .5 for i in act), 2)
            self.assertEqual(nel, 12 - 2 * ncore)
            self.assertTrue(all(occ[act[k]] >= occ[act[k + 1]] for k in range(len(act) - 1)))

        def test_pipeline_local(self):
            out = tempfile.mkdtemp()
            xyz = os.path.join(out, "model.xyz")
            with open(xyz, "w") as f:   # triplet O2 next to ethylene (stand-in for the sugar pi) and a water
                f.write("11\nmodel\nO 0 0 0\nO 0 0 1.21\nC 3.2 0 0.0\nC 3.2 0 1.33\nH 3.2 0.93 -0.56\n"
                        "H 3.2 -0.93 -0.56\nH 3.2 0.93 1.89\nH 3.2 -0.93 1.89\nO -2.8 0 0.6\n"
                        "H -3.4 0.76 0.6\nH -3.4 -0.76 0.6\n")
            SYSTEMS["TEST"] = {"charge": 0, "spins": [0, 2], "label": "test model"}
            base = ["--out", out, "--system", "TEST", "--basis", "sto-3g", "--no-shutdown", "--threads", "2"]
            a = parse_args(["classical", *base, "--geom", "g=" + xyz + ":2", "--ncas", "6", "--min-sugar", "1"])
            stage_classical(a)
            cl = read_json(os.path.join(out, "classical.json"))
            G = cl["geoms"]["g"]
            self.assertEqual(G["ncas"], 6)
            self.assertIn("2", G["states"])
            self.assertAlmostEqual(G["states"]["2"]["S2"], 2.0, places=3)
            self.assertTrue(all(st["spin_pure"] for st in G["states"].values()))
            self.assertIn("E_nevpt2", G["states"]["2"])
            self.assertAlmostEqual(abs(G["states"]["2"]["spin_groups"]["O2"]), 2.0, delta=0.3)
            a = parse_args(["submit", *base, "--fake-backend", "--shots", "2000"])
            stage_submit(a)
            plan = read_json(os.path.join(out, "submit_plan.json"))
            self.assertTrue(all(r["two_qubit_gates"] > 0 for r in plan["rows"]))
            self.assertFalse(os.path.exists(os.path.join(out, "job.json")))
            a = parse_args(["analyze", *base, "--local-sim", "--shots", "3000", "--spb", "30", "60"])
            stage_analyze(a)
            an = read_json(os.path.join(out, "analysis.json"))
            for name, C in an["circuits"].items():
                for r in C["rows"].values():
                    self.assertGreater(r["err_qpu_mHa"], -1e-6)       # variational: never below exact
            self.assertTrue(os.path.exists(os.path.join(out, "report.md")))
            a = parse_args(["analyze", *base, "--samples", os.path.join(out, "samples.npz"), "--spb", "45"])
            stage_analyze(a)                                          # re-analysis from saved samples
            an = read_json(os.path.join(out, "analysis.json"))
            self.assertTrue(all("45" in C["rows"] for C in an["circuits"].values()))
            print(open(os.path.join(out, "report.md")).read())

    r = unittest.TextTestRunner(verbosity=2).run(unittest.TestLoader().loadTestsFromTestCase(T))
    return 0 if r.wasSuccessful() else 1


# --------------------------------------------------------------------------- CLI
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Step 3c stage 2: sugar-Fe-O2 classical + hybrid SQD",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("Usage:")[1])
    p.add_argument("stage", nargs="?", choices=["classical", "submit", "analyze"])
    p.add_argument("--out", default="sugar_feo2")
    p.add_argument("--survey", default="step3c", help="step3c_survey.py output directory")
    p.add_argument("--system", default="A_FeEndO2", help="A_FeEndO2 (default) or A_FeO2 (control)")
    p.add_argument("--geoms", type=lambda s: [int(v) for v in s.split(",")],
                   help="survey spin-state geometries to use, e.g. 2,6 (default: the two lowest)")
    p.add_argument("--geom", action="append", help="explicit geometry LABEL=file.xyz:2S (overrides --survey)")
    p.add_argument("--basis", default="def2-SVP")
    p.add_argument("--ncas", type=int, default=14, help="active orbitals (qubits = 2 x ncas); 12 / 14 / 16")
    p.add_argument("--min-sugar", type=int, default=2, help="minimum sugar-dominated active orbitals")
    p.add_argument("--spins", type=lambda s: [int(v) for v in s.split(",")], help="CASCI spin states (2S)")
    p.add_argument("--qpu-spins", type=lambda s: [int(v) for v in s.split(",")],
                   help="spin states to put on the QPU (default: the two lowest at each geometry)")
    p.add_argument("--no-nevpt2", action="store_true")
    p.add_argument("--backend", default="ibm_fez")
    p.add_argument("--fake-backend", action="store_true", help="transpile against FakeFez (dry run without an account)")
    p.add_argument("--shots", type=int, default=20000)
    p.add_argument("--n-reps", type=int, default=1, help="LUCJ layers (1 = trimmed; 2 = as the 64-qubit run)")
    p.add_argument("--submit", action="store_true", help="actually send the job (otherwise dry run)")
    p.add_argument("--job", help="IBM job id to analyse")
    p.add_argument("--samples", help="saved samples.npz to re-analyse (no QPU access)")
    p.add_argument("--local-sim", action="store_true", help="noiseless ffsim sampling (testing; small spaces only)")
    p.add_argument("--spb", type=int, nargs="+", default=[200, 500, 1000], help="SQD samples per batch")
    p.add_argument("--batches", type=int, default=3)
    p.add_argument("--iterations", type=int, default=5)
    p.add_argument("--threads", type=int)
    p.add_argument("--mem", type=int, default=120000, help="PySCF max_memory, MB")
    p.add_argument("--no-shutdown", action="store_true")
    p.add_argument("--self-test", action="store_true")
    return p.parse_args(argv)


def main():
    a = parse_args()
    if a.self_test:
        sys.exit(self_test())
    if not a.stage:
        raise SystemExit("choose a stage: classical | submit | analyze (or --self-test)")
    os.makedirs(a.out, exist_ok=True)
    {"classical": stage_classical, "submit": stage_submit, "analyze": stage_analyze}[a.stage](a)


if __name__ == "__main__":
    main()
