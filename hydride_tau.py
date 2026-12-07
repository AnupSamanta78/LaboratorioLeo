"""
LaboratorioLeo Step 2.2 - targeted follow-up: taurine's hydride shift (the permanent step).

Why: in E_tau the transition state that was found is the proton hand-off (phosphate -> N,
O-H -> phosphate); the hydride had not moved (H-C1 1.12 A). Lysine's TS (E_lys) is the
hydride shift itself. This run finds taurine's hydride-shift TS so both are like for like.

Method (same level as before: B3LYP/def2-SVP, IEF-PCM water, quasi-RRHO):
  1. start from the E_tau proton-hand-off TS (protons moved, hydride not)
  2. relaxed scan of the hydride only: H1-C2 from its start value to 1.10 A (10 steps);
     everything else, including the protons, is free to adjust
  3. TS search from the highest scan point (analytic PCM Hessian), then frequencies
  4. barrier measured from the SAME reactant as E_tau (results/E_tau/R.json + freq_R.json),
     i.e. the same reference used for lysine
Writes results/F_tau/ (resumable) and results/F_tau.json. Run from ~/step2_2/cel.
"""
import json
import os
import time

import numpy as np

import run_reaction as rr

H1, C1, C2 = 19, 9, 7          # moving hydride, carbon it leaves, carbon it joins (E_tau indices)
HP, N, HO, OP = 27, 6, 21, 26  # proton-relay atoms (reported only)
NSCAN = int(os.environ.get("NSCAN", "10"))
tag, wd = "F_tau", os.path.join("results", "F_tau")
os.makedirs(wd, exist_ok=True)
st = lambda k: os.path.join(wd, k + ".json")
src = json.load(open("reactions.json"))["E_tau"]
q, sp, basis = src["charge"], src["spin"], "def2-svp"
t0 = time.time()


def dists(atoms):
    d = lambda i, j: rr.dist(atoms, i, j)
    return dict(H_C2=d(H1, C2), H_C1=d(H1, C1), HP_N=d(HP, N), HO_OP=d(HO, OP))


start_atoms = json.load(open("results/E_tau/TS.json"))["atoms"]
R = json.load(open("results/E_tau/R.json"))
fR = json.load(open("results/E_tau/freq_R.json"))

# ---- hydride-only relaxed scan ----
if not os.path.exists(st("scan")):
    s0 = rr.dist(start_atoms, H1, C2)
    pts, atoms = [], start_atoms
    for k in range(1, NSCAN + 1):
        d = s0 + (k / NSCAN) * (1.10 - s0)
        ok, m, e = rr.run_opt(rr.build_mol(atoms, q, sp, basis), False, constraints=[(H1, C2, d)],
                              conv=rr.CONV_SCAN, maxsteps=300)
        atoms = rr.mol_atoms(m)
        pts.append(dict(step=k, E=e, atoms=atoms, d=d, converged=ok))
        rr.log(tag, f"scan {k}/{NSCAN} H-C2={d:.2f}  dE vs E_tau reactant={(e - R['E']) * rr.HARTREE_KCAL:+.1f} "
                    f"kcal/mol  {({k2: round(v, 2) for k2, v in dists(atoms).items()})}")
        json.dump(pts, open(os.path.join(wd, "scan_partial.json"), "w"))
    json.dump(pts, open(st("scan"), "w"))
scan = json.load(open(st("scan")))
top = max(scan[:-1], key=lambda p: p["E"])

# ---- TS search ----
if not os.path.exists(st("TS")):
    rr.log(tag, f"TS search from scan step {top['step']} (scan dE {(top['E'] - R['E']) * rr.HARTREE_KCAL:+.1f})")
    try:
        ok, m, e = rr.run_opt(rr.build_mol(top["atoms"], q, sp, basis), False, transition=True, maxsteps=200)
        res = dict(atoms=rr.mol_atoms(m), E=e, converged=ok)
    except Exception as ex:
        res = dict(atoms=top["atoms"], E=top["E"], converged=False, error=str(ex))
    json.dump(res, open(st("TS"), "w"))
    rr.write_xyz(os.path.join(wd, "TS.xyz"), res["atoms"], f"{tag} TS E={res['E']:.8f}")
    rr.log(tag, f"TS done conv={res['converged']} ({time.time() - t0:.0f}s)")
TS = json.load(open(st("TS")))

# ---- frequencies at the TS ----
if not os.path.exists(st("freq_TS")):
    rr.log(tag, "frequencies TS")
    json.dump(rr.freq_and_g(rr.build_mol(TS["atoms"], q, sp, basis), False, [H1, C1, C2]), open(st("freq_TS"), "w"))
fT = json.load(open(st("freq_TS")))

# ---- summary ----
out = dict(name=tag, notes="taurine hydride shift, barrier from the E_tau reactant", ts_geometry=dists(TS["atoms"]),
           ts_converged=bool(TS.get("converged")), ts_n_imag=fT["n_imag"], ts_imag_cm=fT["imag_cm"],
           ts_mode_on_hydride_atoms=fT["ts_mode_on_driven_atoms"],
           scan_dE_kcal=[round((p["E"] - R["E"]) * rr.HARTREE_KCAL, 2) for p in scan], G={}, wall_s=time.time() - t0)
for T in rr.TEMPS:
    dg = ((fT["E"] + fT["Gcorr"][str(T)]) - (fR["E"] + fR["Gcorr"][str(T)])) * rr.HARTREE_KCAL
    out["G"][str(T)] = dict(dG_dagger_kcal=dg, k_per_s=rr.KB_H * T * np.exp(-dg / (rr.R_KCAL * T)))
g = out["ts_geometry"]
good = (out["ts_converged"] and out["ts_n_imag"] == 1 and (out["ts_mode_on_hydride_atoms"] or 0) > 0.3
        and 1.2 < g["H_C2"] < 1.8 and 1.2 < g["H_C1"] < 1.8)
out["ts_status"] = "verified hydride-shift TS" if good else "UNVERIFIED - see geometry / scan"
json.dump(out, open(os.path.join("results", tag + ".json"), "w"), indent=1)
rr.log(tag, f"DONE dG‡(121C)={out['G']['394.15']['dG_dagger_kcal']:.1f} kcal/mol, {out['ts_status']}")
