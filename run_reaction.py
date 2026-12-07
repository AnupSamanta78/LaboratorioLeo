"""
LaboratorioLeo Step 2.1 - one reaction: reactant -> scan -> transition state -> product.

python run_reaction.py <name> [--quick]

Level (same as Step 1): B3LYP/def2-SVP, density fitting, IEF-PCM water for
geometries and energies. Step 2.1 differences from Step 1:
  * Hessians are computed WITH the water model (needed to check transition states)
  * quasi-RRHO free energies (Grimme), so floppy low-frequency modes are not overcounted
  * free energies at 298.15 K (25 C) and 394.15 K (121 C, retort)

Stages, each saved to results/<name>/ so a rerun resumes where it stopped:
  R    optimise the starting complex (reactant)
  scan move the reaction distances in steps, optimising everything else
  TS   transition-state search from the highest scan point (analytic Hessian)
  P    optimise the last scan point (product)
  freq frequencies + free energies for R, TS, P; spin density on the metal
Final summary: results/<name>.json
"""
import argparse
import json
import os
import sys
import tempfile
import time

import numpy as np
from pyscf import gto, dft, lib
from pyscf.hessian import thermo

HARTREE_KCAL = 627.509
KB_H = 2.083661912e10      # k_B / h in s^-1 K^-1
R_KCAL = 1.987204e-3
TEMPS = (298.15, 394.15)

CONV = dict(convergence_energy=1e-6, convergence_grms=3e-4, convergence_gmax=4.5e-4,
            convergence_drms=1.2e-3, convergence_dmax=1.8e-3)
CONV_LOOSE = dict(convergence_energy=1e-4, convergence_grms=1e-3, convergence_gmax=3e-3,
                  convergence_drms=2e-2, convergence_dmax=4e-2)   # LOOSE=1: floppy phosphate complexes
CONV_SCAN = dict(convergence_energy=5e-6, convergence_grms=1e-3, convergence_gmax=1.5e-3,
                 convergence_drms=4e-3, convergence_dmax=6e-3)


def log(name, msg):
    print(f"[{time.strftime('%H:%M:%S')}] [{name}] {msg}", flush=True)


def make_mf(mol, quick):
    mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
    mf.xc = "b3lyp"
    mf.grids.level = 1 if quick else 3
    mf.conv_tol = 1e-6 if quick else 1e-9
    mf.max_cycle = 300
    if mol.spin:
        mf.level_shift = 0.2            # helps open-shell metal SCF converge
        mf.max_cycle = 500
        mf.diis_space = 12
    mf = mf.density_fit()
    mf = mf.PCM()
    mf.with_solvent.method = "IEF-PCM"
    mf.with_solvent.eps = 78.36
    return mf


def converged_scf(mol, quick):
    """SCF that must converge: normal DIIS first, then second-order (Newton) fallback.
    Version 2 fix: copper runs crashed in v1 when one SCF failed to converge."""
    mf = make_mf(mol, quick)
    e = mf.kernel()
    if not mf.converged:
        dm = mf.make_rdm1()
        mf = mf.newton()
        mf.max_cycle = 100
        e = mf.kernel(dm)
    return mf, float(e), bool(mf.converged)


def build_mol(atoms, charge, spin, basis):
    return gto.M(atom=[(s, tuple(x)) for s, x in atoms], basis=basis, charge=charge,
                 spin=spin, verbose=0, max_memory=int(os.environ.get("MEM", "12000")))


def mol_atoms(mol):
    xyz = mol.atom_coords() * lib.param.BOHR
    return [[mol.atom_symbol(i), [float(v) for v in xyz[i]]] for i in range(mol.natm)]


def write_xyz(path, atoms, comment=""):
    with open(path, "w") as f:
        f.write(f"{len(atoms)}\n{comment}\n")
        for s, (x, y, z) in atoms:
            f.write(f"{s:2s} {x:12.6f} {y:12.6f} {z:12.6f}\n")


def dist(atoms, i, j):
    return float(np.linalg.norm(np.array(atoms[i][1]) - np.array(atoms[j][1])))


def run_opt(mol, quick, constraints=None, transition=False, conv=CONV, maxsteps=300):
    mf = make_mf(mol, quick)
    kw = dict(conv)
    if transition:
        kw.update(transition=True, hessian=True)    # analytic PCM Hessian at the start
    cfile = None
    if constraints:
        fd, cfile = tempfile.mkstemp(suffix=".txt", dir=".")
        with os.fdopen(fd, "w") as f:
            f.write("$set\n" + "".join(f"distance {i+1} {j+1} {d:.4f}\n" for i, j, d in constraints))
    try:
        from pyscf.geomopt.geometric_solver import kernel
        # assert_convergence=False: one slow SCF step no longer aborts the whole
        # optimisation (the v1 copper crash); final energies are checked below
        conv_ok, mol_opt = kernel(mf, constraints=cfile, maxsteps=maxsteps,
                                  assert_convergence=False, **kw)
    finally:
        if cfile:
            os.remove(cfile)
    _, e, scf_ok = converged_scf(mol_opt, quick)
    return conv_ok and scf_ok, mol_opt, e


def metal_spin(mf, mol):
    """Mulliken spin population on the metal (unpaired electrons sitting on Cu/Fe)."""
    idx = [i for i in range(mol.natm) if mol.atom_symbol(i) in ("Cu", "Fe")]
    if not idx or not mol.spin:
        return None
    dm = mf.make_rdm1()
    s = mf.get_ovlp()
    pa = np.einsum("ij,ji->i", dm[0], s)
    pb = np.einsum("ij,ji->i", dm[1], s)
    spin_ao = pa - pb
    labels = mol.aoslice_by_atom()
    p0, p1 = labels[idx[0]][2], labels[idx[0]][3]
    return float(spin_ao[p0:p1].sum())


def freq_and_g(mol, quick, driven):
    mf, e, scf_ok = converged_scf(mol, quick)
    s2 = float(mf.spin_square()[0]) if mol.spin else 0.0
    msp = metal_spin(mf, mol)
    hess = mf.Hessian().kernel()
    fr = thermo.harmonic_analysis(mol, hess)
    nu = fr["freq_wavenumber"]
    imag = [float(abs(v.imag)) for v in np.atleast_1d(nu) if np.iscomplexobj(v) and abs(v.imag) > 30]
    real = sorted(float(v.real) for v in np.atleast_1d(nu) if not (np.iscomplexobj(v) and abs(v.imag) > 1e-6))
    gcorr = {}
    for T in TEMPS:
        th = thermo.thermo(mf, fr["freq_au"], T, 101325, qrrho=True)
        gcorr[str(T)] = float(th["G_tot"][0] - e)
    involve = None
    if imag:
        k = int(np.argmax([abs(v.imag) if np.iscomplexobj(v) else 0 for v in np.atleast_1d(nu)]))
        mode = fr["norm_mode"][k]
        amp = (mode ** 2).sum(axis=1)
        involve = float(amp[sorted(set(driven))].sum() / amp.sum())
    return dict(E=e, scf_converged=scf_ok, Gcorr=gcorr, n_imag=len(imag), imag_cm=imag, lowest_real_cm=real[:3],
                S2=s2, metal_spin=msp, ts_mode_on_driven_atoms=involve)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--quick", action="store_true", help="tiny basis, few steps: pipeline test only")
    a = ap.parse_args()
    rx = json.load(open("reactions.json"))[a.name]
    tag = a.name + ("_quick" if a.quick else "")
    wd = os.path.join("results", tag)
    os.makedirs(wd, exist_ok=True)
    basis = "sto-3g" if a.quick else "def2-svp"
    nscan = 4 if a.quick else int(os.environ.get("NSCAN", "12"))
    maxs = 25 if a.quick else 300
    q, sp, drive = rx["charge"], rx["spin"], rx["drive"]
    driven = [i for i, j, _ in drive] + [j for i, j, _ in drive]
    st = lambda k: os.path.join(wd, k + ".json")
    t0 = time.time()

    # ---- R: reactant ----
    if not os.path.exists(st("R")):
        log(tag, "optimising reactant")
        ok, m, e = run_opt(build_mol(rx["atoms"], q, sp, basis), a.quick, maxsteps=maxs,
                           conv=CONV_LOOSE if os.environ.get("LOOSE") else CONV)
        json.dump(dict(atoms=mol_atoms(m), E=e, converged=ok), open(st("R"), "w"))
        write_xyz(os.path.join(wd, "R.xyz"), mol_atoms(m), f"{tag} reactant E={e:.8f}")
        log(tag, f"reactant done E={e:.6f} conv={ok} ({time.time()-t0:.0f}s)")
    R = json.load(open(st("R")))

    # ---- scan ----
    if not os.path.exists(st("scan")):
        start = [dist(R["atoms"], i, j) for i, j, _ in drive]
        pts, atoms = [dict(step=0, E=R["E"], atoms=R["atoms"], d=start)], R["atoms"]
        for k in range(1, nscan + 1):
            f = k / nscan
            target = [s + f * (t - s) for s, (_, _, t) in zip(start, drive)]
            cons = [(i, j, d) for (i, j, _), d in zip(drive, target)]
            ok, m, e = run_opt(build_mol(atoms, q, sp, basis), a.quick, constraints=cons,
                               conv=CONV_LOOSE if os.environ.get("LOOSE") else CONV_SCAN, maxsteps=maxs)
            atoms = mol_atoms(m)
            pts.append(dict(step=k, E=e, atoms=atoms, d=target, converged=ok))
            log(tag, f"scan {k}/{nscan} d={[round(x, 2) for x in target]} "
                     f"dE={(e - R['E']) * HARTREE_KCAL:+.1f} kcal/mol")
            json.dump(pts, open(os.path.join(wd, "scan_partial.json"), "w"))
        json.dump(pts, open(st("scan"), "w"))
        with open(os.path.join(wd, "scan.xyz"), "w"):
            pass
        for p in pts:
            with open(os.path.join(wd, "scan.xyz"), "a") as fh:
                fh.write(f"{len(p['atoms'])}\nstep {p['step']} E={p['E']:.8f}\n")
                fh.writelines(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in p["atoms"])
    scan = json.load(open(st("scan")))
    interior = scan[1:-1] if len(scan) > 2 else scan
    top = max(interior, key=lambda p: p["E"])
    scan_barrier = (top["E"] - R["E"]) * HARTREE_KCAL

    # ---- TS ----
    if not os.path.exists(st("TS")):
        log(tag, f"TS search from scan step {top['step']} (scan barrier {scan_barrier:+.1f} kcal/mol)")
        try:
            ok, m, e = run_opt(build_mol(top["atoms"], q, sp, basis), a.quick, transition=True,
                               maxsteps=60 if a.quick else 200)
            res = dict(atoms=mol_atoms(m), E=e, converged=ok)
        except Exception as ex:          # keep going: the scan estimate is still reported
            res = dict(atoms=top["atoms"], E=top["E"], converged=False, error=str(ex))
        json.dump(res, open(st("TS"), "w"))
        write_xyz(os.path.join(wd, "TS.xyz"), res["atoms"], f"{tag} TS E={res['E']:.8f}")
        log(tag, f"TS done conv={res['converged']} ({time.time()-t0:.0f}s)")
    TS = json.load(open(st("TS")))

    # ---- P: product ----
    if not os.path.exists(st("P")):
        log(tag, "optimising product")
        ok, m, e = run_opt(build_mol(scan[-1]["atoms"], q, sp, basis), a.quick, maxsteps=maxs,
                           conv=CONV_LOOSE if os.environ.get("LOOSE") else CONV)
        json.dump(dict(atoms=mol_atoms(m), E=e, converged=ok), open(st("P"), "w"))
        write_xyz(os.path.join(wd, "P.xyz"), mol_atoms(m), f"{tag} product E={e:.8f}")
    P = json.load(open(st("P")))

    # ---- frequencies ----
    fq = {}
    for k, S in (("R", R), ("TS", TS), ("P", P)):
        fpath = st("freq_" + k)
        if not os.path.exists(fpath):
            log(tag, f"frequencies {k}")
            json.dump(freq_and_g(build_mol(S["atoms"], q, sp, basis), a.quick, driven), open(fpath, "w"))
        fq[k] = json.load(open(fpath))

    # ---- summary ----
    # did the reaction start by itself while optimising the reactant?
    built = [dist(rx["atoms"], i, j) for i, j, _ in drive]
    relaxed = [dist(R["atoms"], i, j) for i, j, _ in drive]
    drift = max(abs(r - b) / max(abs(t - b), 1e-3) for b, r, (_, _, t) in zip(built, relaxed, drive))
    out = dict(name=a.name, notes=rx["notes"], charge=q, spin=sp, basis=basis,
               reactant_converged=bool(R.get("converged")),
               reactant_drift_toward_product=float(drift),
               scan_barrier_kcal=scan_barrier,
               dE_dagger_kcal=(fq["TS"]["E"] - fq["R"]["E"]) * HARTREE_KCAL,
               dE_rxn_kcal=(fq["P"]["E"] - fq["R"]["E"]) * HARTREE_KCAL,
               ts_converged=bool(TS.get("converged")), ts_n_imag=fq["TS"]["n_imag"],
               ts_imag_cm=fq["TS"]["imag_cm"], ts_mode_on_driven_atoms=fq["TS"]["ts_mode_on_driven_atoms"],
               R_n_imag=fq["R"]["n_imag"], P_n_imag=fq["P"]["n_imag"],
               scf_unconverged=[k for k in ("R", "TS", "P") if not fq[k].get("scf_converged", True)],
               metal_spin=dict(R=fq["R"]["metal_spin"], TS=fq["TS"]["metal_spin"], P=fq["P"]["metal_spin"]),
               S2=dict(R=fq["R"]["S2"], TS=fq["TS"]["S2"], P=fq["P"]["S2"]),
               G={}, wall_s=time.time() - t0)
    for T in TEMPS:
        gR = fq["R"]["E"] + fq["R"]["Gcorr"][str(T)]
        gT = fq["TS"]["E"] + fq["TS"]["Gcorr"][str(T)]
        gP = fq["P"]["E"] + fq["P"]["Gcorr"][str(T)]
        dg = (gT - gR) * HARTREE_KCAL
        out["G"][str(T)] = dict(dG_dagger_kcal=dg, dG_rxn_kcal=(gP - gR) * HARTREE_KCAL,
                                k_per_s=KB_H * T * np.exp(-dg / (R_KCAL * T)))
    good = out["ts_converged"] and out["ts_n_imag"] == 1 and (out["ts_mode_on_driven_atoms"] or 0) > 0.3
    out["ts_status"] = "verified TS" if good else "UNVERIFIED - use scan barrier as estimate"
    json.dump(out, open(os.path.join("results", tag + ".json"), "w"), indent=1)
    g = out["G"]["394.15"]
    log(tag, f"DONE dG‡(121C)={g['dG_dagger_kcal']:.1f} kcal/mol, k={g['k_per_s']:.2e}/s, "
             f"{out['ts_status']} ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    sys.exit(main())
