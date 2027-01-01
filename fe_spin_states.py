"""
LaboratorioLeo - Step 3b, stage 1 (classical): iron spin states and iron + oxygen.

Question: for the iron species that can drive sugar and taurine oxidation in wet dog food,
which spin state is the ground state, and do standard classical methods (DFT functionals)
agree? Where they disagree, the hybrid quantum-classical workflow (stage 2) has a real job.

Systems (built from idealized octahedral geometry, then optimized in every spin state):
  feII_aq     [Fe(II)(H2O)6]2+          2S = 0, 2, 4   known ground state: high spin (2S = 4)
  feIII_aq    [Fe(III)(H2O)6]3+         2S = 1, 3, 5   known: high spin (2S = 5)
  ferryl      [Fe(IV)O(H2O)5]2+         2S = 2, 4      known (aqueous ferryl): 2S = 4, quintet
                                                       (Pestovsky et al., Angew Chem 2005)
  feO2        [Fe(H2O)5(O2)]2+ end-on   2S = 0, 2, 4, 6  the target: O2 bound to Fe(II)
  sugar_fe3   Step 2.1 C_Fe3 reactant   2S = 1, 3, 5   needs --sugar-xyz (fe_R.xyz on the VM)
The three known cases are the benchmarks: a method that gets them wrong is not trusted on feO2.

For each system and spin state:
  1. geometry optimization, B3LYP/def2-SVP, gas phase (geomeTRIC), unrestricted
  2. single-point energies with several functionals that are known to disagree on iron spin
     states: PBE (no exact exchange), TPSSh (10%), B3LYP* (15%), B3LYP (20%), PBE0 (25%)
  3. <S^2> as a spin-contamination check
Output: fe_spin_results.json, a table of spin-state gaps per functional, a flag wherever
functionals disagree on the ground state or the gap spread exceeds 5 kcal/mol, and an .xyz
file for every optimized structure (inputs for the 32-qubit stage).

Usage (VM; every finished state is saved, so a rerun resumes):
  python3 fe_spin_states.py --systems feII_aq feIII_aq ferryl feO2 --threads 48
  python3 fe_spin_states.py --systems sugar_fe3 --sugar-xyz fe_R.xyz --threads 48
  python3 fe_spin_states.py --systems feII_aq --no-opt --functionals B3LYP PBE   # quick test
"""
import argparse
import json
import os
import time

import numpy as np

HARTREE_KCAL = 627.509

SYSTEMS = {
    "feII_aq": dict(charge=2, spins=[0, 2, 4], known=4, desc="[Fe(II)(H2O)6]2+"),
    "feIII_aq": dict(charge=3, spins=[1, 3, 5], known=5, desc="[Fe(III)(H2O)6]3+"),
    "ferryl": dict(charge=2, spins=[2, 4], known=4, desc="[Fe(IV)O(H2O)5]2+"),
    "feO2": dict(charge=2, spins=[0, 2, 4, 6], known=None, desc="[Fe(H2O)5(O2)]2+ end-on"),
    "sugar_fe3": dict(charge=2, spins=[1, 3, 5], known=None, desc="Step 2.1 C_Fe3 reactant"),
}

# B3LYP* = B3LYP with 15% exact exchange (Reiher et al. 2001), written out explicitly
FUNCTIONALS = {
    "PBE": "PBE",
    "TPSSh": "TPSSH",
    "B3LYP*": ".15*HF + .13*SLATER + .72*B88, .81*LYP + .19*VWN_RPA",
    "B3LYP": "B3LYP",
    "PBE0": "PBE0",
}


def water(o, away, up):
    """Water with O at `o`, H atoms pointing away from Fe (direction `away`), in the plane
    of `away` and `up`. O-H 0.97 A, H-O-H 105 deg."""
    a = np.asarray(away, float); a /= np.linalg.norm(a)
    u = np.asarray(up, float); u -= a * (u @ a); u /= np.linalg.norm(u)
    h = np.deg2rad(52.5)
    return [("O", o), ("H", o + 0.97 * (np.cos(h) * a + np.sin(h) * u)),
            ("H", o + 0.97 * (np.cos(h) * a - np.sin(h) * u))]


def build(name, sugar_xyz=None):
    """Idealized starting structure (list of (symbol, xyz))."""
    if name == "sugar_fe3":
        lines = open(sugar_xyz).read().splitlines()
        n = int(lines[0].split()[0])
        return [(l.split()[0], np.array([float(v) for v in l.split()[1:4]])) for l in lines[2:2 + n]]
    axes = [np.array(v, float) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
    ups = [(0, 0, 1), (0, 0, 1), (0, 0, 1), (0, 0, 1), (1, 0, 0), (1, 0, 0)]
    r = {"feII_aq": 2.12, "feIII_aq": 2.02, "ferryl": 2.05, "feO2": 2.10}[name]
    atoms = [("Fe", np.zeros(3))]
    nwat = 6 if name in ("feII_aq", "feIII_aq") else 5
    for ax, up in list(zip(axes, ups))[:nwat]:
        atoms += water(r * ax, ax, up)
    if name == "ferryl":
        atoms.append(("O", np.array([0, 0, -1.62])))
    if name == "feO2":     # end-on, bent ~120 deg, Fe-O 1.95, O-O 1.30
        o1 = np.array([0, 0, -1.95])
        atoms += [("O", o1), ("O", o1 + 1.30 * np.array([np.sin(np.deg2rad(60)), 0, -np.cos(np.deg2rad(60))]))]
    return atoms


def atoms_str(atoms):
    return "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in atoms)


def write_xyz(path, atoms, comment):
    with open(path, "w") as f:
        f.write(f"{len(atoms)}\n{comment}\n{atoms_str(atoms)}\n")


def uks(mol, xc, dm0=None):
    from pyscf import dft
    mf = dft.UKS(mol).density_fit()
    mf.xc = xc
    mf.level_shift = 0.2
    mf.max_cycle = 300
    mf.conv_tol = 1e-8
    mf.kernel(dm0)
    if not mf.converged:
        mf = mf.newton()
        mf.kernel(mf.make_rdm1())
    return mf


def fe_spin_pop(mol, mf):
    """Mulliken spin population (alpha - beta) on the Fe atom."""
    dma, dmb = mf.make_rdm1()
    s = mol.intor("int1e_ovlp")
    pop = np.einsum("ij,ji->i", dma - dmb, s)
    sl = mol.aoslice_by_atom()
    ife = [i for i in range(mol.natm) if mol.atom_symbol(i) == "Fe"][0]
    return float(pop[sl[ife][2]:sl[ife][3]].sum())


def run_state(name, spin, atoms, a, out_dir):
    """Optimize (B3LYP) then single points with every functional; resumable."""
    from pyscf import gto
    tag = f"{name}_2S{spin}"
    fn = os.path.join(out_dir, tag + ".json")
    if os.path.exists(fn):
        return json.load(open(fn))
    charge = SYSTEMS[name]["charge"]
    mol = gto.M(atom=atoms_str(atoms), basis=a.basis, charge=charge, spin=spin, verbose=0)
    t0 = time.time()
    opt_ok = None
    if not a.no_opt:
        from pyscf.geomopt.geometric_solver import optimize
        mf = uks(mol, "B3LYP")
        try:
            mol = optimize(mf, maxsteps=a.max_steps)
            opt_ok = True
        except Exception as ex:       # keep the last geometry, flag it
            print(f"   {tag}: optimization did not converge ({ex.__class__.__name__}); using last geometry")
            opt_ok = False
    xyz = mol.atom_coords(unit="Angstrom")
    new_atoms = [(mol.atom_symbol(i), xyz[i]) for i in range(mol.natm)]
    write_xyz(os.path.join(out_dir, tag + ".xyz"), new_atoms, f"{SYSTEMS[name]['desc']} 2S={spin} B3LYP/{a.basis}")
    res = dict(system=name, spin=spin, opt_converged=opt_ok, energies={}, s2={}, fe_spin={})
    dm = None
    for f in a.functionals:
        mf = uks(mol, FUNCTIONALS[f], dm)
        dm = mf.make_rdm1()
        s2 = float(mf.spin_square()[0])
        fe = fe_spin_pop(mol, mf)
        res["energies"][f] = float(mf.e_tot)
        res["s2"][f] = s2
        res["fe_spin"][f] = fe
        print(f"   {tag} {f:7s} E={mf.e_tot:.6f}  <S^2>={s2:.3f} (ideal {spin/2*(spin/2+1):.3f})  "
              f"spin on Fe={fe:.2f}  conv={mf.converged}", flush=True)
    res["wall_s"] = time.time() - t0
    json.dump(res, open(fn, "w"), indent=1)
    return res


def report(results, functionals):
    print("\n==== Spin-state energies relative to the lowest state, kcal/mol (per functional) ====")
    summary = {}
    for name, states in results.items():
        spins = sorted(states)
        print(f"\n{SYSTEMS[name]['desc']}   (known ground state: "
              f"{'2S=' + str(SYSTEMS[name]['known']) if SYSTEMS[name]['known'] is not None else 'unknown - target'})")
        print("   " + f"{'2S':>4s} " + " ".join(f"{f:>9s}" for f in functionals))
        rel = {}
        for f in functionals:
            e = {s: states[s]["energies"].get(f) for s in spins}
            emin = min(v for v in e.values() if v is not None)
            rel[f] = {s: (e[s] - emin) * HARTREE_KCAL for s in spins}
        for s in spins:
            print("   " + f"{s:4d} " + " ".join(f"{rel[f][s]:9.1f}" for f in functionals))
        ground = {f: min(rel[f], key=rel[f].get) for f in functionals}
        agree = len(set(ground.values())) == 1
        spread = max(max(rel[f][s] for f in functionals) - min(rel[f][s] for f in functionals) for s in spins)
        known = SYSTEMS[name]["known"]
        wrong = [f for f in functionals if known is not None and ground[f] != known]
        print(f"   ground state by functional: {ground}")
        print(f"   functionals agree on ground state: {agree}; largest spread in a gap: {spread:.1f} kcal/mol")
        if known is not None:
            print("   benchmark: " + ("all functionals correct" if not wrong else f"WRONG ground state: {wrong}"))
        flag = (not agree) or spread > 5.0
        print("   -> " + ("DFT UNRELIABLE here: a candidate for the quantum stage" if flag else "DFT consistent here"))
        summary[name] = dict(relative_kcal=rel, ground=ground, agree=agree, spread_kcal=spread,
                             wrong_vs_known=wrong, quantum_candidate=flag)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--systems", nargs="+", default=["feII_aq", "feIII_aq", "ferryl", "feO2"], choices=list(SYSTEMS))
    ap.add_argument("--functionals", nargs="+", default=list(FUNCTIONALS), choices=list(FUNCTIONALS))
    ap.add_argument("--sugar-xyz", default=None, help="Step 2.1 C_Fe3 reactant .xyz, for sugar_fe3")
    ap.add_argument("--basis", default="def2-svp")
    ap.add_argument("--no-opt", action="store_true", help="skip optimization (quick test only)")
    ap.add_argument("--max-steps", type=int, default=100)
    ap.add_argument("--out", default="fe_spin")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", str(a.threads))
    from pyscf import lib
    lib.num_threads(a.threads)
    os.makedirs(a.out, exist_ok=True)
    if "sugar_fe3" in a.systems and not a.sugar_xyz:
        raise SystemExit("sugar_fe3 needs --sugar-xyz (e.g. fe_R.xyz)")
    results = {}
    t0 = time.time()
    for name in a.systems:
        atoms = build(name, a.sugar_xyz)
        print(f"[{time.time()-t0:6.0f}s] {SYSTEMS[name]['desc']}: {len(atoms)} atoms, spin states 2S = {SYSTEMS[name]['spins']}", flush=True)
        results[name] = {s: run_state(name, s, atoms, a, a.out) for s in SYSTEMS[name]["spins"]}
    summary = report(results, a.functionals)
    json.dump(dict(basis=a.basis, optimized=not a.no_opt, summary=summary,
                   states={n: {str(s): v for s, v in st.items()} for n, st in results.items()}),
              open(os.path.join(a.out, "fe_spin_results.json"), "w"), indent=1)
    print(f"\nSaved {a.out}/fe_spin_results.json and one .xyz per optimized state "
          f"(total {time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
