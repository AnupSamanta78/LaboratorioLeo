"""
LaboratorioLeo Step 2.2 - xTB screening: which nutrient do the carbonyl fragments attack first?

Electrophiles: glyoxal (GO), methylglyoxal (MGO, aldehyde carbon), malondialdehyde (MDA, as the
neutral enol beta-hydroxyacrolein, attack at the aldehyde carbon).
Nucleophiles (reactive forms): taurine amine (H2N-CH2CH2-SO3-), n-butylamine (lysine epsilon-amine
model), methylguanidine (arginine), methanethiolate (cysteine).

For each pair: pre-reaction complex with one explicit water H-bonded to the carbonyl O ->
relaxed scan of the nucleophile-carbon distance (3.2 -> 1.55 A, rigidly moving the nucleophile,
then optimising everything else with that distance fixed) -> unconstrained optimisation of the
last point (adduct). Level: GFN2-xTB, ALPB water (tblite). Electronic energies only.

Outputs per pair: scan barrier (highest point - complex) and adduct energy (adduct - complex),
kcal/mol. Then food-pH corrections (reactive fraction of each nucleophile) for ranking.
This is a SCREEN: semi-quantitative ranking to choose DFT targets, not final numbers.
"""
import json
import sys
import time

import numpy as np
from ase import Atoms
from ase.constraints import FixBondLengths
from ase.optimize import BFGS
from rdkit import Chem
from rdkit.Chem import AllChem
from tblite.ase import TBLite

EV_KCAL = 23.0605
SCAN = np.round(np.arange(3.2, 1.50, -0.1), 3)

ELECTROPHILES = {
    # smiles, index of attacked carbon, index of its carbonyl O (after AddHs, heavy atoms first)
    "GO": ("O=CC=O", 1, 0),
    "MGO": ("O=CC(=O)C", 1, 0),          # aldehyde carbon
    "MDA": ("O=C/C=C\\O", 1, 0),          # (Z)-3-hydroxyacrolein, aldehyde carbon
}
NUCLEOPHILES = {
    # smiles, index of attacking atom, charge, pKa of conjugate acid (for reactive fraction)
    "taurine": ("NCCS(=O)(=O)[O-]", 0, -1, 9.06),
    "lysine (butylamine)": ("NCCCC", 0, 0, 10.5),
    "arginine (methylguanidine)": ("CNC(=N)N", 3, 0, 13.8),     # attack by the imine N
    "cysteine (methanethiolate)": ("C[S-]", 1, -1, 8.3),
}


def conf(smiles, seed=1):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(m)
    return [a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions()


def unit(v):
    return v / np.linalg.norm(v)


def rot_to(a, b):
    a, b = unit(a), unit(b)
    v = np.cross(a, b)
    c = np.dot(a, b)
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3)
    k = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + k + k @ k * (1 / (1 + c))


def build(ename, nname):
    es, ex = conf(ELECTROPHILES[ename][0])
    ns, nx = conf(NUCLEOPHILES[nname][0])
    ic, io = ELECTROPHILES[ename][1], ELECTROPHILES[ename][2]
    ia = NUCLEOPHILES[nname][1]
    # carbonyl plane normal at the attacked carbon: approach along it (Burgi-Dunitz-ish)
    nbrs = [j for j in range(len(es)) if j != ic and np.linalg.norm(ex[j] - ex[ic]) < 1.6]
    normal = unit(np.cross(ex[nbrs[0]] - ex[ic], ex[nbrs[1]] - ex[ic]))
    approach = unit(normal + 0.35 * unit(ex[ic] - ex[io]))
    # orient nucleophile: lone-pair direction ~ away from its own neighbours
    nn = [j for j in range(len(ns)) if j != ia and np.linalg.norm(nx[j] - nx[ia]) < 1.9]
    lp = unit(-(sum(unit(nx[j] - nx[ia]) for j in nn)))
    r = rot_to(lp, -approach)
    nx = (nx - nx[ia]) @ r.T + ex[ic] + SCAN[0] * approach
    # water H-bonded to the carbonyl oxygen
    wdir = unit(ex[io] - ex[ic])
    wo = ex[io] + 2.8 * unit(wdir - 0.5 * approach)
    wh1 = wo + 0.97 * unit(ex[io] - wo)
    wh2 = wo + 0.97 * unit(np.cross(wh1 - wo, approach) + 0.3 * (wo - ex[io]))
    sym = es + ns + ["O", "H", "H"]
    pos = np.vstack([ex, nx, wo, wh1, wh2])
    charge = NUCLEOPHILES[nname][2]
    return Atoms(sym, positions=pos), ic, len(es) + ia, charge


def calc(charge):
    return TBLite(method="GFN2-xTB", solvation=("alpb", "water"), charge=charge,
                  verbosity=0, max_iterations=500)


def relax(atoms, fix=None, fmax=0.03, steps=600):
    atoms.set_constraint(FixBondLengths([fix]) if fix else None)
    BFGS(atoms, logfile=None).run(fmax=fmax, steps=steps)
    atoms.set_constraint()
    return atoms.get_potential_energy()


def set_distance(atoms, ic, ia, d, nuc_idx):
    pos = atoms.get_positions()
    v = pos[ia] - pos[ic]
    shift = unit(v) * (d - np.linalg.norm(v))
    pos[nuc_idx] += shift
    atoms.set_positions(pos)


def run_pair(ename, nname):
    atoms, ic, ia, charge = build(ename, nname)
    ne = len(conf(ELECTROPHILES[ename][0])[0])
    nn = len(conf(NUCLEOPHILES[nname][0])[0])
    nuc_idx = list(range(ne, ne + nn))
    atoms.calc = calc(charge)
    profile = []
    for k, d in enumerate(SCAN):
        set_distance(atoms, ic, ia, d, nuc_idx)
        e = relax(atoms, fix=(ic, ia))
        profile.append((float(d), float(e)))
    e0 = profile[0][1]
    rel = [(d, (e - e0) * EV_KCAL) for d, e in profile]
    top = max(rel[1:-1], key=lambda t: t[1])
    adduct = atoms.copy()
    adduct.calc = calc(charge)
    e_add = relax(adduct)
    d_final = float(adduct.get_distance(ic, ia))
    return dict(electrophile=ename, nucleophile=nname, charge=charge,
                barrier_kcal=top[1], barrier_at_A=top[0],
                adduct_kcal=(e_add - e0) * EV_KCAL, adduct_bond_A=d_final,
                bonded=d_final < 2.0, profile=rel)


def main():
    t0 = time.time()
    res = []
    for e in ELECTROPHILES:
        for n in NUCLEOPHILES:
            r = run_pair(e, n)
            res.append(r)
            print(f"[{time.time()-t0:5.0f}s] {e:4s} + {n:27s} scan barrier {r['barrier_kcal']:6.1f} "
                  f"(at {r['barrier_at_A']:.2f} A)  adduct {r['adduct_kcal']:6.1f}  "
                  f"bond {r['adduct_bond_A']:.2f} A {'(stays bonded)' if r['bonded'] else '(falls apart)'}",
                  flush=True)
    json.dump(res, open("screen_results.json", "w"), indent=1)

    # food-pH ranking: relative rate ~ fraction reactive x exp(-barrier/RT); concentration later
    print("\nRanking per fragment at pH 6.5 and 121 C (relative to lysine; same concentration):")
    RT = 1.987e-3 * 394.15
    for e in ELECTROPHILES:
        rows = [r for r in res if r["electrophile"] == e]
        ref = [r for r in rows if r["nucleophile"].startswith("lysine")][0]
        def rate(r):
            pka = NUCLEOPHILES[r["nucleophile"]][3]
            frac = 1 / (1 + 10 ** (pka - 6.5))
            b = max(r["barrier_kcal"], 0.0)
            return frac * np.exp(-b / RT)
        print(f"  {e}:")
        for r in sorted(rows, key=rate, reverse=True):
            pka = NUCLEOPHILES[r["nucleophile"]][3]
            print(f"    {r['nucleophile']:27s} reactive fraction {1/(1+10**(pka-6.5)):.1e}  "
                  f"relative rate vs lysine {rate(r)/rate(ref):.1e}"
                  + ("" if r["bonded"] else "  [adduct not stable at this level]"))


if __name__ == "__main__":
    sys.exit(main())
