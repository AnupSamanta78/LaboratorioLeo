"""
LaboratorioLeo Step 2.2 - screening the water-loss (dehydration) step, taurine vs lysine.

carbinolamine R-NH-CH(OH)-C(=O)X  ->  imine R-N=CH-C(=O)X + H2O     (X = H for GO, CH3 for MGO)

Water-assisted, neutral mechanism: one explicit water takes the N-H proton and hands a proton to
the leaving OH as the C-O bond breaks (concerted path driven by three distances together:
C-O 1.43 -> 2.7, H(N)...O(water) -> 1.0, H(water)...O(leaving) -> 1.0), 16 steps, forward and
backward passes, lower energy kept at each point. GFN2-xTB / ALPB water. Electronic energies.
Barrier = highest point - starting complex. Screening level only.
"""
import json
import time

import numpy as np
from ase import Atoms
from ase.constraints import FixBondLengths
from ase.optimize import BFGS
from rdkit import Chem
from rdkit.Chem import AllChem
from tblite.ase import TBLite

EV_KCAL = 23.0605
CASES = {
    ("taurine", "GO"): ("[O-]S(=O)(=O)CCNC(O)C=O", -1),
    ("lysine", "GO"): ("CCCCNC(O)C=O", 0),
    ("taurine", "MGO"): ("[O-]S(=O)(=O)CCNC(O)C(=O)C", -1),
    ("lysine", "MGO"): ("CCCCNC(O)C(=O)C", 0),
}


def unit(v):
    return v / np.linalg.norm(v)


def xtb(ch):
    return TBLite(method="GFN2-xTB", solvation=("alpb", "water"), charge=ch, verbosity=0,
                  max_iterations=500)


def build(smiles):
    """Carbinolamine conformer with N-H and C-OH roughly syn, plus a bridging water."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    patt = Chem.MolFromSmarts("[NX3;H1][CX4]([OX2H1])")
    n, c, o = m.GetSubstructMatch(patt)
    hn = [a.GetIdx() for a in m.GetAtomWithIdx(n).GetNeighbors() if a.GetSymbol() == "H"][0]
    ho = [a.GetIdx() for a in m.GetAtomWithIdx(o).GetNeighbors() if a.GetSymbol() == "H"][0]
    cids = AllChem.EmbedMultipleConfs(m, numConfs=60, randomSeed=3)
    AllChem.MMFFOptimizeMoleculeConfs(m)
    # pick the conformer where H(N) and O(H) are closest (ready for a water bridge)
    best = min(cids, key=lambda k: np.linalg.norm(m.GetConformer(k).GetPositions()[hn]
                                                   - m.GetConformer(k).GetPositions()[o]))
    x = m.GetConformer(best).GetPositions()
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    # water oxygen 1.9 A beyond H(N), roughly toward the leaving O side
    mid = (x[hn] + x[o]) / 2
    away = unit(mid - x[c])
    wo = x[hn] + 1.9 * unit(unit(x[hn] - x[n]) + 0.6 * away)
    wh1 = wo + 0.97 * unit(x[o] - wo)                 # points at the leaving oxygen
    wh2 = wo + 0.97 * unit(np.cross(wh1 - wo, away) + 0.4 * (wo - x[n]))
    sym += ["O", "H", "H"]
    x = np.vstack([x, wo, wh1, wh2])
    nw = len(sym) - 3
    return Atoms(sym, positions=x), dict(N=n, C=c, O=o, HN=hn, HO=ho, OW=nw, HW1=nw + 1)


def relax(at, fix=None, steps=800):
    at.set_constraint(FixBondLengths(fix) if fix else None)
    BFGS(at, logfile=None).run(fmax=0.03, steps=steps)
    at.set_constraint()
    return at.get_potential_energy()


def set_d(at, i, j, d):
    """Move atom j along i->j to set distance d (small adjustments, then relaxed)."""
    p = at.get_positions()
    v = p[j] - p[i]
    p[j] = p[i] + unit(v) * d
    at.set_positions(p)


def run(key):
    smi, ch = CASES[key]
    at, ix = build(smi)
    at.calc = xtb(ch)
    pairs = [(ix["C"], ix["O"]), (ix["OW"], ix["HN"]), (ix["O"], ix["HW1"])]
    e0 = relax(at, fix=[(ix["C"], ix["O"])])          # pre-relax with the C-O bond held
    e0 = relax(at)                                    # then fully
    start = [at.get_distance(i, j) for i, j in pairs]
    target = [2.7, 1.0, 1.0]
    nst = 16

    def sweep(order):
        out = {}
        for k in order:
            f = k / nst
            for (i, j), s, t in zip(pairs, start, target):
                set_d(at, i, j, s + f * (t - s))
            out[k] = (relax(at, fix=pairs), at.get_positions().copy())
        return out

    fwd = sweep(range(1, nst + 1))
    bwd = sweep(range(nst, 0, -1))
    prof = [(0, 0.0)] + [(k, (min(fwd[k][0], bwd[k][0]) - e0) * EV_KCAL) for k in range(1, nst + 1)]
    prod = at.copy()
    prod.calc = xtb(ch)
    prod.set_positions(fwd[nst][1])
    e_p = relax(prod)
    top = max(prof[1:-1], key=lambda t: t[1])
    jump = max(abs(prof[i + 1][1] - prof[i][1]) for i in range(len(prof) - 1))
    return dict(case=f"{key[0]}+{key[1]}", barrier=top[1], at_step=top[0],
                product_rel=(e_p - e0) * EV_KCAL, start_dists=start,
                final_CO=float(prod.get_distance(ix["C"], ix["O"])), max_jump=jump, profile=prof)


def main():
    t0 = time.time()
    res = []
    for key in CASES:
        r = run(key)
        res.append(r)
        print(f"[{time.time()-t0:5.0f}s] {r['case']:12s} dehydration barrier {r['barrier']:5.1f} "
              f"(step {r['at_step']}/16) | imine+H2O complex {r['product_rel']:6.1f} | "
              f"C-O after {r['final_CO']:.2f} A | largest step change {r['max_jump']:.1f}", flush=True)
    json.dump(res, open("dehydration_scan.json", "w"), indent=1)


if __name__ == "__main__":
    main()
