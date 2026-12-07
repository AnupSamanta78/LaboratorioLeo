"""
LaboratorioLeo Step 2.2: the irreversible step toward the CEL-type product, taurine vs lysine.

Reaction (intramolecular Cannizzaro / 1,2-hydride shift, the accepted route to CEL; Glomb et al.,
J Agric Food Chem 2018, PMID 29436827; Int J Mol Sci 2022, PMC8998464):
    R-N=C(CH3)-CH(OH)2  (ketimine of methylglyoxal, aldehyde hydrated)  + H2PO4-
        ->  R-NH-CH(CH3)-COOH  (N-carboxyethyl product)  + H2PO4-
H2PO4- acts as a two-way catalyst: its P-OH protonates the imine N while one P-O(-) takes the
gem-diol O-H proton, as the C1-H hydride moves to the imine carbon C2.
    E_tau: R = CH2CH2SO3- (taurine)  -> N-carboxyethyl-taurine,   total charge -2
    E_lys: R = n-butyl (lysine model) -> CEL analogue,            total charge -1

Starting geometries are pre-shaped with GFN2-xTB / ALPB water (tblite), holding the two
hydrogen bonds at 1.8 A, then released and relaxed. Writes reactions.json in the format of
run_reaction.py: name -> {atoms, charge, spin, drive [[i, j, target], ...], notes}.
"""
import json

import numpy as np
from ase import Atoms
from ase.constraints import FixBondLengths
from ase.optimize import BFGS
from rdkit import Chem
from rdkit.Chem import AllChem
from tblite.ase import TBLite

CASES = {
    "E_tau": ("[O-]S(=O)(=O)CCN=C(C)C(O)O", -1, "taurine"),
    "E_lys": ("CCCCN=C(C)C(O)O", 0, "lysine (n-butylamine model)"),
}
H2PO4 = "OP(=O)(O)[O-]"


def unit(v):
    return v / np.linalg.norm(v)


def xtb(ch):
    return TBLite(method="GFN2-xTB", solvation=("alpb", "water"), charge=ch, verbosity=0,
                  max_iterations=500)


def mol3d(smiles, n=60, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed))
    AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    return m, cids


def build(smiles, ch_sub):
    m, cids = mol3d(smiles)
    # N=C2(C)-C1(H)(O-H)(O-H)
    n, c2, c1 = _match(m)
    h1 = [a.GetIdx() for a in m.GetAtomWithIdx(c1).GetNeighbors() if a.GetSymbol() == "H"][0]
    ohs = [a.GetIdx() for a in m.GetAtomWithIdx(c1).GetNeighbors() if a.GetSymbol() == "O"]

    def oh_h(o):
        return [a.GetIdx() for a in m.GetAtomWithIdx(o).GetNeighbors() if a.GetSymbol() == "H"][0]

    # conformer + hydroxyl where the O-H hydrogen sits close to N (room for a bridging phosphate),
    # and the C1-H points toward C2's pi face (small H1-C1-C2-N dihedral away from 180 is fine)
    best = None
    for k in cids:
        x = m.GetConformer(k).GetPositions()
        for o in ohs:
            s = np.linalg.norm(x[oh_h(o)] - x[n])
            if best is None or s < best[0]:
                best = (s, k, o)
    _, k, o = best
    ho = oh_h(o)
    x = m.GetConformer(k).GetPositions()
    sym = [a.GetSymbol() for a in m.GetAtoms()]

    p, pc = mol3d(H2PO4, n=5)
    px = p.GetConformer(pc[0]).GetPositions()
    psym = [a.GetSymbol() for a in p.GetAtoms()]
    # phosphate atoms: O(H)0 P1 O2 O(H)3 O-4 ; acidic H on O0
    hp = [a.GetIdx() for a in p.GetAtomWithIdx(0).GetNeighbors() if a.GetSymbol() == "H"][0]
    mid = (x[n] + x[ho]) / 2
    away = unit(mid - (x[c1] + x[c2]) / 2)
    px = px - px[1] + mid + 2.6 * away
    at = Atoms(sym + psym, positions=np.vstack([x, px]))
    ch = ch_sub - 1
    at.calc = xtb(ch)
    off = len(sym)
    hP, oP_minus = off + hp, off + 4
    pairs = ((hP, n), (oP_minus, ho))
    for d in (3.0, 2.4, 1.8):
        pos = at.get_positions()
        for i, j in pairs:
            v = pos[i] - pos[j]
            pos[off:] += unit(v) * (d - np.linalg.norm(v)) * 0.5
        at.set_positions(pos)
        at.set_constraint(FixBondLengths(list(pairs)))
        BFGS(at, logfile=None).run(fmax=0.05, steps=400)
        at.set_constraint()
    BFGS(at, logfile=None).run(fmax=0.02, steps=800)
    drive = [[h1, c2, 1.10], [hP, n, 1.03], [ho, oP_minus, 1.00]]
    dists = {"H1..C2": at.get_distance(h1, c2), "H(P)..N": at.get_distance(hP, n),
             "H(O)..O(P)": at.get_distance(ho, oP_minus)}
    return at, ch, drive, dists


def _match(m):
    patt = Chem.MolFromSmarts("[NX2]=[CX3]([CH3])[CX4]([OX2H1])[OX2H1]")
    mt = m.GetSubstructMatch(patt)
    return mt[0], mt[1], mt[3]


def main():
    out = {}
    for name, (smi, ch_sub, label) in CASES.items():
        at, ch, drive, dists = build(smi, ch_sub)
        out[name] = dict(atoms=[[s, [float(v) for v in p]] for s, p in
                                zip(at.get_chemical_symbols(), at.get_positions())],
                         charge=ch, spin=0, drive=drive,
                         notes=f"Phosphate-assisted 1,2-hydride shift to the CEL-type product, {label}")
        print(f"{name}: {len(at)} atoms, charge {ch:+d}; after xTB pre-shaping: "
              + ", ".join(f"{k} {v:.2f} A" for k, v in dists.items()))
    json.dump(out, open("reactions.json", "w"), indent=1)


if __name__ == "__main__":
    main()
