"""
LaboratorioLeo Step 2.2 DFT pilot - build starting structures.

Reaction (both nutrients): phosphate-catalysed water loss from the methylglyoxal carbinolamine
    R-NH-CH(OH)-C(=O)CH3 + H2PO4-  ->  R-N=CH-C(=O)CH3 + H2O + H2PO4-
H2PO4- acts as a two-way catalyst: its P-OH gives a proton to the leaving OH while one of its
P-O(-) oxygens takes the N-H proton, as the C-O bond breaks (concerted, eight-membered ring).
    D_tau: R = CH2CH2SO3- (taurine), total charge -2
    D_lys: R = n-butyl (lysine epsilon-amine model), total charge -1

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
    "D_tau": ("[O-]S(=O)(=O)CCNC(O)C(=O)C", -1, "taurine"),
    "D_lys": ("CCCCNC(O)C(=O)C", 0, "lysine (n-butylamine model)"),
}
H2PO4 = "OP(=O)(O)[O-]"


def unit(v):
    return v / np.linalg.norm(v)


def xtb(ch):
    return TBLite(method="GFN2-xTB", solvation=("alpb", "water"), charge=ch, verbosity=0,
                  max_iterations=500)


def mol3d(smiles, n=40, seed=5):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed))
    AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    return m, cids


def build(smiles, ch_sub):
    m, cids = mol3d(smiles)
    n, c, o = m.GetSubstructMatch(Chem.MolFromSmarts("[NX3;H1][CX4]([OX2H1])"))
    hn = [a.GetIdx() for a in m.GetAtomWithIdx(n).GetNeighbors() if a.GetSymbol() == "H"][0]
    # conformer where H(N) and the leaving O point the same way (room for a bridging phosphate)
    def score(k):
        x = m.GetConformer(k).GetPositions()
        return np.linalg.norm(x[hn] - x[o])
    x = m.GetConformer(min(cids, key=score)).GetPositions()
    sym = [a.GetSymbol() for a in m.GetAtoms()]

    p, pc = mol3d(H2PO4, n=5)
    px = p.GetConformer(pc[0]).GetPositions()
    psym = [a.GetSymbol() for a in p.GetAtoms()]
    # phosphate atoms: O(H)0 P1 O2 O(H)3 O-4 ; acidic H on O0
    hp = [a.GetIdx() for a in p.GetAtomWithIdx(0).GetNeighbors() if a.GetSymbol() == "H"][0]
    # place P roughly 3.4 A out from the midpoint of H(N) and O(leaving), away from the backbone
    mid = (x[hn] + x[o]) / 2
    away = unit(mid - x[c])
    target_p = mid + 2.6 * away
    px = px - px[1] + target_p
    allsym = sym + psym
    allx = np.vstack([x, px])
    at = Atoms(allsym, positions=allx)
    ch = ch_sub - 1
    at.calc = xtb(ch)
    off = len(sym)
    hP, oP_minus = off + hp, off + 4
    # pull the two hydrogen bonds into place in stages, then hold them at 1.8 A while relaxing
    for d in (3.0, 2.4, 1.8):
        pos = at.get_positions()
        for i, j in ((hP, o), (oP_minus, hn)):
            v = pos[i] - pos[j]
            shift = unit(v) * (d - np.linalg.norm(v))
            # move the whole phosphate (rigid shift) for the first pair, then just relax
            pos[off:] += shift * 0.5
        at.set_positions(pos)
        at.set_constraint(FixBondLengths([(hP, o), (oP_minus, hn)]))
        BFGS(at, logfile=None).run(fmax=0.05, steps=400)
        # re-impose exact distances by small moves and relax again
        at.set_constraint()
    at.set_constraint()
    BFGS(at, logfile=None).run(fmax=0.02, steps=800)
    pos = at.get_positions()
    drive = [[c, o, 2.60], [hP, o, 1.00], [hn, oP_minus, 1.00]]
    dists = {"C-O": at.get_distance(c, o), "H(P)..O(leaving)": at.get_distance(hP, o),
             "O(P)..H(N)": at.get_distance(oP_minus, hn)}
    return at, ch, drive, dists


def main():
    out = {}
    for name, (smi, ch_sub, label) in CASES.items():
        at, ch, drive, dists = build(smi, ch_sub)
        out[name] = dict(atoms=[[s, [float(v) for v in p]] for s, p in
                                zip(at.get_chemical_symbols(), at.get_positions())],
                         charge=ch, spin=0, drive=drive,
                         notes=f"Phosphate-catalysed water loss, MGO carbinolamine of {label}")
        print(f"{name}: {len(at)} atoms, charge {ch:+d}; after xTB pre-shaping: "
              + ", ".join(f"{k} {v:.2f} A" for k, v in dists.items()))
    json.dump(out, open("reactions.json", "w"), indent=1)


if __name__ == "__main__":
    main()
