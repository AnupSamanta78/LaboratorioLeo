"""
LaboratorioLeo Step 2.2 - screening thermodynamics of the permanence path, taurine vs lysine.

For each fragment F (GO, MGO, MDA) and amine R-NH2 (taurine: R = CH2CH2SO3-, charge -1;
lysine model: R = n-butyl):
  reactants:     R-NH2 + F
  carbinolamine: first bond (reversible addition at the aldehyde carbon)
  imine / enaminal + H2O: after water loss
  permanent:     GO  -> N-carboxymethyl  (CML analogue)  R-NH-CH2-COOH
                 MGO -> N-carboxyethyl   (CEL analogue)  R-NH-CH(CH3)-COOH
                 MDA -> enaminal (N-propenal)             R-NH-CH=CH-CHO  (its own end point)

Level: GFN2-xTB, ALPB water (tblite/ASE). Per species: RDKit conformers -> xTB optimisation of the
lowest few -> numerical Hessian -> ideal-gas/harmonic free energy at 394.15 K (121 C) with a
1 atm -> 1 M standard-state correction. Carboxylic acids are kept neutral (COOH) throughout; at
food pH they would be carboxylates (similar shift for taurine and lysine, so comparisons hold).
Screening-level numbers: use for ranking and for spotting reversible vs downhill steps.
"""
import json
import time

import numpy as np
from ase import Atoms
from ase.optimize import BFGS
from ase.thermochemistry import IdealGasThermo
from ase.vibrations import Vibrations
from rdkit import Chem
from rdkit.Chem import AllChem
from tblite.ase import TBLite

EV_KCAL = 23.0605
T = 394.15
R_KCAL = 1.987204e-3
STD = R_KCAL * T * np.log(0.082057 * T)          # 1 atm -> 1 M, kcal/mol per species

AMINES = {"taurine": ("[O-]S(=O)(=O)CC", -1), "lysine": ("CCCC", 0)}   # R group, charge
FRAG = {
    "GO": dict(F="O=CC=O", carb="{R}NC(O)C=O", imine="{R}N=CC=O", perm="{R}NCC(=O)O"),
    "MGO": dict(F="O=CC(=O)C", carb="{R}NC(O)C(=O)C", imine="{R}N=CC(=O)C", perm="{R}NC(C)C(=O)O"),
    "MDA": dict(F="O=C/C=C\\O", carb="{R}NC(O)/C=C\\O", imine="{R}N/C=C/C=O", perm=None),
}


def xtb(charge):
    return TBLite(method="GFN2-xTB", solvation=("alpb", "water"), charge=charge,
                  verbosity=0, max_iterations=500)


def best_conformer(smiles, charge, nconf=12, ntry=4):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=nconf, randomSeed=7))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    order = sorted(range(len(cids)), key=lambda i: res[i][1])[:ntry]
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    best = None
    for i in order:
        at = Atoms(sym, positions=m.GetConformer(cids[i]).GetPositions())
        at.calc = xtb(charge)
        BFGS(at, logfile=None).run(fmax=0.01, steps=800)
        e = at.get_potential_energy()
        if best is None or e < best[0]:
            best = (e, at)
    return best[1]


def free_energy(smiles, charge, tag):
    at = best_conformer(smiles, charge)
    e = at.get_potential_energy()
    if len(at) == 1:
        return e * EV_KCAL
    vib = Vibrations(at, name=f"vib/{tag}", delta=0.005)
    vib.clean()
    vib.run()
    en = np.real(vib.get_energies())
    vib.clean()
    geom = "linear" if len(at) == 2 else "nonlinear"
    keep = en[6:] if geom == "nonlinear" else en[5:]
    keep = np.maximum(keep, 100 / 8065.54)        # floor soft modes at 100 cm-1 (quasi-RRHO-like)
    th = IdealGasThermo(vib_energies=keep, potentialenergy=e, atoms=at, geometry=geom,
                        symmetrynumber=1, spin=0)
    g = th.get_gibbs_energy(temperature=T, pressure=101325, verbose=False)
    return g * EV_KCAL + STD


def main():
    t0 = time.time()
    cache = {}

    def G(smi, ch, tag):
        if smi not in cache:
            cache[smi] = free_energy(smi, ch, tag)
            print(f"   [{time.time()-t0:5.0f}s] {tag:28s} G = {cache[smi]:.2f}", flush=True)
        return cache[smi]

    g_w = G("O", 0, "water")
    out = {}
    for a, (rg, ch) in AMINES.items():
        g_am = G(rg + "N", ch, f"{a} amine")
        for f, d in FRAG.items():
            g_f = G(d["F"], 0, f)
            base = g_am + g_f
            row = dict(carbinolamine=G(d["carb"].format(R=rg), ch, f"{a}+{f} carbinolamine") - base,
                       imine=G(d["imine"].format(R=rg), ch, f"{a}+{f} imine/enaminal") + g_w - base)
            if d["perm"]:
                row["permanent"] = G(d["perm"].format(R=rg), ch, f"{a}+{f} permanent") - base
            out[f"{a}|{f}"] = row
    json.dump(out, open("thermo_paths.json", "w"), indent=1)

    print("\nFree energies at 121 C relative to free amine + fragment (kcal/mol; xTB/ALPB screen)")
    print(f"{'':16s} {'carbinolamine':>14s} {'imine/enaminal+H2O':>19s} {'permanent':>10s}")
    for f in FRAG:
        for a in AMINES:
            r = out[f"{a}|{f}"]
            perm = f"{r['permanent']:10.1f}" if "permanent" in r else f"{'(= enaminal)':>10s}"
            print(f"{f:4s} {a:11s} {r['carbinolamine']:14.1f} {r['imine']:19.1f} {perm}")


if __name__ == "__main__":
    main()
