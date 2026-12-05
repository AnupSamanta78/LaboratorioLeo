"""
LaboratorioLeo Step 2.1 - build starting structures for the 9 reactions.

Routes (model sugar: glyceraldehyde, as in Step 1). Version 2: phosphate catalyst.
  A2 enolisation      HPO4(2-) removes the C2-H proton -> enediolate + H2PO4-
                      (the rate-limiting step of enolisation)
  B2 MGO route        enediolate -> 2-hydroxyacrolein (enol of methylglyoxal);
                      C3-O3 breaks while H2PO4- protonates the leaving OH
  C  glyoxal route    O3-alkoxide (the Step 1 deprotonated sugar) -> formaldehyde
                      + glycolaldehyde enolate (retro-aldol C2-C3 cleavage).
                      Glycolaldehyde is the direct precursor of glyoxal.

Each route is built three ways: no metal, Cu(II)(H2O)2, Fe(III)(H2O)4 (high spin).
Metal chelates the sugar: A and B through O1 and O2 (5-ring); C through O1 and O3
(6-ring, the arrangement used by metal-dependent aldolases).

Writes reactions.json:
  name -> {atoms, charge, spin, drive: [[i, j, target_A], ...], notes}
  drive indices are 0-based; the scan moves every listed distance together
  from its starting value to target_A.
"""
import json

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

M_O = 2.00      # metal-oxygen distance used to place the metal (Angstrom)
OH = 0.97


def unit(v):
    return v / np.linalg.norm(v)


def embed(smiles, pick, restrain=None, n=120, seed=7):
    """Embed many conformers; return (symbols, [coords sorted by pick()], mol).
    restrain=(i, j, d): MMFF-optimise with the i-j distance held near d (chelate bite)."""
    from rdkit.Chem import rdForceFieldHelpers as FFH
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cids = AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed)
    props = FFH.MMFFGetMoleculeProperties(m)
    for c in cids:
        ff = FFH.MMFFGetMoleculeForceField(m, props, confId=c)
        if restrain:
            i, j, d = restrain
            ff.MMFFAddDistanceConstraint(i, j, False, d - 0.05, d + 0.05, 500.0)
        ff.Minimize(maxIts=4000)
    xs = [m.GetConformer(c).GetPositions() for c in cids]
    xs.sort(key=lambda x: pick(m, x))
    return [a.GetSymbol() for a in m.GetAtoms()], xs, m


RCOV = {"H": 0.31, "C": 0.76, "O": 0.66, "P": 1.07, "Cu": 1.32, "Fe": 1.32}


def clash(sym, x):
    """Worst overlap: max over pairs of (0.75*(ri+rj) - d), ignoring the metal's own ligands.
    <= 0 means no clash."""
    r = np.array([RCOV[s] for s in sym])
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    lim = 0.75 * (r[:, None] + r[None])
    np.fill_diagonal(d, 9)
    return float((lim - d).max())


def water_h(po, axis, avoid):
    """Two H on oxygen po, H-O-H 104.5 deg, bisector along `axis` (pointing away from
    what the O is bound to); rotate about the axis to stay furthest from `avoid`."""
    axis = unit(axis)
    ref = unit(np.cross(axis, [0.3, 0.5, 0.8]))
    best = None
    for ang in np.linspace(0, np.pi, 24, endpoint=False):
        p = ref * np.cos(ang) + unit(np.cross(axis, ref)) * np.sin(ang)
        hs = [po + OH * unit(axis * np.cos(np.radians(52.25)) + s * p * np.sin(np.radians(52.25)))
              for s in (1, -1)]
        sc = min_dist(np.array(hs), avoid) if len(avoid) else 9
        if best is None or sc > best[0]:
            best = (sc, hs)
    return best[1]


def h_on(m, idx):
    return [n.GetIdx() for n in m.GetAtomWithIdx(idx).GetNeighbors() if n.GetSymbol() == "H"]


def min_dist(x, y):
    d = np.linalg.norm(x[:, None, :] - y[None, :, :], axis=2)
    return d.min()


def add_metal(sym, x, oa, ob, metal):
    """Place metal bound to oxygens oa, ob plus waters (Cu: 2 trans; Fe: 2 trans + 2 axial)."""
    pa, pb = x[oa], x[ob]
    mid = (pa + pb) / 2
    heavy = [i for i, s in enumerate(sym) if s != "H" and i not in (oa, ob)]
    away = mid - x[heavy].mean(axis=0)
    u = unit(pb - pa)
    away = unit(away - np.dot(away, u) * u)
    half = np.linalg.norm(pb - pa) / 2
    h = np.sqrt(max(M_O**2 - half**2, 0.3))
    pm = mid + h * away
    normal = unit(np.cross(pa - pm, pb - pm))
    dirs = [unit(pm - pa), unit(pm - pb)]                 # trans to each sugar O
    if metal == "Fe":
        dirs += [normal, -normal]
    # turn OH hydrogens on the chelating oxygens away from the metal
    x = x.copy()
    for o in (oa, ob):
        nb = [i for i in range(len(sym)) if i != o and np.linalg.norm(x[i] - x[o]) < 1.6]
        hs = [i for i in nb if sym[i] == "H"]
        cs = [i for i in nb if sym[i] == "C"]
        for hh in hs:
            x[hh] = x[o] + OH * unit(unit(x[o] - pm) + unit(x[o] - x[cs[0]]))
    new_sym, new_x = [metal], [pm]
    for d in dirs:
        po = pm + M_O * d
        hs = water_h(po, d, np.vstack([x] + [np.array(new_x)]))
        new_x += [po] + hs
        new_sym += ["O", "H", "H"]
    return sym + new_sym, np.vstack([x, np.array(new_x)])


def add_shuttle_water(sym, x, near, toward):
    """Water oxygen ~2.7 A from atom `near`; one H points at atom `toward`.
    Tries many directions and keeps the one furthest from other atoms."""
    best = None
    rng = np.random.default_rng(3)
    for _ in range(400):
        d = unit(rng.normal(size=3))
        po = x[near] + 2.7 * d
        if np.linalg.norm(po - x[toward]) > 3.2:
            continue
        others = np.delete(x, [near, toward], axis=0)
        score = min_dist(po[None], others)
        if best is None or score > best[0]:
            best = (score, po)
    po = best[1]
    e1 = unit(x[toward] - po)
    h1 = po + OH * e1
    # second H at 104.5 deg from the first, rotated to stay clear of other atoms
    ref = unit(np.cross(e1, [0.3, 0.5, 0.8]))
    cands = []
    for ang in np.linspace(0, 2 * np.pi, 36, endpoint=False):
        p = ref * np.cos(ang) + unit(np.cross(e1, ref)) * np.sin(ang)
        h2 = po + OH * unit(e1 * np.cos(np.radians(104.5)) + p * np.sin(np.radians(104.5)))
        cands.append((min_dist(h2[None], np.vstack([x, h1[None]])), h2))
    h2 = max(cands, key=lambda c: c[0])[1]
    return sym + ["O", "H", "H"], np.vstack([x, po, h1, h2]), len(sym), len(sym) + 1


def dist(x, i, j):
    return float(np.linalg.norm(x[i] - x[j]))


def rot(axis, ang):
    a = unit(axis)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(ang) * k + (1 - np.cos(ang)) * k @ k


def add_fragment(sym, x, fsym, fx, anchor, toward, pos, direction):
    """Add a rigid fragment: its atom `anchor` at `pos`, the anchor->`toward` vector
    along `direction`; spun about that axis to stay furthest from existing atoms."""
    f = fx - fx[anchor]
    v = unit(f[toward])
    d = unit(direction)
    ax = np.cross(v, d)
    if np.linalg.norm(ax) < 1e-6:
        r0 = np.eye(3) if np.dot(v, d) > 0 else rot(np.cross(v, [1, 0, 0]) + 1e-3, np.pi)
    else:
        r0 = rot(ax, np.arccos(np.clip(np.dot(v, d), -1, 1)))
    f = f @ r0.T
    best = None
    for ang in np.linspace(0, 2 * np.pi, 36, endpoint=False):
        g = f @ rot(d, ang).T + pos
        sc = min_dist(np.delete(g, anchor, axis=0), x)
        if best is None or sc > best[0]:
            best = (sc, g)
    return sym + list(fsym), np.vstack([x, best[1]])


def first_clean(sym0, xs, chelate, shuttle, max_tries=120, extra=None):
    """First conformer (in pick order) for which every variant is clash-free."""
    for x0 in xs[:max_tries]:
        worst = -9
        for metal in (None, "Cu", "Fe"):
            sym, x = list(sym0), x0.copy()
            if metal:
                sym, x = add_metal(sym, x, *chelate, metal)
            if shuttle:
                sym, x, _, _ = add_shuttle_water(sym, x, *shuttle)
            if extra:
                sym, x = extra(sym, x)
            worst = max(worst, clash(sym, x))
        if worst <= 0:
            return x0
    raise RuntimeError("no clash-free conformer found")


def build():
    out = {}
    metals = [("none", None, 0, 0), ("Cu", "Cu", 2, 1), ("Fe3", "Fe", 3, 5)]

    # Phosphate at food pH 6-7 is a mix of H2PO4- and HPO4(2-) (pKa 7.2): it can
    # take a proton (HPO4 2-) or give one (H2PO4-), and fragment formation is known
    # to depend on phosphate (benchmarks A2, A5). One phosphate is the catalyst here.
    hpo4 = embed("OP(=O)([O-])[O-]", lambda m, x: 0, n=4)      # O(H)0 P1 O2 O-3 O-4
    h2po4 = embed("OP(=O)(O)[O-]", lambda m, x: 0, n=4)        # O(H)0 P1 O2 O(H)3 O-4

    # ---------- Route A2: phosphate removes the C2-H proton (enolisation) ----------
    # Rate-limiting step of enolisation is this C-H deprotonation. Product: enediolate
    # (bound to the metal through O1/O2 when a metal is present) + H2PO4-.
    # SMILES atom order: O1(0) C1(1) C2(2) O2(3) C3(4) O3(5)
    def pick_A(m, x):  # O1 and O2 syn, ready to chelate
        return abs(dist(x, 0, 3) - 2.7)
    sym0, xs, m = embed("O=CC(O)CO", pick_A, (0, 3, 2.7))
    hc2 = h_on(m, 2)[0]
    psym, pxs, _ = hpo4

    def place_A(sym, x):
        d = unit(x[hc2] - x[2])                      # along the C2-H bond
        return add_fragment(sym, x, psym, pxs[0], anchor=3, toward=1,
                            pos=x[hc2] + 1.9 * d, direction=d)
    x0 = first_clean(sym0, xs, (0, 3), None, extra=place_A)
    for tag, metal, q, spin in metals:
        sym, x = list(sym0), x0.copy()
        if metal:
            sym, x = add_metal(sym, x, 0, 3, metal)
        n0 = len(sym)
        sym, x = place_A(sym, x)
        out[f"A2_{tag}"] = dict(
            atoms=[[s, list(map(float, p))] for s, p in zip(sym, x)],
            charge=q - 2, spin=spin,
            drive=[[hc2, n0 + 3, 1.00]],
            notes="Enolisation: HPO4(2-) removes the C2-H proton -> enediolate + H2PO4-")

    # ---------- Route B2: H2PO4- helps OH leave the enediolate (MGO route) ----------
    # [O-]C=C(O)CO : O1(0) C1(1) C2(2) O2(3) C3(4) O3(5); Z isomer (O1, O2 cis)
    def pick_B(m, x):
        return abs(dist(x, 0, 3) - 2.7)
    sym0, xs, m = embed("[O-]/C=C(/O)CO", pick_B, (0, 3, 2.7))
    if dist(xs[0], 0, 3) > 3.2:   # wrong isomer from the stereo string: try the other one
        sym0, xs, m = embed("[O-]/C=C(\\O)CO", pick_B, (0, 3, 2.7))
    psym, pxs, pm = h2po4
    hp = h_on(pm, 3)[0]           # acidic H on phosphate O3

    def place_B(sym, x):
        d = unit(x[5] - x[4])                        # beyond O3, along C3-O3
        return add_fragment(sym, x, psym, pxs[0], anchor=hp, toward=3,
                            pos=x[5] + 1.75 * d, direction=d)
    x0 = first_clean(sym0, xs, (0, 3), None, extra=place_B)
    for tag, metal, q, spin in metals:
        sym, x = list(sym0), x0.copy()
        if metal:
            sym, x = add_metal(sym, x, 0, 3, metal)
        n0 = len(sym)
        sym, x = place_B(sym, x)
        out[f"B2_{tag}"] = dict(
            atoms=[[s, list(map(float, p))] for s, p in zip(sym, x)],
            charge=q - 2, spin=spin,
            drive=[[4, 5, 2.60], [n0 + hp, 5, 1.00]],
            notes="MGO route: C3-O3 breaks while H2PO4- protonates the leaving OH "
                  "-> enol of MGO + H2O + HPO4(2-)")

    # ---------- Route C: retro-aldol of the O3-alkoxide ----------
    # O=CC(O)C[O-] : O1(0) C1(1) C2(2) O2(3) C3(4) O3(5); O1...O3 close for 6-ring chelate
    def pick_C(m, x):
        return abs(dist(x, 0, 5) - 2.8)
    sym0, xs, m = embed("O=CC(O)C[O-]", pick_C, (0, 5, 2.8))
    x0 = first_clean(sym0, xs, (0, 5), None)
    for tag, metal, q, spin in metals:
        sym, x = list(sym0), x0.copy()
        if metal:
            sym, x = add_metal(sym, x, 0, 5, metal)
        out[f"C_{tag}"] = dict(
            atoms=[[s, list(map(float, p))] for s, p in zip(sym, x)],
            charge=q - 1, spin=spin,
            drive=[[2, 4, 2.70 if tag == "Fe3" else 3.30]],
            notes="Glyoxal route: retro-aldol C2-C3 cleavage -> formaldehyde + glycolaldehyde enolate")
    return out


if __name__ == "__main__":
    r = build()
    json.dump(r, open("reactions.json", "w"), indent=1)
    for k, v in r.items():
        x = np.array([p for _, p in v["atoms"]])
        sym = [s for s, _ in v["atoms"]]
        dd = [f"{sym[i]}{i}-{sym[j]}{j} {dist(x, i, j):.2f}->{t:.2f}" for i, j, t in v["drive"]]
        print(f"{k:7s} atoms={len(x):2d} q={v['charge']:+d} 2S={v['spin']} clash={clash(sym, x):+.2f}  " + "; ".join(dd))
