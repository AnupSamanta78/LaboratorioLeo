#!/usr/bin/env python3
"""
step3c_survey.py: LaboratorioLeo Step 3c, stage 1 DFT survey (classical, no QPU).

Plan: claude/step3c-oxygen-activation-to-taurine-plan.md
  Part A  sugar-triggered O2 activation: [Fe(H2O)3(enediolate)(O2)]+ vs the water-only
          control [Fe(H2O)5(O2)]2+ (Step 3b), plus O2 binding to [Fe(H2O)4(enediolate)]+.
  Part B  Fenton: [Fe(II)(H2O)5(H2O2)]2+ -> Fe(III)-OH + .OH (O-O scan), then
          .OH + Fe(III)-OH -> Fe(IV)=O + H2O (H-transfer scan), plus all endpoints.
  Part C  H-atom abstraction from taurine (C next to N, C next to S; amine and
          zwitterion forms) vs lysine model (n-butylamine / n-butylammonium) by .OH,
          HO2., O2.- and ferryl [Fe(IV)O(H2O)5]2+. Reaction energies, relaxed scans,
          and (small radicals) TS search with frequency verification.

Method discipline (as Steps 2-3b): B3LYP/def2-SVP (density fitting) optimisation of every
spin state; single points with B3LYP, B3LYP*, TPSSh, PBE0, PBE; <S^2> and fragment
Mulliken spin populations for every state; broken-symmetry guesses where needed;
quasi-RRHO free energies at 25 and 121 C (1 M standard state; water at 55.3 M).
Iron clusters are optimised in the gas phase (as Step 3b, so the CASCI/SQD follow-up uses
comparable geometries) and get IEF-PCM single points; small organics are optimised in
IEF-PCM water (needed for the zwitterion, as Step 2.2).

Usage (on pka-study):
  python3 step3c_survey.py --dry-run                 # list jobs + cost estimate, no compute
  python3 step3c_survey.py --benchmark               # ~5-10 min timing run to calibrate the estimate
  nohup python3 step3c_survey.py --out step3c > step3c.log 2>&1 &     # full run, shuts VM down at the end
  python3 step3c_survey.py --out step3c --summarize  # rebuild summary.md / results.csv any time
  touch step3c/STOP                                  # graceful stop: finish running jobs, summarise, shut down
  python3 step3c_survey.py --self-test               # unit tests (no DFT, seconds)
  python3 step3c_survey.py --smoke --out smoke --no-shutdown   # tiny real run (STO-3G) of every code path

Resuming: re-run the same command. Finished jobs are skipped; optimisations and scans restart
from their last saved geometry and wavefunction (keeps broken-symmetry states).

Requirements: pyscf >= 2.6, geometric >= 1.0, numpy. (Dry run and self-test need numpy only.)
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np

VERSION = "1.0 (2026-12-12)"
HARTREE2KCAL = 627.509474
R_KCAL = 1.98720425864083e-3       # kcal/mol/K
KB = 1.380649e-23
H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e10            # cm/s
AMU = 1.66053906660e-27
NA = 6.02214076e23
T_ROOM, T_RETORT = 298.15, 394.15

FUNCTIONALS = {
    "B3LYP": "b3lyp",
    # Reiher's B3LYP*: 15% HF exchange; VWN_RPA to match libxc's B3LYP definition
    "B3LYP*": "0.15*HF + 0.13*SLATER + 0.72*B88, 0.19*VWN_RPA + 0.81*LYP",
    "TPSSh": "tpssh",
    "PBE0": "pbe0",
    "PBE": "pbe",
}
ALL_FUNC = list(FUNCTIONALS)
COV_RAD = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "Fe": 1.32}
MASS = {"H": 1.00782503, "C": 12.0, "N": 14.0030740, "O": 15.9949146, "S": 31.9720707, "Fe": 55.9349375}
NBF_SVP = {"H": 5, "C": 14, "N": 14, "O": 14, "S": 18, "Fe": 31}   # def2-SVP, spherical
ZNUC = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "Fe": 26}

# ============================================================================================
# Geometry: starting fragments (RDKit ETKDG + MMFF, generated 12 Dec 2026) and builders
# ============================================================================================
RAW = {
    "taurine_anion": [  # H2N-CH2-CH2-SO3-  (charge -1), as Step 2.2
        ("N", 2.1531, 0.1667, 0.4527), ("C", 0.7056, 0.3207, 0.7216), ("C", -0.1424, -0.2517, -0.4039),
        ("S", -1.8808, -0.0680, -0.0836), ("O", -2.4907, -0.6726, -1.2668), ("O", -2.0820, -0.8145, 1.1558),
        ("O", -2.0590, 1.3779, 0.0236), ("H", 2.3585, 0.6225, -0.4355), ("H", 2.3433, -0.8247, 0.3118),
        ("H", 0.4793, -0.1775, 1.6702), ("H", 0.4957, 1.3862, 0.8627), ("H", 0.0680, 0.2569, -1.3513),
        ("H", 0.0514, -1.3219, -0.5360)],
    "taurine_zw": [  # H3N+-CH2-CH2-SO3-  (charge 0), dominant form at food pH
        ("N", 1.9119, -0.1681, 0.0535), ("C", 0.4707, -0.5670, -0.0121), ("C", -0.3777, 0.6479, -0.2788),
        ("S", -2.0499, 0.1159, -0.3440), ("O", -2.7589, 1.3593, -0.6028), ("O", -1.9993, -0.8424, -1.4421),
        ("O", -2.2155, -0.4602, 0.9855), ("H", 2.4927, -0.9941, 0.2352), ("H", 2.0648, 0.5090, 0.8102),
        ("H", 2.2113, 0.2501, -0.8354), ("H", 0.2514, -1.0430, 0.9482), ("H", 0.4075, -1.3188, -0.8043),
        ("H", -0.2825, 1.3935, 0.5170), ("H", -0.1265, 1.1177, -1.2352)],
    "butylamine": [  # lysine epsilon-amine model, as Step 2.2
        ("C", -1.9918, 0.2756, -0.2842), ("C", -1.0483, -0.1170, 0.8422), ("C", 0.4117, 0.2574, 0.5751),
        ("C", 1.0256, -0.5105, -0.5960), ("N", 2.4386, -0.1794, -0.7536), ("H", -3.0275, 0.0708, 0.0054),
        ("H", -1.7857, -0.2914, -1.1967), ("H", -1.9089, 1.3428, -0.5126), ("H", -1.3734, 0.3876, 1.7599),
        ("H", -1.1295, -1.1944, 1.0276), ("H", 0.4848, 1.3373, 0.3947), ("H", 0.9877, 0.0503, 1.4862),
        ("H", 0.5093, -0.2712, -1.5307), ("H", 0.9300, -1.5896, -0.4345), ("H", 2.5397, 0.8257, -0.8915),
        ("H", 2.9377, -0.3940, 0.1090)],
    "butylammonium": [
        ("C", 2.3122, 0.5323, 0.4838), ("C", 0.9445, -0.1065, 0.6715), ("C", 0.0697, 0.0739, -0.5710),
        ("C", -1.2741, -0.6378, -0.4747), ("N", -2.1091, -0.0379, 0.5923), ("H", 2.8445, 0.0803, -0.3593),
        ("H", 2.9213, 0.3946, 1.3827), ("H", 2.2206, 1.6070, 0.2966), ("H", 1.0732, -1.1740, 0.8843),
        ("H", 0.4642, 0.3451, 1.5462), ("H", -0.0886, 1.1434, -0.7580), ("H", 0.6035, -0.3225, -1.4437),
        ("H", -1.8375, -0.5324, -1.4066), ("H", -1.1628, -1.7000, -0.2375), ("H", -3.0462, -0.4619, 0.6073),
        ("H", -1.7011, -0.1773, 1.5258), ("H", -2.2345, 0.9736, 0.4535)],
    # glyceraldehyde-derived cis-enediolate, -O1-C1H=C2(O2H)-C3H2-O3H (charge -1).
    # Atom 7 (H on O2) is re-placed by build_enediolate() so both O1 and O2 can chelate Fe.
    "enediolate": [
        ("O", 2.5262, -0.3874, -0.4858), ("C", 1.2844, -0.5534, -0.6254), ("C", 0.2764, 0.1183, -0.0424),
        ("O", 0.6204, 1.1193, 0.8626), ("C", -1.1896, -0.1302, -0.2250), ("O", -1.8754, 0.1103, 1.0077),
        ("H", 0.9617, -1.3417, -1.3078), ("H", 1.6068, 1.0525, 0.7940), ("H", -1.5960, 0.5590, -0.9712),
        ("H", -1.3985, -1.1571, -0.5383), ("H", -1.2163, 0.6105, 1.5316)],
    "H2O2": [("O", -0.6516, 0.2035, 0.3248), ("O", 0.6473, 0.2109, -0.3287),
             ("H", -1.1438, -0.2229, -0.4022), ("H", 1.1481, -0.1916, 0.4061)],
    "H2O": [("O", 0.0, 0.0, 0.0), ("H", 0.757, 0.0, 0.586), ("H", -0.757, 0.0, 0.586)],
    "OH": [("O", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 0.975)],
    "O2": [("O", 0.0, 0.0, 0.0), ("O", 0.0, 0.0, 1.21)],
    "O": [("O", 0.0, 0.0, 0.0)],
    "O2m": [("O", 0.0, 0.0, 0.0), ("O", 0.0, 0.0, 1.34)],
    "HO2": [("O", 0.0, 0.0, 0.0), ("O", 1.33, 0.0, 0.0), ("H", 1.62, 0.93, 0.0)],
    "HO2m": [("O", 0.0, 0.0, 0.0), ("O", 1.50, 0.0, 0.0), ("H", 1.79, 0.93, 0.0)],
}


def geom(name):
    syms = [a[0] for a in RAW[name]]
    xyz = np.array([a[1:] for a in RAW[name]], float)
    return syms, xyz


def unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else v


def rot_axis(axis, theta):
    a = unit(np.asarray(axis, float))
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(theta) * K + (1 - math.cos(theta)) * K @ K


def fixed_rotations(n=600, seed=1234):
    """Deterministic, roughly uniform rotation matrices (quaternions from a seeded RNG)."""
    rng = np.random.default_rng(seed)
    out = [np.eye(3)]
    for q in rng.normal(size=(n, 4)):
        w, x, y, z = q / np.linalg.norm(q)
        out.append(np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                             [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                             [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]))
    return out


ROTS = fixed_rotations()


def bonded(syms, xyz, i, j, scale=1.2):
    if "Fe" in (syms[i], syms[j]):
        return False   # metal-ligand contacts are not covalent bonds for fragment detection
    return np.linalg.norm(xyz[i] - xyz[j]) < scale * (COV_RAD[syms[i]] + COV_RAD[syms[j]])


def neighbours(syms, xyz, i):
    return [j for j in range(len(syms)) if j != i and bonded(syms, xyz, i, j)]


def components(syms, xyz):
    """Connected components ignoring Fe contacts. Fe is its own component."""
    n = len(syms)
    seen, comps = set(), []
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
        comps.append(sorted(comp))
    return comps


def formula(syms, idx):
    c = {}
    for i in idx:
        c[syms[i]] = c.get(syms[i], 0) + 1
    order = ["C", "H"] if "C" in c else []
    order += sorted(k for k in c if k not in order)
    return "".join(k + (str(c[k]) if c[k] > 1 else "") for k in order)


def auto_groups(syms, xyz):
    """Fragment groups for spin/charge populations, from connectivity (works for seeded xyz too)."""
    names = {"H2O": "waters", "O2": "O2", "HO": "OH", "H2O2": "H2O2", "O": "oxo", "HO2": "HO2", "Fe": "Fe"}
    groups = {}
    for comp in components(syms, xyz):
        f = formula(syms, comp)
        g = "organic" if "C" in f else names.get(f, f)
        groups.setdefault(g, []).extend(comp)
    return {k: sorted(v) for k, v in groups.items()}


def min_interfragment_distance(syms, xyz):
    comps = components(syms, xyz)
    lab = np.zeros(len(syms), int)
    for k, c in enumerate(comps):
        lab[c] = k
    best = 99.0
    for i in range(len(syms)):
        for j in range(i + 1, len(syms)):
            if lab[i] != lab[j] and "Fe" not in (syms[i], syms[j]):
                best = min(best, float(np.linalg.norm(xyz[i] - xyz[j])))
    return best


def place_fragment(fsyms, fxyz, anchor, anchor_pos, partner_pos, target_angle, env_xyz, env_skip=()):
    """Rigidly place fragment so atom `anchor` sits at anchor_pos. Orientation chosen from a fixed
    rotation set to maximise clearance from env atoms, softly preferring partner-anchor-neighbour
    angle = target_angle (deg). Deterministic."""
    local = fxyz - fxyz[anchor]
    nb = neighbours(fsyms, fxyz, anchor)
    env = np.array([p for k, p in enumerate(env_xyz) if k not in env_skip]) if len(env_xyz) else np.zeros((0, 3))
    best, best_score = None, -1e9
    for R in ROTS:
        cand = local @ R.T + anchor_pos
        others = [k for k in range(len(fsyms)) if k != anchor]
        if len(env) and others:
            d = np.linalg.norm(cand[others][:, None, :] - env[None, :, :], axis=2).min()
        else:
            d = 3.0
        pen = 0.0
        if nb and target_angle is not None:
            for k in nb:
                v1, v2 = partner_pos - anchor_pos, cand[k] - anchor_pos
                ang = math.degrees(math.acos(np.clip(np.dot(unit(v1), unit(v2)), -1, 1)))
                pen += abs(ang - target_angle) / 30.0
        score = min(d, 2.6) - 0.3 * pen
        if score > best_score:
            best, best_score = cand, score
    return best


LIG_TARGET_ANGLE = {"H2O": 125.0, "O2": 120.0, "H2O2": 115.0, "OH": 125.0, "O": None}
LIG_BOND = {"H2O": 2.12, "O2": 2.00, "H2O2": 2.15, "OH": 1.85, "O": 1.63}
OCTA = [np.array(v, float) for v in ([1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1])]


def build_fe_complex(ligands, directions=None, start=None):
    """ligands: list of fragment names in RAW (monodentate, donor = atom 0). Returns syms, xyz."""
    syms, xyz = (["Fe"], [np.zeros(3)]) if start is None else (list(start[0]), list(start[1]))
    fe = np.array(xyz[0]) if start is None else np.array(start[1][start[0].index("Fe")])
    directions = directions or OCTA
    for lig, d in zip(ligands, directions):
        fs, fx = geom(lig)
        pos = fe + LIG_BOND[lig if lig in LIG_BOND else "H2O"] * unit(d)
        placed = place_fragment(fs, fx, 0, pos, fe, LIG_TARGET_ANGLE.get(lig), np.array(xyz),
                                env_skip=(syms.index("Fe"),))
        syms += fs
        xyz += list(placed)
    return syms, np.array(xyz)


def build_enediolate():
    """Enediolate with the O2-H turned exo (dihedral C1-C2-O2-H = 180) so O1/O2 can chelate."""
    s, x = geom("enediolate")
    c1, c2, o2 = x[1], x[2], x[3]
    b = unit(o2 - c2)
    perp = unit((c1 - c2) - np.dot(c1 - c2, b) * b)      # in-plane, toward C1 side
    ang = math.radians(180 - 109.0)
    x[7] = o2 + 0.97 * (math.cos(ang) * b - math.sin(ang) * perp)
    return s, x


def build_fe_enediolate(extra_ligands):
    """[Fe(enediolate)(L)n]: Fe chelated by O1 (atom 0) and O2 (atom 3); remaining octahedral
    sites in order: trans-O1, trans-O2, +z, -z."""
    es, ex = build_enediolate()
    o1, o2 = ex[0], ex[3]
    m, cm = 0.5 * (o1 + o2), 0.5 * (ex[1] + ex[2])
    r, half = 2.00, 0.5 * np.linalg.norm(o1 - o2)
    oo = unit(o1 - o2)
    w = unit((m - cm) - np.dot(m - cm, oo) * oo)
    fe = m + w * math.sqrt(max(r * r - half * half, 0.25))
    ex_ = unit(o1 - fe)
    ey_ = unit((o2 - fe) - np.dot(o2 - fe, ex_) * ex_)
    ez_ = np.cross(ex_, ey_)
    dirs = [-ex_, -ey_, ez_, -ez_][: len(extra_ligands)]
    syms = ["Fe"] + es
    xyz = np.vstack([fe, ex])
    return build_fe_complex(extra_ligands, dirs, start=(syms, xyz))


def remove_atom(syms, xyz, k):
    return [s for i, s in enumerate(syms) if i != k], np.delete(xyz, k, axis=0)


def site_atoms(syms, xyz, site):
    """Return (C index, H index) for the abstraction site.
    site 'CN': carbon bonded to N;  'CS': carbon bonded to S. H = the most exposed H on that C."""
    het = "N" if site == "CN" else "S"
    c = None
    for i, s in enumerate(syms):
        if s == "C" and any(syms[j] == het for j in neighbours(syms, xyz, i)):
            c = i
            break
    if c is None:
        raise ValueError(f"no C bonded to {het}")
    hs = [j for j in neighbours(syms, xyz, c) if syms[j] == "H"]
    heavy = [k for k, s in enumerate(syms) if s != "H"]

    def exposure(h):
        return min(np.linalg.norm(xyz[h] - xyz[k]) for k in heavy if k != c)
    return c, max(hs, key=exposure)


RAD_TARGET_ANGLE = {"OH": 104.0, "HO2": 108.0, "O2m": 115.0, "ferryl": 160.0}


def build_abstraction_complex(sub, rad, site, d_xh=2.0, sub_geom=None, rad_geom=None):
    """Pre-reactive arrangement: X (abstracting O) on the C-H axis at d(X...H) = d_xh.
    Returns syms, xyz, meta with indices (0-based) of C, H, X."""
    ss, sx = sub_geom if sub_geom else geom(sub)
    rs, rx = rad_geom if rad_geom else geom(rad)
    c, h = site_atoms(ss, sx, site)
    u = unit(sx[h] - sx[c])
    if rad == "ferryl":
        x_idx = next(i for i, s in enumerate(rs) if s == "O" and not neighbours(rs, rx, i))   # the oxo
    elif rad == "HO2":
        x_idx = next(i for i, s in enumerate(rs) if s == "O" and all(rs[j] != "H" for j in neighbours(rs, rx, i)))
    else:
        x_idx = 0
    pos = sx[h] + d_xh * u
    placed = place_fragment(rs, rx, x_idx, pos, sx[h], RAD_TARGET_ANGLE[rad], sx, env_skip=(h,))
    syms, xyz = ss + rs, np.vstack([sx, placed])
    return syms, xyz, {"C": c, "H": h, "X": len(ss) + x_idx}


def write_xyz(path, syms, xyz, comment=""):
    with open(path + ".tmp", "w") as f:
        f.write(f"{len(syms)}\n{comment}\n")
        for s, p in zip(syms, xyz):
            f.write(f"{s:2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}\n")
    os.replace(path + ".tmp", path)


def read_xyz(path):
    with open(path) as f:
        lines = f.read().strip().splitlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        syms.append(p[0].capitalize() if p[0].lower() != "fe" else "Fe")
        xyz.append([float(v) for v in p[1:4]])
    return syms, np.array(xyz)


# ============================================================================================
# Species and job definitions
# ============================================================================================
class Species:
    def __init__(self, name, part, charge, spins, builder, opt_solvent="gas", sp_gas=(), sp_pcm=(),
                 freq=True, bs=None, sigma=1, label="", water_std=False):
        self.name, self.part, self.charge, self.spins = name, part, charge, list(spins)
        self.builder, self.opt_solvent = builder, opt_solvent
        self.sp_gas, self.sp_pcm, self.freq = list(sp_gas), list(sp_pcm), freq
        self.bs = bs or {}          # {2S: (group_to_flip, from_2S)}
        self.sigma, self.label, self.water_std = sigma, label or name, water_std


def substrate_builder(name):
    return lambda: geom(name)


def radical_product_builder(sub, site):
    def b():
        s, x = geom(sub)
        c, h = site_atoms(s, x, site)
        return remove_atom(s, x, h)
    return b


SUBSTRATES = {  # name: (charge, sites, label)
    "taurine_anion": (-1, ["CN", "CS"], "taurine (amine form)"),
    "taurine_zw": (0, ["CN", "CS"], "taurine (zwitterion)"),
    "butylamine": (0, ["CN"], "lysine model (amine)"),
    "butylammonium": (1, ["CN"], "lysine model (ammonium)"),
}
RADICALS = {  # name: (charge, 2S, product species, label)
    "OH": (0, 1, "H2O", ".OH"),
    "HO2": (0, 1, "H2O2", "HO2."),
    "O2m": (-1, 1, "HO2m", "O2.-"),
    "ferryl": (2, 4, "B_FeOH", "Fe(IV)=O"),
}


def species_table(cfg):
    F = cfg["functionals"]
    B3 = ["B3LYP"] if "B3LYP" in F else F[:1]
    sp = {}

    def add(s):
        sp[s.name] = s
    # ---- Part A
    add(Species("A_FeO2", "A", 2, [2, 4, 6], lambda: build_fe_complex(["O2", "H2O", "H2O", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=B3, freq=False, bs={2: ("O2", 6)},
                label="[Fe(H2O)5(O2)]2+ (control, Step 3b)"))
    add(Species("A_FeEnd", "A", 1, [0, 2, 4], lambda: build_fe_enediolate(["H2O", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=B3, label="[Fe(II)(H2O)4(enediolate)]+"))
    add(Species("A_FeEndO2", "A", 1, [0, 2, 4, 6], lambda: build_fe_enediolate(["O2", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=B3, bs={2: ("O2", 6), 0: ("O2", 4)},
                label="[Fe(H2O)3(enediolate)(O2)]+"))
    add(Species("O2", "A", 0, [2], lambda: geom("O2"), sp_gas=F, sp_pcm=F, sigma=2, label="O2 (triplet)"))
    # ---- Part B
    add(Species("B_FeH2O2", "B", 2, [0, 2, 4], lambda: build_fe_complex(["H2O2", "H2O", "H2O", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=B3, label="[Fe(II)(H2O)5(H2O2)]2+"))
    add(Species("B_FeOH", "B", 2, [1, 3, 5], lambda: build_fe_complex(["OH", "H2O", "H2O", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=F, label="[Fe(III)(OH)(H2O)5]2+"))
    add(Species("B_ferryl", "B", 2, [2, 4], lambda: build_fe_complex(["O", "H2O", "H2O", "H2O", "H2O", "H2O"]),
                sp_gas=F, sp_pcm=F, label="[Fe(IV)O(H2O)5]2+ (ferryl)"))
    add(Species("OH", "B", 0, [1], lambda: geom("OH"), opt_solvent="pcm", sp_gas=F, sp_pcm=F, label=".OH"))
    add(Species("H2O", "B", 0, [0], lambda: geom("H2O"), opt_solvent="pcm", sp_gas=F, sp_pcm=F, sigma=2,
                label="H2O", water_std=True))
    # ---- Part C
    for sub, (q, sites, lab) in SUBSTRATES.items():
        add(Species(sub, "C", q, [0], substrate_builder(sub), opt_solvent="pcm", sp_pcm=F, label=lab))
        for site in sites:
            add(Species(f"{sub}_{site}rad", "C", q, [1], radical_product_builder(sub, site), opt_solvent="pcm",
                        sp_pcm=F, label=f"{lab} radical at C-{site[1]}"))
    add(Species("HO2", "C", 0, [1], lambda: geom("HO2"), opt_solvent="pcm", sp_pcm=F, label="HO2."))
    add(Species("O2m", "C", -1, [1], lambda: geom("O2m"), opt_solvent="pcm", sp_pcm=F, sigma=2, label="O2.-"))
    add(Species("H2O2", "C", 0, [0], lambda: geom("H2O2"), opt_solvent="pcm", sp_pcm=F, sigma=2, label="H2O2"))
    add(Species("HO2m", "C", -1, [0], lambda: geom("HO2m"), opt_solvent="pcm", sp_pcm=F, label="HO2-"))
    if not cfg["fe_freq"]:
        for s in sp.values():
            if s.name.startswith(("A_", "B_")):
                s.freq = False
    return sp


def species_parts(cfg):
    """Species needed by the selected parts (C also needs OH/H2O and, for ferryl, the iron species of B)."""
    sp = species_table(cfg)
    need = {s.name for s in sp.values() if s.part in cfg["parts"]}
    if "C" in cfg["parts"]:
        need |= {"OH", "H2O"}
        if "ferryl" in cfg["radicals"]:
            need |= {"B_ferryl", "B_FeOH"}
        for r, (_, _, prod, _) in RADICALS.items():
            if r not in cfg["radicals"]:
                for n in (r, prod):
                    if n in sp and sp[n].part == "C":
                        need.discard(n)
        for sub, (_, sites, _) in SUBSTRATES.items():
            if sub not in cfg["substrates"]:
                need.discard(sub)
                for site in sites:
                    need.discard(f"{sub}_{site}rad")
    return {k: sp[k] for k in sp if k in need}


def build_jobs(cfg):
    """Static job DAG. Each job: id, kind, part, deps, priority, plus kind-specific fields."""
    sp = species_parts(cfg)
    jobs = []
    prio_part = {"A": 0, "B": 1, "C": 2}

    def J(**kw):
        kw.setdefault("deps", [])
        jobs.append(kw)
    for s in sp.values():
        for m in s.spins:
            J(id=f"opt:{s.name}:{m}", kind="opt", part=s.part, species=s.name, spin2=m, prio=prio_part[s.part])
            J(id=f"sp:{s.name}:{m}", kind="sp", part=s.part, species=s.name, spin2=m,
              deps=[f"opt:{s.name}:{m}"], prio=prio_part[s.part] + 0.3)
        if s.freq:
            J(id=f"freq:{s.name}", kind="freq", part=s.part, species=s.name,
              deps=[f"opt:{s.name}:{m}" for m in s.spins], prio=prio_part[s.part] + 0.5)
    if "B" in cfg["parts"]:
        for m in cfg["fenton_spins"]:
            J(id=f"scanB1:{m}", kind="scan", part="B", scan="B1", spin2=m, deps=[f"opt:B_FeH2O2:{m}"], prio=1.2)
            J(id=f"scanB2:{m}", kind="scan", part="B", scan="B2", spin2=m, deps=[f"scanB1:{m}"], prio=1.25)
    if "C" in cfg["parts"]:
        for sub, (q, sites, _) in SUBSTRATES.items():
            if sub not in cfg["substrates"]:
                continue
            for site in sites:
                for rad in cfg["radicals"]:
                    rq, rs2, _, _ = RADICALS[rad]
                    spins = [4] + ([2] if cfg["ferryl_triplet"] else []) if rad == "ferryl" else [rs2]
                    rad_dep = "opt:B_ferryl:4" if rad == "ferryl" else f"opt:{rad}:{rs2}"
                    for m in spins:
                        sid = f"scanC:{sub}:{site}:{rad}:{m}"
                        J(id=sid, kind="scan", part="C", scan="C", sub=sub, site=site, rad=rad, spin2=m,
                          charge=q + rq, deps=[f"opt:{sub}:0", rad_dep], prio=2.2 + (0.4 if rad == "ferryl" else 0))
                        if cfg["ts"] == "all" or (cfg["ts"] == "C" and rad != "ferryl"):
                            J(id=f"ts:{sid[6:]}", kind="ts", part="C", scan_id=sid, spin2=m, charge=q + rq,
                              deps=[sid], prio=2.5)
                            J(id=f"tssp:{sid[6:]}", kind="tssp", part="C", ts_id=f"ts:{sid[6:]}", spin2=m,
                              charge=q + rq, deps=[f"ts:{sid[6:]}"], prio=2.6)
    if cfg.get("only"):
        rx = re.compile(cfg["only"])
        keep = {j["id"] for j in jobs if rx.search(j["id"])}
        changed = True
        while changed:   # pull in dependencies
            changed = False
            for j in jobs:
                if j["id"] in keep:
                    for d in j["deps"]:
                        if d not in keep:
                            keep.add(d)
                            changed = True
        jobs = [j for j in jobs if j["id"] in keep]
    ids = {j["id"] for j in jobs}
    for j in jobs:
        missing = [d for d in j["deps"] if d not in ids]
        if missing:
            raise RuntimeError(f"job {j['id']} has missing deps {missing}")
    return jobs


def job_dir(out, jid):
    return os.path.join(out, "jobs", jid.replace(":", "__"))


def read_result(out, jid):
    p = os.path.join(job_dir(out, jid), "result.json")
    if os.path.exists(p):
        with open(p) as f:
            return json.load(f)
    return None


def write_json(path, obj):
    with open(path + ".tmp", "w") as f:
        json.dump(obj, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    os.replace(path + ".tmp", path)


# ============================================================================================
# Thermochemistry: quasi-RRHO (Grimme 2012 entropy interpolation, nu0 = 100 cm-1)
# ============================================================================================
def thermo_qrrho(syms, xyz, freqs_cm, T, mult, sigma=1, nu0=100.0, std_state="1M", water=False):
    """Returns dict of corrections in kcal/mol (G_corr to be added to the electronic energy).
    Imaginary/negative frequencies are ignored. Translational S at 1 atm, then converted to 1 M."""
    m = np.array([MASS[s] for s in syms]) * AMU
    M = m.sum()
    P = 101325.0
    kT = KB * T
    RT = R_KCAL * T
    S_t = R_KCAL * (math.log((2 * math.pi * M * kT / H_PLANCK ** 2) ** 1.5 * kT / P) + 2.5)
    H_t = 2.5 * RT
    r = xyz * 1e-10
    com = (m[:, None] * r).sum(0) / M
    rc = r - com
    I = np.zeros((3, 3))
    for mi, p in zip(m, rc):
        I += mi * (np.dot(p, p) * np.eye(3) - np.outer(p, p))
    Iv = np.sort(np.linalg.eigvalsh(I))
    if len(syms) == 1:
        S_r, H_r, nlin = 0.0, 0.0, 0
    elif Iv[0] < 1e-3 * Iv[2]:
        S_r = R_KCAL * (math.log(8 * math.pi ** 2 * Iv[2] * kT / (sigma * H_PLANCK ** 2)) + 1)
        H_r, nlin = RT, 1
    else:
        q = math.sqrt(math.pi) / sigma * np.prod([math.sqrt(8 * math.pi ** 2 * i * kT / H_PLANCK ** 2) for i in Iv])
        S_r, H_r, nlin = R_KCAL * (math.log(q) + 1.5), 1.5 * RT, 0
    nu = np.array([f for f in freqs_cm if f > 1e-3])
    x = H_PLANCK * C_LIGHT * nu / kT
    zpe = float((0.5 * H_PLANCK * C_LIGHT * nu).sum() * NA / 4184.0)
    H_v = zpe + float((H_PLANCK * C_LIGHT * nu / np.expm1(x)).sum() * NA / 4184.0)
    S_harm = R_KCAL * (x / np.expm1(x) - np.log1p(-np.exp(-x)))
    mu = H_PLANCK / (8 * math.pi ** 2 * C_LIGHT * nu)
    Bav = 1e-44
    mup = mu * Bav / (mu + Bav)
    S_free = R_KCAL * (0.5 + np.log(np.sqrt(8 * math.pi ** 3 * mup * kT / H_PLANCK ** 2)))
    w = 1.0 / (1.0 + (nu0 / nu) ** 4) if nu0 > 0 else np.ones_like(nu)
    S_v = float((w * S_harm + (1 - w) * S_free).sum())
    S_e = R_KCAL * math.log(mult)
    H = H_t + H_r + H_v
    S = S_t + S_r + S_v + S_e
    G = H - T * S
    if std_state == "1M":
        G += RT * math.log(0.082057366 * T)
    if water:          # pure-liquid standard state for free water: 55.3 M
        G += RT * math.log(55.3)
    return {"T": T, "ZPE": zpe, "H_corr": H, "S": S * 1000, "G_corr": G, "n_real": int(len(nu)), "linear": nlin}


def freqs_from_hessian(mol, h):
    from pyscf.hessian import thermo
    res = thermo.harmonic_analysis(mol, h)
    fw = np.asarray(res["freq_wavenumber"])
    freqs = [float(-abs(f.imag)) if abs(np.imag(f)) > 1e-6 else float(np.real(f)) for f in fw]
    modes = np.asarray(res["norm_mode"]).real
    return freqs, modes


# ============================================================================================
# PySCF helpers (imported lazily so dry run / self-test need numpy only)
# ============================================================================================
_LOGS = {}


def make_mol(syms, xyz, charge, spin2, basis, log):
    """Build a Mole that appends to the job log (gto.M(output=...) would truncate it each time)."""
    from pyscf import gto
    if log not in _LOGS:
        _LOGS[log] = open(log, "a", buffering=1)
    mol = gto.Mole()
    mol.atom = [(s, tuple(p)) for s, p in zip(syms, xyz)]
    mol.basis, mol.charge, mol.spin, mol.unit = basis, charge, spin2, "Angstrom"
    mol.verbose, mol.max_memory = 4, CFG_MEM[0]
    mol.stdout = _LOGS[log]
    mol.build()
    return mol


CFG_MEM = [8000]


def make_mf(mol, xc, solvent, cfg):
    from pyscf import dft
    mf = dft.UKS(mol)
    mf.xc = FUNCTIONALS[xc]
    mf = mf.density_fit()
    mf.grids.level = cfg["grid"]
    mf.conv_tol = 1e-8
    mf.max_cycle = 200
    mf.level_shift = 0.1
    mf.damp = 0.0
    if solvent == "pcm":
        mf = mf.PCM()
        mf.with_solvent.method = "IEF-PCM"
        mf.with_solvent.eps = 78.3553
    return mf


def run_scf(mf, dm0=None):
    """SCF with second-order fallback (the Step 2 copper fix). Returns converged-or-best object."""
    mf.kernel(dm0)
    if not mf.converged:
        dm = mf.make_rdm1()
        mf.level_shift = 0.3
        mf.damp = 0.5
        mf.kernel(dm)
    if not mf.converged:
        try:
            mf2 = mf.newton()
            mf2.max_cycle = 100
            mf2.kernel(mf.make_rdm1())
            if mf2.converged:
                return mf2
        except Exception:
            pass
    return mf


def stabilize(mf, cycles=2):
    """Internal stability check; follow instabilities (finds lower BS / electron-transfer solutions)."""
    stable = True
    for _ in range(cycles):
        try:
            mo, _, stable, _ = mf.stability(return_status=True)
        except Exception:
            return mf, None
        if stable:
            break
        mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
    return mf, bool(stable)


def flip_guess(mol_hs_dm, mol, atoms):
    """Broken-symmetry guess: swap alpha/beta density blocks on the AOs of `atoms`."""
    dma, dmb = mol_hs_dm
    idx = np.concatenate([np.arange(p0, p1) for (_, _, p0, p1) in (mol.aoslice_by_atom()[a] for a in atoms)])
    A, Bm = dma.copy(), dmb.copy()
    ix = np.ix_(idx, idx)
    A[ix], Bm[ix] = dmb[ix], dma[ix]
    return np.array([A, Bm])


def diagnostics(mf, groups, spin2, syms, xyz):
    from pyscf.scf import uhf
    mol = mf.mol
    dm = mf.make_rdm1()
    ss, mult = mf.spin_square()
    try:
        (_, sp_atom) = uhf.mulliken_spin_pop(mol, dm, s=mf.get_ovlp(), verbose=0)
    except Exception:
        sp_atom = np.zeros(mol.natm)
    try:
        _, chg = mf.mulliken_pop(verbose=0)
    except Exception:
        chg = np.zeros(mol.natm)
    s = spin2 / 2
    out = {"S2": float(ss), "S2_exact": s * (s + 1), "spin_atoms": [float(v) for v in sp_atom],
           "spin_groups": {g: float(sum(sp_atom[i] for i in idx)) for g, idx in groups.items()},
           "charge_groups": {g: float(sum(chg[i] for i in idx)) for g, idx in groups.items()}}
    if "O2" in groups and len(groups["O2"]) == 2:
        a, b = groups["O2"]
        out["d_OO"] = float(np.linalg.norm(xyz[a] - xyz[b]))
        if "Fe" in groups:
            fe = groups["Fe"][0]
            out["d_FeO"] = float(min(np.linalg.norm(xyz[fe] - xyz[a]), np.linalg.norm(xyz[fe] - xyz[b])))
    return out


def opt_kernel(mf, cfg, constraints=None, maxsteps=None, loose=False, transition=False, hessian=None,
               on_step=None):
    from pyscf.geomopt import geometric_solver
    g = mf.nuc_grad_method().as_scanner()
    kw = {}
    if loose:
        kw["convergence_set"] = "GAU_LOOSE"
    if transition:
        kw["transition"] = True
        kw["hessian"] = True if hessian is None else hessian
    if constraints:
        kw["constraints"] = constraints
    last = {}

    def cb(envs):
        last["energy"] = float(envs["energy"])
        last["mol"] = envs["mol"]
        if on_step:
            on_step(envs["mol"], float(envs["energy"]))
    conv, mol = geometric_solver.kernel(g, assert_convergence=False, callback=cb, maxsteps=maxsteps or cfg["maxsteps"], **kw)
    return conv, mol, g.base, last.get("energy")


def mol_geom(mol):
    from pyscf.lib import param
    return [mol.atom_symbol(i) for i in range(mol.natm)], mol.atom_coords() * param.BOHR


# ============================================================================================
# Job runners
# ============================================================================================
def start_geometry(cfg, s, spin2):
    key_specific, key = f"{s.name}:{spin2}", s.name
    seeds = cfg.get("seeds", {})
    if key_specific in seeds:
        return read_xyz(seeds[key_specific]), f"seed {seeds[key_specific]}"
    if key in seeds:
        return read_xyz(seeds[key]), f"seed {seeds[key]}"
    return s.builder(), "builder"


def run_opt(job, cfg, jd, log):
    sp = species_table(cfg)
    s = sp[job["species"]]
    m = job["spin2"]
    last_xyz, chk = os.path.join(jd, "last.xyz"), os.path.join(jd, "scf.chk")
    if os.path.exists(last_xyz):
        (syms, xyz), origin = read_xyz(last_xyz), "resumed from last.xyz"
    else:
        (syms, xyz), origin = start_geometry(cfg, s, m)
        write_xyz(os.path.join(jd, "start.xyz"), syms, xyz, origin)
    groups = auto_groups(syms, xyz)
    mol = make_mol(syms, xyz, s.charge, m, cfg["basis"], log)
    mf = make_mf(mol, "B3LYP", s.opt_solvent, cfg)
    mf.chkfile = chk
    guess = "default"
    if os.path.exists(chk) and origin.startswith("resumed"):
        dm0, guess = mf.from_chk(chk), "chk"
    elif m in s.bs and s.bs[m][0] in groups:
        grp, hs = s.bs[m]
        molh = make_mol(syms, xyz, s.charge, hs, cfg["basis"], log)
        mfh = run_scf(make_mf(molh, "B3LYP", s.opt_solvent, cfg))
        dm_bs = flip_guess(mfh.make_rdm1(), mol, groups[grp])
        mf_bs = run_scf(make_mf(mol, "B3LYP", s.opt_solvent, cfg), dm_bs)
        mf_df = run_scf(make_mf(mol, "B3LYP", s.opt_solvent, cfg))
        pick = mf_bs if (mf_bs.converged and mf_bs.e_tot <= mf_df.e_tot + 1e-6) or not mf_df.converged else mf_df
        guess = f"broken-symmetry (flip {grp} from 2S={hs})" if pick is mf_bs else "default (lower than BS)"
        dm0 = pick.make_rdm1()
    else:
        dm0 = None
    mf = run_scf(mf, dm0)
    stable0 = None
    if cfg["stability"] and guess != "chk":
        mf, stable0 = stabilize(mf)
    mf.chkfile = chk

    def on_step(mol_, e):
        sy, xy = mol_geom(mol_)
        write_xyz(last_xyz, sy, xy, f"E={e:.10f}")
    conv, mol_opt, mf_last, _ = opt_kernel(mf, cfg, on_step=on_step,
                                           maxsteps=cfg["maxsteps_fe"] if "Fe" in syms else cfg["maxsteps"])
    syms, xyz = mol_geom(mol_opt)
    mol = make_mol(syms, xyz, s.charge, m, cfg["basis"], log)
    mf = make_mf(mol, "B3LYP", s.opt_solvent, cfg)
    mf.chkfile = chk
    mf = run_scf(mf, mf.from_chk(chk) if os.path.exists(chk) else None)
    stable1 = None
    if cfg["stability"]:
        e_before = mf.e_tot
        mf, stable1 = stabilize(mf)
        if mf.e_tot < e_before - 1e-5:
            log_note(log, f"final-geometry instability lowered E by {(e_before - mf.e_tot) * HARTREE2KCAL:.2f} kcal/mol")
    write_xyz(os.path.join(jd, "final.xyz"), syms, xyz, f"{s.name} 2S={m} B3LYP/{cfg['basis']} {s.opt_solvent}")
    d = diagnostics(mf, groups, m, syms, xyz)
    return {"status": "ok", "converged_opt": bool(conv), "converged_scf": bool(mf.converged), "E": float(mf.e_tot),
            "solvent": s.opt_solvent, "guess": guess, "origin": origin, "stable_start": stable0,
            "stable_final": stable1, "groups": groups, "syms": syms, "xyz": xyz.tolist(), **d}


def load_opt(out, species, spin2):
    r = read_result(out, f"opt:{species}:{spin2}")
    if not r or r.get("status") != "ok":
        return None
    return r


def run_sp(job, cfg, jd, log):
    sp = species_table(cfg)
    s = sp[job["species"]]
    m = job["spin2"]
    o = load_opt(cfg["out"], s.name, m)
    syms, xyz = o["syms"], np.array(o["xyz"])
    chk_opt = os.path.join(job_dir(cfg["out"], f"opt:{s.name}:{m}"), "scf.chk")
    part_path = os.path.join(jd, "partial.json")
    res = json.load(open(part_path)) if os.path.exists(part_path) else {}
    tasks = [(f, "gas") for f in s.sp_gas] + [(f, "pcm") for f in s.sp_pcm]
    mol = make_mol(syms, xyz, s.charge, m, cfg["basis"], log)
    dm_ref = None
    if os.path.exists(chk_opt):
        try:
            dm_ref = make_mf(mol, "B3LYP", "gas", cfg).from_chk(chk_opt)
        except Exception:
            dm_ref = None
    for f, solv in tasks:
        key = f"{f}|{solv}"
        if key in res:
            continue
        mf = run_scf(make_mf(mol, f, solv, cfg), dm_ref)
        if cfg["stability"]:
            mf, _ = stabilize(mf, cycles=1)
        d = diagnostics(mf, o["groups"], m, syms, xyz)
        res[key] = {"E": float(mf.e_tot), "converged": bool(mf.converged), "S2": d["S2"],
                    "spin_groups": d["spin_groups"]}
        write_json(part_path, res)
    return {"status": "ok", "sp": res}


def run_freq(job, cfg, jd, log):
    sp = species_table(cfg)
    s = sp[job["species"]]
    opts = {m: load_opt(cfg["out"], s.name, m) for m in s.spins}
    opts = {m: o for m, o in opts.items() if o}
    if not opts:
        return {"status": "na", "reason": "no optimised states"}
    emin = min(o["E"] for o in opts.values())
    pick = [m for m, o in opts.items() if (o["E"] - emin) * HARTREE2KCAL <= cfg["freq_window"]]
    part_path = os.path.join(jd, "partial.json")
    res = json.load(open(part_path)) if os.path.exists(part_path) else {}
    for m in pick:
        if str(m) in res:
            continue
        o = opts[m]
        syms, xyz = o["syms"], np.array(o["xyz"])
        mol = make_mol(syms, xyz, s.charge, m, cfg["basis"], log)
        mf = make_mf(mol, "B3LYP", s.opt_solvent, cfg)
        chk = os.path.join(job_dir(cfg["out"], f"opt:{s.name}:{m}"), "scf.chk")
        mf = run_scf(mf, mf.from_chk(chk) if os.path.exists(chk) else None)
        h = mf.Hessian().kernel()
        freqs, _ = freqs_from_hessian(mol, h)
        n_imag = sum(1 for f in freqs if f < -cfg["imag_tol"])
        th = {str(T): thermo_qrrho(syms, xyz, freqs, T, m + 1, s.sigma, water=s.water_std)
              for T in (T_ROOM, T_RETORT)}
        res[str(m)] = {"freqs": freqs, "n_imag": n_imag, "thermo": th, "E": float(mf.e_tot)}
        write_json(part_path, res)
    return {"status": "ok", "freq": res}


def scan_setup(job, cfg):
    """Returns syms, xyz, groups, (i, j) scan pair, grid, charge, meta."""
    out = cfg["out"]
    if job["scan"] == "B1":
        o = load_opt(out, "B_FeH2O2", job["spin2"])
        syms, xyz = o["syms"], np.array(o["xyz"])
        fe = syms.index("Fe")
        h2o2 = o["groups"]["H2O2"]
        oa = min((i for i in h2o2 if syms[i] == "O"), key=lambda i: np.linalg.norm(xyz[i] - xyz[fe]))
        ob = next(i for i in h2o2 if syms[i] == "O" and i != oa)
        d0 = float(np.linalg.norm(xyz[oa] - xyz[ob]))
        grid = list(np.round(np.arange(round(d0 + 0.1, 2), 3.21, cfg["scan_step_B"]), 3))
        meta = {"Oa_Fe_bound": oa, "Ob": ob, "d0": d0, "coordinate": "O-O distance (O-O homolysis)"}
        return syms, xyz, o["groups"], (oa, ob), grid, 2, meta
    if job["scan"] == "B2":
        prev = read_result(out, f"scanB1:{job['spin2']}")
        last = prev["points"][-1]
        syms, xyz = prev["syms"], np.array(last["xyz"])
        oa, ob = prev["meta"]["Oa_Fe_bound"], prev["meta"]["Ob"]
        ha = next(j for j in range(len(syms)) if syms[j] == "H" and np.linalg.norm(xyz[j] - xyz[oa]) < 1.15)
        d0 = float(np.linalg.norm(xyz[ha] - xyz[ob]))
        grid = list(np.round(np.arange(min(d0, 2.6) - 0.1, 0.949, -cfg["scan_step_C"]), 3))
        meta = {"H_on_FeOH": ha, "Ob": ob, "Oa": oa, "d0": d0,
                "coordinate": "H(Fe-OH)...O(.OH) distance (.OH takes H: Fe(III)-OH -> Fe(IV)=O + H2O)"}
        groups = auto_groups(syms, xyz)
        return syms, xyz, groups, (ha, ob), grid, 2, meta
    # Part C
    so = load_opt(out, job["sub"], 0)
    sub_geom = (so["syms"], np.array(so["xyz"]))
    if job["rad"] == "ferryl":
        ro = load_opt(out, "B_ferryl", 4)
    else:
        ro = load_opt(out, job["rad"], RADICALS[job["rad"]][1])
    rad_geom = (ro["syms"], np.array(ro["xyz"]))
    fer = job["rad"] == "ferryl"
    d0 = cfg["d_start_ferryl"] if fer else cfg["d_start_C"]
    step = cfg["scan_step_ferryl"] if fer else cfg["scan_step_C"]
    syms, xyz, idx = build_abstraction_complex(job["sub"], job["rad"], job["site"], d0, sub_geom, rad_geom)
    groups = {"substrate": list(range(len(sub_geom[0]))),
              "radical": list(range(len(sub_geom[0]), len(syms)))}
    if "Fe" in syms:
        groups["Fe"] = [syms.index("Fe")]
    grid = list(np.round(np.arange(d0, 0.949, -step), 3))
    meta = {"C": idx["C"], "H": idx["H"], "X": idx["X"], "coordinate": "X...H distance (H-atom abstraction)"}
    return syms, xyz, groups, (idx["H"], idx["X"]), grid, job["charge"], meta


def run_scan(job, cfg, jd, log):
    path = os.path.join(jd, "partial.json")
    solvent = "gas" if job["scan"] in ("B1", "B2") else "pcm"
    if os.path.exists(path):
        st = json.load(open(path))
    else:
        syms, xyz, groups, pair, grid, charge, meta = scan_setup(job, cfg)
        write_xyz(os.path.join(jd, "start.xyz"), syms, xyz, json.dumps(meta))
        st = {"syms": syms, "start_xyz": xyz.tolist(), "groups": groups, "pair": list(pair), "grid": grid,
              "charge": charge, "meta": meta, "points": [], "solvent": solvent}
        write_json(path, st)
    syms, groups, (i, j) = st["syms"], st["groups"], st["pair"]
    xyz = np.array(st["points"][-1]["xyz"]) if st["points"] else np.array(st["start_xyz"])
    chk = os.path.join(jd, "scf.chk")
    for d in st["grid"][len(st["points"]):]:
        mol = make_mol(syms, xyz, st["charge"], job["spin2"], cfg["basis"], log)
        mf = make_mf(mol, "B3LYP", solvent, cfg)
        dm0 = mf.from_chk(chk) if os.path.exists(chk) else None
        mf = run_scf(mf, dm0)
        if dm0 is None and cfg["stability"]:
            mf, _ = stabilize(mf)
        mf.chkfile = chk
        cons = os.path.join(jd, "constraints.txt")
        with open(cons, "w") as f:
            f.write(f"$set\ndistance {i + 1} {j + 1} {d:.4f}\n")
        conv, mol_opt, mf_last, e = opt_kernel(mf, cfg, constraints=cons, loose=cfg["loose_scans"],
                                               maxsteps=cfg["maxsteps_scan"])
        sy, xyz = mol_geom(mol_opt)
        mf_last.chkfile = chk
        try:
            from pyscf.scf import chkfile as _c
            _c.dump_scf(mol_opt, chk, mf_last.e_tot, mf_last.mo_energy, mf_last.mo_coeff, mf_last.mo_occ)
        except Exception:
            pass
        dg = diagnostics(mf_last, groups, job["spin2"], sy, xyz)
        st["points"].append({"d": float(d), "E": float(mf_last.e_tot), "converged": bool(conv),
                             "scf_converged": bool(mf_last.converged), "xyz": xyz.tolist(),
                             "S2": dg["S2"], "spin_groups": dg["spin_groups"]})
        write_json(path, st)
        write_xyz(os.path.join(jd, f"pt{len(st['points']):02d}.xyz"), sy, xyz, f"d={d} E={mf_last.e_tot:.10f}")
    if not st["points"]:
        return {"status": "na", "reason": "empty scan grid"}
    E = np.array([p["E"] for p in st["points"]])
    k = int(np.argmax(E))
    st["imax"] = k
    st["interior_max"] = bool(0 < k < len(E) - 1)
    st["dE_max_from_first"] = float((E[k] - E[0]) * HARTREE2KCAL)
    st["dE_end_from_first"] = float((E[-1] - E[0]) * HARTREE2KCAL)
    st["status"] = "ok"
    write_xyz(os.path.join(jd, "scan_max.xyz"), syms, np.array(st["points"][k]["xyz"]), f"scan max d={st['points'][k]['d']}")
    return st


def run_ts(job, cfg, jd, log):
    scan = read_result(cfg["out"], job["scan_id"])
    if not scan.get("interior_max"):
        return {"status": "na", "reason": "scan has no interior maximum (no barrier along this path, or "
                                          "the barrier lies outside the scanned range)"}
    k = scan["imax"]
    syms = scan["syms"]
    xyz = np.array(scan["points"][k]["xyz"])
    mol = make_mol(syms, xyz, scan["charge"], job["spin2"], cfg["basis"], log)
    mf = make_mf(mol, "B3LYP", "pcm", cfg)
    chk = os.path.join(jd, "scf.chk")
    mf = run_scf(mf, None)
    mf.chkfile = chk
    conv, mol_ts, mf_last, _ = opt_kernel(mf, cfg, transition=True, maxsteps=cfg["maxsteps_ts"])
    sy, xyz = mol_geom(mol_ts)
    mol = make_mol(sy, xyz, scan["charge"], job["spin2"], cfg["basis"], log)
    mf = make_mf(mol, "B3LYP", "pcm", cfg)
    mf = run_scf(mf, mf_last.make_rdm1())
    h = mf.Hessian().kernel()
    freqs, modes = freqs_from_hessian(mol, h)
    imag = [(n, f) for n, f in enumerate(freqs) if f < -cfg["imag_tol"]]
    meta = scan["meta"]
    react = [meta["C"], meta["H"], meta["X"]]
    frac, nu_i = 0.0, None
    if imag:
        n0, nu_i = min(imag, key=lambda t: t[1])
        disp = (modes[n0] ** 2).sum(axis=1)
        frac = float(disp[react].sum() / disp.sum())
    verified = len(imag) == 1 and frac >= 0.5 and abs(nu_i) >= 300
    th = {str(T): thermo_qrrho(sy, xyz, freqs, T, job["spin2"] + 1) for T in (T_ROOM, T_RETORT)}
    groups = scan["groups"]
    dg = diagnostics(mf, groups, job["spin2"], sy, xyz)
    write_xyz(os.path.join(jd, "ts.xyz"), sy, xyz, f"TS verified={verified} nu={nu_i}")
    return {"status": "ok", "converged_opt": bool(conv), "E": float(mf.e_tot), "freqs": freqs,
            "n_imag": len(imag), "nu_imag": nu_i, "mode_fraction_on_C_H_X": frac, "verified": verified,
            "thermo": th, "syms": sy, "xyz": xyz.tolist(), "groups": groups, "charge": scan["charge"],
            "d_CH": float(np.linalg.norm(xyz[meta["C"]] - xyz[meta["H"]])),
            "d_XH": float(np.linalg.norm(xyz[meta["X"]] - xyz[meta["H"]])), **dg}


def run_tssp(job, cfg, jd, log):
    ts = read_result(cfg["out"], job["ts_id"])
    if not ts or ts.get("status") != "ok":
        return {"status": "na", "reason": "no TS"}
    syms, xyz = ts["syms"], np.array(ts["xyz"])
    mol = make_mol(syms, xyz, ts["charge"], job["spin2"], cfg["basis"], log)
    part_path = os.path.join(jd, "partial.json")
    res = json.load(open(part_path)) if os.path.exists(part_path) else {}
    for f in cfg["functionals"]:
        key = f"{f}|pcm"
        if key in res:
            continue
        mf = run_scf(make_mf(mol, f, "pcm", cfg))
        res[key] = {"E": float(mf.e_tot), "converged": bool(mf.converged), "S2": float(mf.spin_square()[0])}
        write_json(part_path, res)
    return {"status": "ok", "sp": res}


RUNNERS = {"opt": run_opt, "sp": run_sp, "freq": run_freq, "scan": run_scan, "ts": run_ts, "tssp": run_tssp}


def log_note(log, msg):
    with open(log, "a") as f:
        f.write(f"\n### step3c: {msg}\n")


def worker_main(jid, out):
    cfg = json.load(open(os.path.join(out, "config.json")))
    cfg["out"] = out
    CFG_MEM[0] = cfg["mem_mb"]
    job = next(j for j in build_jobs(cfg) if j["id"] == jid)
    jd = job_dir(out, jid)
    os.makedirs(jd, exist_ok=True)
    log = os.path.join(jd, "pyscf.log")
    from pyscf import lib
    lib.num_threads(cfg["threads"])
    lib.param.TMPDIR = os.path.join(jd, "tmp")
    os.makedirs(lib.param.TMPDIR, exist_ok=True)
    t0 = time.time()
    try:
        res = RUNNERS[job["kind"]](job, cfg, jd, log)
    except Exception as e:
        res = {"status": "failed", "error": repr(e), "traceback": traceback.format_exc()}
    res["job"] = jid
    res["wall_s"] = time.time() - t0
    res["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    write_json(os.path.join(jd, "result.json"), res)
    shutil.rmtree(lib.param.TMPDIR, ignore_errors=True)
    return 0 if res["status"] in ("ok", "na") else 1


# ============================================================================================
# Cost estimate
# ============================================================================================
def nbf_of(syms):
    return sum(NBF_SVP[s] for s in syms)


def job_size(job, cfg, sp):
    """(n_basis, gradient-equivalents) heuristic."""
    if job["kind"] in ("opt", "sp", "freq"):
        s = sp[job["species"]]
        syms = s.builder()[0]
        nb = nbf_of(syms)
        fe = "Fe" in syms
        if job["kind"] == "opt":
            ge = (cfg["est_opt_steps_fe"] if fe else 20) * (1.4 if s.opt_solvent == "pcm" else 1.0)
            if cfg["stability"]:
                ge += 4
            if job["spin2"] in s.bs:
                ge += 2
        elif job["kind"] == "sp":
            ge = 0.7 * (len(s.sp_gas) + 1.3 * len(s.sp_pcm))
        else:
            ge = 18 * (1 + 0.5 * (len(s.spins) > 1)) if (fe or len(syms) > 3) else 3
        return nb, ge
    if job["kind"] == "scan":
        if job["scan"] in ("B1", "B2"):
            syms = sp["B_FeH2O2"].builder()[0]
            npts = len(np.arange(1.57, 3.21, cfg["scan_step_B"])) if job["scan"] == "B1" else len(
                np.arange(2.5, 0.949, -cfg["scan_step_C"]))
        else:
            rs = sp["B_ferryl"].builder()[0] if job["rad"] == "ferryl" else geom(job["rad"])[0]
            syms = geom(job["sub"])[0] + rs
            fer = job["rad"] == "ferryl"
            npts = len(np.arange(cfg["d_start_ferryl"] if fer else cfg["d_start_C"], 0.949,
                                 -(cfg["scan_step_ferryl"] if fer else cfg["scan_step_C"])))
        return nbf_of(syms), npts * cfg["est_scan_steps"] * (1.4 if job["scan"] == "C" else 1.0)
    _, sub, _, rad, _ = job["id"].split(":")
    rs = sp["B_ferryl"].builder()[0] if rad == "ferryl" else geom(rad)[0]
    return nbf_of(geom(sub)[0] + rs), (60 if job["kind"] == "ts" else 6)


def estimate(cfg, jobs, out):
    sp = species_table(cfg)
    bench = None
    bpath = os.path.join(out, "benchmark.json")
    if os.path.exists(bpath):
        bench = json.load(open(bpath))
    t_ref = bench["t_grad_s"] if bench else cfg["t_ref_s"]
    nb_ref = bench["nbf"] if bench else 300
    rows, tot = [], 0.0
    for j in jobs:
        nb, ge = job_size(j, cfg, sp)
        t = ge * t_ref * (nb / nb_ref) ** 3 / 3600 * (1.6 if j["kind"] == "freq" else 1.0)
        rows.append((j["id"], nb, ge, t))
        tot += t
    return rows, tot, bench


# ============================================================================================
# Orchestrator
# ============================================================================================
def default_cfg(a):
    ncpu = os.cpu_count() or 4
    try:
        mem_kb = int(next(l for l in open("/proc/meminfo") if l.startswith("MemTotal")).split()[1])
    except Exception:
        mem_kb = 16_000_000
    workers = a.workers or max(1, min(4, ncpu // 8))
    threads = a.threads or max(1, ncpu // workers)
    cfg = {
        "version": VERSION, "parts": a.parts.split(","), "functionals": a.functionals.split(","),
        "basis": a.basis, "grid": 3, "workers": workers, "threads": threads,
        "mem_mb": int(mem_kb / 1024 * 0.75 / workers), "stability": not a.no_stability,
        "maxsteps": 100, "maxsteps_fe": 150, "maxsteps_scan": 60, "maxsteps_ts": 80,
        "loose_scans": True, "scan_step_B": 0.15, "scan_step_C": 0.1, "d_start_C": 2.0,
        "fenton_spins": [int(v) for v in a.fenton_spins.split(",")],
        "radicals": a.radicals.split(","), "substrates": a.substrates.split(","),
        "ferryl_triplet": a.ferryl_triplet, "ts": a.ts, "fe_freq": not a.no_fe_freq,
        "freq_window": 3.0, "imag_tol": 30.0, "seeds": {}, "only": a.only,
        "t_ref_s": 280.0, "est_opt_steps_fe": 45, "est_scan_steps": 10,
        "scan_step_ferryl": 0.15, "d_start_ferryl": 1.9,
    }
    for sd in a.seed or []:
        k, v = sd.split("=", 1)
        cfg["seeds"][k] = os.path.abspath(v)
    if a.smoke:
        cfg.update({"basis": "sto-3g", "functionals": ["B3LYP", "PBE"], "parts": ["B", "C"], "stability": True,
                    "radicals": ["OH"], "substrates": ["butylamine"], "fenton_spins": [], "fe_freq": False,
                    "maxsteps": 40, "maxsteps_fe": 6, "maxsteps_scan": 25, "scan_step_C": 0.25, "d_start_C": 1.75,
                    "only": a.only or r"(:B_ferryl:4$|:OH(:|$)|:H2O(:|$)|:butylamine(_CNrad)?(:|$)|^scanC|^ts)", "ts": "C"})
    return cfg


def cfg_hash(cfg):
    keep = {k: v for k, v in cfg.items() if k not in ("workers", "threads", "mem_mb", "out", "t_ref_s", "max_hours",
                                                    "poll_s", "shutdown_cmd")}
    return hashlib.sha1(json.dumps(keep, sort_keys=True).encode()).hexdigest()[:10]


def do_shutdown(cfg, reason, log):
    cmd = cfg.get("shutdown_cmd")
    if not cmd:
        log(f"Not shutting down ({reason}; shutdown disabled).")
        return
    log(f"Shutting down VM ({reason}): {' '.join(cmd)}   (cancel within the delay: sudo shutdown -c)")
    try:
        subprocess.run(cmd, check=False)
    except Exception as e:
        log(f"Shutdown command failed: {e!r}")


def orchestrate(cfg, out):
    jobs = build_jobs(cfg)
    by_id = {j["id"]: j for j in jobs}
    logf = open(os.path.join(out, "progress.log"), "a")

    def log(msg):
        line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()
    state = {}
    for j in jobs:
        r = read_result(out, j["id"])
        state[j["id"]] = r["status"] if r and r["status"] in ("ok", "na") else "todo"
    n_done = sum(v != "todo" for v in state.values())
    log(f"step3c survey {VERSION}: {len(jobs)} jobs, {n_done} already done; "
        f"{cfg['workers']} workers x {cfg['threads']} threads, {cfg['mem_mb']} MB each; parts {cfg['parts']}")
    running = {}
    t_start = time.time()
    stop_reason, interrupted = None, False
    user_signal = {"hit": False}

    def on_signal(sig, frame):
        user_signal["hit"] = True
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, on_signal)
    try:
        while True:
            for jid, p in list(running.items()):
                rc = p.poll()
                if rc is None:
                    continue
                del running[jid]
                r = read_result(out, jid)
                if r and r["status"] in ("ok", "na"):
                    state[jid] = r["status"]
                    log(f"done   {jid}  ({r['status']}, {r.get('wall_s', 0) / 60:.1f} min)")
                else:
                    state[jid] = "failed"
                    err = (r or {}).get("error", f"worker exit code {rc}, no result")
                    if not r:
                        jd = job_dir(out, jid)
                        os.makedirs(jd, exist_ok=True)
                        write_json(os.path.join(jd, "result.json"), {"status": "failed", "error": err, "job": jid})
                    log(f"FAILED {jid}: {err}")
                try:
                    write_summary(cfg, out, quiet=True)
                except Exception as e:
                    log(f"(summary refresh failed: {e!r})")
            changed = True
            while changed:
                changed = False
                for j in jobs:
                    if state[j["id"]] == "todo" and any(state[d] in ("failed", "skipped") for d in j["deps"]):
                        state[j["id"]] = "skipped"
                        log(f"skip   {j['id']} (a dependency failed)")
                        changed = True
            if os.path.exists(os.path.join(out, "STOP")) and not stop_reason:
                stop_reason = "STOP file"
                log("STOP file found: no new jobs; waiting for running jobs.")
            if (time.time() - t_start) / 3600 > cfg["max_hours"] and not stop_reason:
                stop_reason = f"max wall time {cfg['max_hours']} h"
                log(f"{stop_reason} reached: terminating running jobs (they resume on the next run).")
                for p in running.values():
                    p.terminate()
            if not stop_reason:
                ready = [j for j in jobs if state[j["id"]] == "todo" and j["id"] not in running
                         and all(state[d] in ("ok",) or (state[d] == "na") for d in j["deps"])]
                ready.sort(key=lambda j: j["prio"])
                for j in ready[: max(0, cfg["workers"] - len(running))]:
                    env = dict(os.environ, OMP_NUM_THREADS=str(cfg["threads"]), MKL_NUM_THREADS=str(cfg["threads"]),
                               OPENBLAS_NUM_THREADS=str(cfg["threads"]))
                    jd = job_dir(out, j["id"])
                    os.makedirs(jd, exist_ok=True)
                    p = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--worker", j["id"], "--out", out],
                                         env=env, stdout=open(os.path.join(jd, "worker.out"), "a"),
                                         stderr=subprocess.STDOUT)
                    running[j["id"]] = p
                    log(f"start  {j['id']}")
            if not running:
                todo = [k for k, v in state.items() if v == "todo"]
                if stop_reason or not todo:
                    break
                if not any(all(state[d] in ("ok", "na") for d in by_id[k]["deps"]) for k in todo):
                    log(f"{len(todo)} jobs cannot start (blocked).")
                    break
            time.sleep(cfg["poll_s"])
    except KeyboardInterrupt:
        interrupted = True
        log("Interrupted by user signal: terminating workers. No shutdown (rerun to resume).")
        for p in running.values():
            p.terminate()
    except Exception as e:
        log(f"Orchestrator error: {e!r}\n{traceback.format_exc()}")
        stop_reason = "orchestrator error"
    finally:
        try:
            path = write_summary(cfg, out)
            log(f"Summary written: {path}")
        except Exception as e:
            log(f"Summary failed: {e!r}")
        counts = {}
        for v in state.values():
            counts[v] = counts.get(v, 0) + 1
        log(f"Final state: {counts}; wall {(time.time() - t_start) / 3600:.2f} h")
        if not interrupted:
            do_shutdown(cfg, stop_reason or "all jobs finished", log)
        logf.close()
    return state


# ============================================================================================
# Summary
# ============================================================================================
def best_states(out, s, level):
    """{2S: energy} for a species at a level 'B3LYP|gas' etc.; 'opt' = optimisation level."""
    res = {}
    for m in s.spins:
        if level == "opt":
            o = load_opt(out, s.name, m)
            if o:
                res[m] = o["E"]
        else:
            r = read_result(out, f"sp:{s.name}:{m}")
            if r and r.get("status") == "ok" and level in r["sp"] and r["sp"][level]["converged"]:
                res[m] = r["sp"][level]["E"]
    return res


def gcorr(out, s, m, T):
    if not s.freq:
        return None
    r = read_result(out, f"freq:{s.name}")
    if not r or r.get("status") != "ok" or str(m) not in r["freq"]:
        return None
    return r["freq"][str(m)]["thermo"][str(T)]["G_corr"]


def species_G(out, sp, name, level, T=None):
    """Lowest-spin energy (kcal/mol, absolute) at `level`, plus G correction if T given and available.
    Returns (value, spin2, has_G)."""
    s = sp[name]
    E = best_states(out, s, level)
    if not E:
        return None, None, False
    m = min(E, key=E.get)
    v = E[m] * HARTREE2KCAL
    if T is None:
        return v, m, False
    g = gcorr(out, s, m, T)
    if g is None:
        return v, m, False
    return v + g, m, True


def reaction(out, sp, lhs, rhs, level, T=None):
    tot, allG = 0.0, True
    for sign, side in ((-1, lhs), (1, rhs)):
        for n in side:
            v, _, g = species_G(out, sp, n, level, T)
            if v is None:
                return None, False
            tot += sign * v
            allG &= g
    return tot, allG


def fmt(v, nd=1):
    return "-" if v is None else f"{v:.{nd}f}"


def write_summary(cfg, out, quiet=False):
    sp = species_parts(cfg)
    F = cfg["functionals"]
    L = ["# Step 3c stage 1: DFT survey results\n",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by step3c_survey.py {VERSION}. Optimisation level "
         f"B3LYP/{cfg['basis']} (iron clusters gas phase, small molecules IEF-PCM water). Energies in kcal/mol.\n",
         "Decision rule (Step 3b lesson): flag a system for spin-pure CASCI/NEVPT2 when its two lowest spin "
         "states are within 5 kcal/mol for any functional, or a state within 10 kcal/mol of the ground "
         "state has |<S2> - S(S+1)| > 0.3 (broken symmetry or contamination).\n"]
    csv_rows = []
    flags = []
    # ---------- spin ladders (A and B species with >1 spin state)
    L.append("\n## 1. Spin-state ladders (single points at the B3LYP geometry of each state, gas phase)\n")
    for s in sp.values():
        if len(s.spins) < 2:
            continue
        L.append(f"\n### {s.label} (`{s.name}`)\n")
        hdr = "| 2S | " + " | ".join(F) + " | B3LYP-PCM | <S2> (exact) | spin Fe | spin by group | d(O-O) | opt / SCF conv |"
        L.append(hdr)
        L.append("|" + "---|" * (hdr.count("|") - 1))
        lad = {f: best_states(out, s, f"{f}|gas") for f in F}
        pcm = best_states(out, s, "B3LYP|pcm")
        ref = {f: min(v.values()) if v else None for f, v in lad.items()}
        refp = min(pcm.values()) if pcm else None
        near, contam = False, []
        for f, v in lad.items():
            if len(v) >= 2:
                e = sorted(v.values())
                if (e[1] - e[0]) * HARTREE2KCAL < 5:
                    near = True
        for m in s.spins:
            o = load_opt(out, s.name, m)
            cells = [fmt((lad[f][m] - ref[f]) * HARTREE2KCAL) if m in lad[f] else "-" for f in F]
            cp = fmt((pcm[m] - refp) * HARTREE2KCAL) if m in pcm else "-"
            if o:
                sg = ", ".join(f"{g} {v:+.2f}" for g, v in o["spin_groups"].items() if g != "Fe")
                dev = abs(o["S2"] - o["S2_exact"])
                b3 = lad.get("B3LYP", {})
                if dev > 0.3 and b3 and m in b3 and (b3[m] - min(b3.values())) * HARTREE2KCAL < 10:
                    contam.append(m)
                L.append(f"| {m} | " + " | ".join(cells) + f" | {cp} | {o['S2']:.2f} ({o['S2_exact']:.2f}) | "
                         f"{o['spin_groups'].get('Fe', 0):+.2f} | {sg} | {fmt(o.get('d_OO'), 3)} | "
                         f"{'yes' if o['converged_opt'] else 'NO'} / {'yes' if o['converged_scf'] else 'NO'} |")
                csv_rows.append({"table": "spin_ladder", "system": s.name, "2S": m,
                                 **{f"E_{f}_gas": (lad[f][m] - ref[f]) * HARTREE2KCAL if m in lad[f] else "" for f in F},
                                 "E_B3LYP_pcm": (pcm[m] - refp) * HARTREE2KCAL if m in pcm else "",
                                 "S2": o["S2"], "spin_Fe": o["spin_groups"].get("Fe", ""), "d_OO": o.get("d_OO", ""),
                                 "spin_groups": json.dumps(o["spin_groups"])})
            else:
                L.append(f"| {m} | " + " | ".join(cells) + f" | {cp} | (not done) | | | | |")
        verdict = []
        if near:
            verdict.append("two lowest states within 5 kcal/mol")
        if contam:
            verdict.append(f"contaminated low-lying state(s) 2S={contam}")
        if verdict:
            flags.append(f"`{s.name}`: " + "; ".join(verdict))
            L.append(f"\n**Flag for CASCI/NEVPT2:** {'; '.join(verdict)}.\n")
        elif not any(lad.values()):
            L.append("\n(Not computed yet.)\n")
        else:
            L.append("\nNo flag (clear ground state, no contaminated low-lying state).\n")
    # ---------- Part A diagnosis
    if "A" in cfg["parts"]:
        L.append("\n## 2. Part A: does the sugar switch oxygen on?\n")
        L.append("Signatures of electron transfer onto O2 (superoxide): d(O-O) ~1.30-1.35 A (free O2 1.21, "
                 "peroxide ~1.45), |spin on O2| ~1 with Fe spin moving toward Fe(III), or O2 charge near -1.\n")
        L.append("| System | lowest 2S (B3LYP gas) | d(O-O) | spin Fe | spin O2 | spin sugar | charge O2 | reading |")
        L.append("|---|---|---|---|---|---|---|---|")
        for name in ("A_FeO2", "A_FeEndO2"):
            if name not in sp:
                continue
            E = best_states(out, sp[name], "B3LYP|gas") or best_states(out, sp[name], "opt")
            if not E:
                continue
            m = min(E, key=E.get)
            o = load_opt(out, name, m)
            dOO = o.get("d_OO")
            so2 = o["spin_groups"].get("O2", 0.0)
            qo2 = o["charge_groups"].get("O2", 0.0)
            ssg = o["spin_groups"].get("organic")
            if dOO is None:
                reading = "?"
            elif dOO >= 1.38:
                reading = "peroxide-like (two electrons moved)"
            elif dOO >= 1.27:
                reading = "superoxide-like: O2 activated"
            else:
                reading = "O2 essentially intact (not activated)"
            L.append(f"| {sp[name].label} | {m} | {fmt(dOO, 3)} | {o['spin_groups'].get('Fe', 0):+.2f} | {so2:+.2f} | "
                     f"{fmt(ssg, 2)} | {qo2:+.2f} | {reading} |")
        lhs, rhs = ["A_FeEnd", "O2"], ["A_FeEndO2", "H2O"]
        e, _ = reaction(out, sp, lhs, rhs, "B3LYP|pcm")
        g, okg = reaction(out, sp, lhs, rhs, "B3LYP|pcm", T_RETORT)
        L.append(f"\nO2 binding (water exchange), [Fe(H2O)4(enediolate)]+ + O2 -> [Fe(H2O)3(enediolate)(O2)]+ + H2O: "
                 f"Delta E (B3LYP-PCM) = {fmt(e)}; Delta G(121 C) = {fmt(g) if okg else '- (needs freq jobs)'} "
                 f"(1 M; water at 55.3 M). Positive = O2 does not displace a water.\n")
    # ---------- Part B
    if "B" in cfg["parts"]:
        L.append("\n## 3. Part B: Fenton channels\n")
        L.append("| Reaction | Delta E B3LYP-PCM | Delta G 25 C | Delta G 121 C | Delta E range, 5 functionals (gas) |")
        L.append("|---|---|---|---|---|")
        rx = [("Ch1: Fe(II)-H2O2 -> Fe(III)-OH + .OH", ["B_FeH2O2"], ["B_FeOH", "OH"]),
              ("Ch2: Fe(II)-H2O2 -> Fe(IV)=O + H2O", ["B_FeH2O2"], ["B_ferryl", "H2O"]),
              ("Rebound: Fe(III)-OH + .OH -> Fe(IV)=O + H2O", ["B_FeOH", "OH"], ["B_ferryl", "H2O"])]
        for lab, l_, r_ in rx:
            e, _ = reaction(out, sp, l_, r_, "B3LYP|pcm")
            g1, ok1 = reaction(out, sp, l_, r_, "B3LYP|pcm", T_ROOM)
            g2, ok2 = reaction(out, sp, l_, r_, "B3LYP|pcm", T_RETORT)
            rng = [reaction(out, sp, l_, r_, f"{f}|gas")[0] for f in F]
            rng = [v for v in rng if v is not None]
            rs = f"{min(rng):.1f} to {max(rng):.1f}" if rng else "-"
            L.append(f"| {lab} | {fmt(e)} | {fmt(g1) if ok1 else '-'} | {fmt(g2) if ok2 else '-'} | {rs} |")
            csv_rows.append({"table": "fenton", "system": lab, "dE_B3LYP_pcm": e, "dG_121": g2 if ok2 else ""})
        L.append("\nRelaxed scans (B3LYP, gas, energies relative to the first scan point; a maximum at the last "
                 "point means no barrier found inside the range):\n")
        L.append("| Scan | 2S | coordinate | points | max at d (A) | E(max) - E(first) | E(last) - E(first) | spin Fe / O-fragment at max |")
        L.append("|---|---|---|---|---|---|---|---|")
        for m in cfg["fenton_spins"]:
            for sc in ("B1", "B2"):
                r = read_result(out, f"scan{sc}:{m}")
                if not r or r.get("status") != "ok":
                    L.append(f"| {sc} | {m} | | not done | | | | |")
                    continue
                pk = r["points"][r["imax"]]
                L.append(f"| {sc} | {m} | {r['meta']['coordinate']} | {len(r['points'])} | {pk['d']:.2f}"
                         f"{'' if r['interior_max'] else ' (edge)'} | {r['dE_max_from_first']:.1f} | "
                         f"{r['dE_end_from_first']:.1f} | {pk['spin_groups'].get('Fe', 0):+.2f} |")
    # ---------- Part C
    if "C" in cfg["parts"]:
        L.append("\n## 4. Part C: H-atom abstraction, taurine vs lysine model\n")
        L.append("Reaction energies RH + X. -> R. + XH at B3LYP-PCM (range over the 5 functionals, PCM). "
                 "Scan barrier = highest point of the relaxed X...H scan minus separated reactants (electronic, "
                 "B3LYP-PCM at the opt level; an upper-bound-style estimate). TS columns: verified TS only "
                 "(one imaginary mode, >= 50% on C/H/X, |nu| >= 300 cm-1); Delta G barrier vs separated reactants "
                 "at 121 C, 1 M; k = (kT/h) exp(-Delta G/RT) in M-1 s-1.\n")
        L.append("| Substrate | site | radical | Delta E rxn | range (5 fn) | Delta G rxn 121 C | scan barrier (E) | "
                 "TS: nu (cm-1) | Delta G barrier 121 C | k(121 C) | TS range (5 fn, Delta E) |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|")
        kT_h = KB * T_RETORT / H_PLANCK
        for sub, (q, sites, lab) in SUBSTRATES.items():
            if sub not in cfg["substrates"]:
                continue
            for site in sites:
                for rad in cfg["radicals"]:
                    rq, rs2, prod, rlab = RADICALS[rad]
                    radsp = "B_ferryl" if rad == "ferryl" else rad
                    lhs, rhs = [sub, radsp], [f"{sub}_{site}rad", prod]
                    e, _ = reaction(out, sp, lhs, rhs, "B3LYP|pcm")
                    rng = [reaction(out, sp, lhs, rhs, f"{f}|pcm")[0] for f in F]
                    rng = [v for v in rng if v is not None]
                    rs = f"{min(rng):.1f} to {max(rng):.1f}" if rng else "-"
                    g, okg = reaction(out, sp, lhs, rhs, "B3LYP|pcm", T_RETORT)
                    m_scan = 4 if rad == "ferryl" else rs2
                    scan = read_result(out, f"scanC:{sub}:{site}:{rad}:{m_scan}")
                    sb = None
                    if scan and scan.get("status") == "ok":
                        er, _, _ = species_G(out, sp, sub, "opt")
                        ex, _, _ = species_G(out, sp, radsp, "opt")
                        if er is not None and ex is not None and radsp != "B_ferryl":
                            sb = scan["points"][scan["imax"]]["E"] * HARTREE2KCAL - er - ex
                        elif scan:
                            sb = scan["dE_max_from_first"]
                        sbs = fmt(sb) + ("" if scan["interior_max"] else " (edge)") + (" *" if radsp == "B_ferryl" else "")
                    else:
                        sbs = "-"
                    ts = read_result(out, f"ts:{sub}:{site}:{rad}:{m_scan}")
                    nu, dGb, kk, tsr = "-", "-", "-", "-"
                    if ts and ts.get("status") == "ok":
                        nu = f"{ts['nu_imag']:.0f}" + ("" if ts["verified"] else " (NOT verified)")
                        gr, _, okr = species_G(out, sp, sub, "opt", T_RETORT)
                        gx, _, okx = species_G(out, sp, radsp, "opt", T_RETORT)
                        if ts["verified"] and okr and okx:
                            gts = ts["E"] * HARTREE2KCAL + ts["thermo"][str(T_RETORT)]["G_corr"]
                            dg = gts - gr - gx
                            dGb = fmt(dg)
                            kk = f"{kT_h * math.exp(-dg / (R_KCAL * T_RETORT)):.2e}"   # 1 M standard state -> M-1 s-1
                        tsp = read_result(out, f"tssp:{sub}:{site}:{rad}:{m_scan}")
                        if tsp and tsp.get("status") == "ok":
                            vals = []
                            for f in F:
                                k_ = f"{f}|pcm"
                                er_ = best_states(out, sp[sub], k_)
                                ex_ = best_states(out, sp[radsp], k_)
                                if k_ in tsp["sp"] and er_ and ex_:
                                    vals.append((tsp["sp"][k_]["E"] - min(er_.values()) - min(ex_.values())) * HARTREE2KCAL)
                            if vals:
                                tsr = f"{min(vals):.1f} to {max(vals):.1f}"
                    L.append(f"| {lab} | C-{site[1]} | {rlab} | {fmt(e)} | {rs} | {fmt(g) if okg else '-'} | {sbs} | "
                             f"{nu} | {dGb} | {kk} | {tsr} |")
                    csv_rows.append({"table": "abstraction", "system": f"{sub}:{site}:{rad}", "dE_rxn": e,
                                     "dG_rxn_121": g if okg else "", "scan_barrier": sb, "nu_imag": nu,
                                     "dG_barrier_121": dGb, "k_121": kk})
        L.append("\n\\* ferryl scans: barrier relative to the first scan point (gas-optimised ferryl vs PCM complex "
                 "are not mixed). Ferryl reaction energies use the PCM single points of the gas-optimised iron species.\n")
    # ---------- flags / status
    L.append("\n## 5. Flags for the correlated / quantum step\n")
    L += [f"- {f}" for f in flags] or ["- none yet"]
    L.append("\n## 6. Job status\n")
    stat = {}
    fails = []
    for j in build_jobs(cfg):
        r = read_result(out, j["id"])
        st = r["status"] if r else "todo"
        stat[st] = stat.get(st, 0) + 1
        if st == "failed":
            fails.append(f"- `{j['id']}`: {r.get('error', '')[:200]}")
        if r and r.get("status") == "ok" and j["kind"] == "opt" and not r.get("converged_opt"):
            fails.append(f"- `{j['id']}`: geometry optimisation hit the step limit (result kept, treat as soft)")
    L.append(", ".join(f"{k}: {v}" for k, v in sorted(stat.items())))
    if fails:
        L.append("\nProblems:\n")
        L += fails
    L.append("\n## Honest limits\n- Gas-phase iron clusters with a few waters (PCM single points only); no food matrix.\n"
             "- One sugar model (glyceraldehyde enediolate, O1/O2 chelate, O2 trans to the alkoxide O).\n"
             "- Scan barriers are along one chosen coordinate; only verified TSs give rate constants.\n"
             "- Radical concentrations in the can are unknown: barriers rank pathways; the rate model needs "
             "concentrations, and a lab measurement remains the decisive anchor.\n")
    path = os.path.join(out, "summary.md")
    with open(path + ".tmp", "w") as f:
        f.write("\n".join(L) + "\n")
    os.replace(path + ".tmp", path)
    if csv_rows:
        keys = sorted({k for r in csv_rows for k in r})
        with open(os.path.join(out, "results.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(csv_rows)
    if not quiet:
        print(f"summary: {path}")
    return path


# ============================================================================================
# Benchmark, self-test
# ============================================================================================
def benchmark(cfg, out):
    os.environ.setdefault("OMP_NUM_THREADS", str(cfg["threads"]))
    from pyscf import lib
    lib.num_threads(cfg["threads"])
    CFG_MEM[0] = cfg["mem_mb"]
    sp = species_table(cfg)
    s = sp["A_FeEndO2"]
    syms, xyz = s.builder()
    log = os.path.join(out, "benchmark.log")
    mol = make_mol(syms, xyz, s.charge, 6, cfg["basis"], log)
    t0 = time.time()
    mf = run_scf(make_mf(mol, "B3LYP", "gas", cfg))
    mf.nuc_grad_method().kernel()
    t = time.time() - t0
    nb = mol.nao_nr()
    write_json(os.path.join(out, "benchmark.json"), {"t_grad_s": t / 2.0, "nbf": nb, "threads": cfg["threads"],
                                                      "note": "first SCF from scratch counted as 2 gradient-equivalents"})
    print(f"benchmark: SCF+gradient on {s.name} (nbf {nb}, {cfg['threads']} threads): {t:.0f} s")


def self_test():
    import unittest

    class T(unittest.TestCase):
        def setUp(self):
            a = parse_args(["--parts", "A,B,C"])
            self.cfg = default_cfg(a)
            self.cfg["max_hours"], self.cfg["poll_s"] = 1, 0.05

        def test_species_geometries(self):
            for s in species_table(self.cfg).values():
                syms, xyz = s.builder()
                self.assertGreater(min_interfragment_distance(syms, xyz), 1.45, s.name)
                nel = sum(ZNUC[x] for x in syms) - s.charge
                for m in s.spins:
                    self.assertEqual(nel % 2, m % 2, f"{s.name} 2S={m} parity")
                if "Fe" in syms:
                    fe = syms.index("Fe")
                    d = sorted(np.linalg.norm(xyz - xyz[fe], axis=1))[1:7]
                    self.assertTrue(all(1.5 < v < 2.4 for v in d), f"{s.name} Fe-L {d}")
                g = auto_groups(syms, xyz)
                if s.name in ("A_FeO2", "A_FeEndO2"):
                    self.assertEqual(len(g["O2"]), 2)
                if s.name == "B_FeH2O2":
                    self.assertEqual(len(g["H2O2"]), 4)
                if s.name.startswith("A_FeEnd"):
                    self.assertIn("organic", g)
                    self.assertEqual(len(g["organic"]), 11)

        def test_enediolate_chelate(self):
            syms, xyz = species_table(self.cfg)["A_FeEndO2"].builder()
            fe = syms.index("Fe")
            self.assertAlmostEqual(np.linalg.norm(xyz[fe] - xyz[1]), 2.0, places=2)   # O1
            self.assertAlmostEqual(np.linalg.norm(xyz[fe] - xyz[4]), 2.0, places=2)   # O2
            h = 8   # H on O2, must point away from Fe
            self.assertGreater(np.linalg.norm(xyz[fe] - xyz[h]), 2.4)

        def test_abstraction_complexes(self):
            fer = species_table(self.cfg)["B_ferryl"].builder()
            for sub, (q, sites, _) in SUBSTRATES.items():
                for site in sites:
                    for rad in RADICALS:
                        rg = fer if rad == "ferryl" else None
                        syms, xyz, idx = build_abstraction_complex(sub, rad, site, 2.0, rad_geom=rg)
                        self.assertAlmostEqual(np.linalg.norm(xyz[idx["H"]] - xyz[idx["X"]]), 2.0, places=3)
                        v1, v2 = xyz[idx["C"]] - xyz[idx["H"]], xyz[idx["X"]] - xyz[idx["H"]]
                        ang = math.degrees(math.acos(np.clip(np.dot(unit(v1), unit(v2)), -1, 1)))
                        self.assertGreater(ang, 175)
                        d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2) + np.eye(len(syms)) * 9
                        ns = len(geom(sub)[0])
                        cross = d[:ns, ns:].copy()
                        cross[idx["H"], idx["X"] - ns] = 9
                        self.assertGreater(cross.min(), 1.6, f"{sub} {site} {rad}")
                        nel = sum(ZNUC[x] for x in syms) - (q + RADICALS[rad][0])
                        self.assertEqual(nel % 2, (4 if rad == "ferryl" else 1) % 2)

        def test_site_atoms(self):
            s, x = geom("taurine_anion")
            self.assertEqual(site_atoms(s, x, "CN")[0], 1)
            self.assertEqual(site_atoms(s, x, "CS")[0], 2)
            s, x = geom("butylamine")
            self.assertEqual(site_atoms(s, x, "CN")[0], 3)

        def test_qrrho_limits(self):
            s, x = geom("H2O")
            th = thermo_qrrho(s, x, [1600.0, 3700.0, 3800.0], T_ROOM, 1, sigma=2, nu0=0.0, std_state="1atm")
            # translational S of water at 298.15 K, 1 atm = 34.6 cal/mol/K (textbook)
            S_t = R_KCAL * (math.log((2 * math.pi * 18.0106 * AMU * KB * T_ROOM / H_PLANCK ** 2) ** 1.5 *
                                     KB * T_ROOM / 101325) + 2.5) * 1000
            self.assertAlmostEqual(S_t, 34.6, delta=0.1)
            self.assertAlmostEqual(th["ZPE"], 0.5 * 9100 * 2.859144e-3, places=2)
            lo = thermo_qrrho(s, x, [20.0, 3700.0, 3800.0], T_ROOM, 1, sigma=2)
            ha = thermo_qrrho(s, x, [20.0, 3700.0, 3800.0], T_ROOM, 1, sigma=2, nu0=0.0)
            self.assertLess(lo["S"], ha["S"])   # qRRHO damps the spurious low-mode entropy
            conv = (thermo_qrrho(s, x, [3700.0], T_RETORT, 1)["G_corr"] -
                    thermo_qrrho(s, x, [3700.0], T_RETORT, 1, std_state="1atm")["G_corr"])
            self.assertAlmostEqual(conv, R_KCAL * T_RETORT * math.log(0.082057366 * T_RETORT), places=6)

        def test_jobs_dag(self):
            jobs = build_jobs(self.cfg)
            ids = [j["id"] for j in jobs]
            self.assertEqual(len(ids), len(set(ids)))
            for must in ("opt:A_FeEndO2:2", "scanB1:4", "scanB2:4", "scanC:taurine_zw:CS:ferryl:4",
                         "ts:taurine_anion:CN:OH:1", "freq:B_FeH2O2"):
                self.assertIn(must, ids)
            self.assertNotIn("ts:taurine_anion:CN:ferryl:4", ids)
            c = dict(self.cfg, parts=["C"])
            ids_c = {j["id"] for j in build_jobs(c)}
            self.assertIn("opt:B_ferryl:4", ids_c)          # C pulls in the ferryl it needs
            self.assertNotIn("opt:A_FeEndO2:2", ids_c)
            o = dict(self.cfg, only=r"^scanB2")
            ids_o = {j["id"] for j in build_jobs(o)}
            self.assertEqual(ids_o, {"scanB2:4", "scanB1:4", "opt:B_FeH2O2:4"})

        def test_orchestrator_resume_and_shutdown(self):
            out = tempfile.mkdtemp()
            cfg = dict(self.cfg, only=r"^scanB2", out=out, workers=2, shutdown_cmd=["true"])
            write_json(os.path.join(out, "config.json"), cfg)
            # fake worker: patch RUNNERS via env-free approach -> pre-write results for two jobs
            for jid in ("opt:B_FeH2O2:4", "scanB1:4", "scanB2:4"):
                jd = job_dir(out, jid)
                os.makedirs(jd)
                write_json(os.path.join(jd, "result.json"), {"status": "ok", "job": jid})
            msgs = []
            st = orchestrate_testable(cfg, out, msgs)
            self.assertTrue(all(v == "ok" for v in st.values()))
            self.assertTrue(any("Shutting down" in m for m in msgs))
            # a failed dependency leads to skipped dependents and still shuts down
            write_json(os.path.join(job_dir(out, "opt:B_FeH2O2:4"), "result.json"), {"status": "failed"})
            os.remove(os.path.join(job_dir(out, "scanB1:4"), "result.json"))
            os.remove(os.path.join(job_dir(out, "scanB2:4"), "result.json"))
            cfg["max_hours"] = 0.0005
            st = orchestrate_testable(cfg, out, msgs, no_launch=True)
            self.assertEqual(st["scanB2:4"], "skipped")
            shutil.rmtree(out)

        def test_dry_run_estimate(self):
            jobs = build_jobs(self.cfg)
            rows, tot, _ = estimate(self.cfg, jobs, tempfile.mkdtemp())
            self.assertEqual(len(rows), len(jobs))
            self.assertGreater(tot, 1.0)

    suite = unittest.TestLoader().loadTestsFromTestCase(T)
    r = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if r.wasSuccessful() else 1


def orchestrate_testable(cfg, out, msgs, no_launch=False):
    """Orchestrator logic with pre-written results (no workers launched); used by the self-test."""
    jobs = build_jobs(cfg)
    state = {}
    for j in jobs:
        r = read_result(out, j["id"])
        state[j["id"]] = r["status"] if r and r["status"] in ("ok", "na") else ("failed" if r else "todo")
    changed = True
    while changed:
        changed = False
        for j in jobs:
            if state[j["id"]] == "todo" and any(state[d] in ("failed", "skipped") for d in j["deps"]):
                state[j["id"]] = "skipped"
                changed = True
    do_shutdown(cfg, "test", msgs.append)
    return state


# ============================================================================================
# CLI
# ============================================================================================
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="LaboratorioLeo Step 3c stage-1 DFT survey",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("Usage")[1])
    p.add_argument("--out", default="step3c", help="output directory (resumable)")
    p.add_argument("--parts", default="A,B,C")
    p.add_argument("--functionals", default=",".join(ALL_FUNC))
    p.add_argument("--basis", default="def2-SVP")
    p.add_argument("--radicals", default="OH,HO2,O2m,ferryl")
    p.add_argument("--substrates", default=",".join(SUBSTRATES))
    p.add_argument("--fenton-spins", default="4", help="2S values for the Fenton scans (reactant is quintet, 2S=4)")
    p.add_argument("--ferryl-triplet", action="store_true", help="also scan ferryl abstraction on the triplet surface")
    p.add_argument("--ts", choices=["none", "C", "all"], default="C",
                   help="TS search + frequency check: C = small radicals in part C (default), all = incl. ferryl")
    p.add_argument("--no-fe-freq", action="store_true", help="skip iron-cluster frequencies (saves ~25%% VM time)")
    p.add_argument("--no-stability", action="store_true")
    p.add_argument("--seed", action="append", help="start geometry: NAME=file.xyz or NAME:2S=file.xyz "
                                                    "(e.g. A_FeO2:2=fe_spin/feO2_2S2.xyz)")
    p.add_argument("--only", help="regex on job ids (dependencies are added automatically)")
    p.add_argument("--workers", type=int)
    p.add_argument("--threads", type=int)
    p.add_argument("--max-hours", type=float, default=48.0, help="hard wall-time cap; then stop and shut down")
    p.add_argument("--no-shutdown", action="store_true")
    p.add_argument("--shutdown-delay-min", type=int, default=2)
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--benchmark", action="store_true")
    p.add_argument("--summarize", action="store_true")
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--smoke", action="store_true", help="tiny STO-3G run of every code path (minutes)")
    p.add_argument("--worker", help=argparse.SUPPRESS)
    return p.parse_args(argv)


def main():
    a = parse_args()
    if a.worker:
        sys.exit(worker_main(a.worker, a.out))
    if a.self_test:
        sys.exit(self_test())
    out = os.path.abspath(a.out)
    cfg_path = os.path.join(out, "config.json")
    cfg = default_cfg(a)
    cfg["max_hours"], cfg["poll_s"] = a.max_hours, 10
    cfg["shutdown_cmd"] = None if (a.no_shutdown or a.smoke) else ["sudo", "shutdown", "-h", f"+{a.shutdown_delay_min}"]
    if a.summarize:
        cfg = json.load(open(cfg_path))
        cfg["out"] = out
        write_summary(cfg, out)
        return
    os.makedirs(out, exist_ok=True)
    if os.path.exists(cfg_path):
        old = json.load(open(cfg_path))
        if cfg_hash(old) != cfg_hash(cfg) and not a.dry_run:
            print("ERROR: settings differ from the existing run in this --out directory "
                  "(would mix incompatible results). Use the same options, or a new --out.\n"
                  f"  existing: {json.dumps({k: old[k] for k in old if old[k] != cfg.get(k)}, default=str)[:600]}")
            sys.exit(2)
    cfg["out"] = out
    jobs = build_jobs(cfg)
    if a.dry_run or a.benchmark:
        if a.benchmark:
            benchmark(cfg, out)
        rows, tot, bench = estimate(cfg, jobs, out)
        sp = species_table(cfg)
        print(f"Step 3c stage 1 survey {VERSION}. Output dir: {out}")
        print(f"Parts {cfg['parts']}; functionals {cfg['functionals']}; basis {cfg['basis']}; "
              f"{cfg['workers']} workers x {cfg['threads']} threads.")
        print(f"\nSpecies ({len(species_parts(cfg))}):")
        for s in species_parts(cfg).values():
            syms = s.builder()[0]
            print(f"  {s.name:24s} {s.label:46s} q={s.charge:+d} 2S={s.spins} atoms={len(syms)} "
                  f"nbf~{nbf_of(syms)} opt:{s.opt_solvent}")
        print(f"\n{len(jobs)} jobs:")
        done = 0
        for (jid, nb, ge, t), j in zip(rows, jobs):
            r = read_result(out, jid)
            flag = r["status"] if r else ""
            done += bool(r and r["status"] in ("ok", "na"))
            print(f"  {jid:42s} deps={len(j['deps'])} nbf~{nb:4d} est {t:6.2f} h  {flag}")
        wall = tot / cfg["workers"]
        print(f"\nEstimated total {tot:.0f} worker-hours -> ~{wall:.0f} h wall with {cfg['workers']} workers "
              f"(~${wall * 2.33:.0f} at $2.33/h, n2-standard-48). {'Calibrated by --benchmark.' if bench else 'ROUGH: run --benchmark (5-10 min) to calibrate.'}")
        print(f"Already finished in this directory: {done}/{len(jobs)}.  Dry run only: nothing computed, no shutdown.")
        _ = sp
        return
    write_json(cfg_path, cfg)
    orchestrate(cfg, out)


if __name__ == "__main__":
    main()
