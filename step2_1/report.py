"""
LaboratorioLeo Step 2.1 - summary table of barriers and rates.

python report.py [--quick]

For each route, compares no metal vs Cu(II) vs Fe(III):
  dG‡   free-energy barrier (kcal/mol) at 25 C and 121 C
  k     rate constant (per second) at 121 C, from transition-state theory
  t1/2  half-life at 121 C  (ln2 / k)
  speed-up from the metal at 121 C  (k_metal / k_none)
Also flags anything that needs a human look before the numbers are trusted.
"""
import glob
import json
import math
import os
import sys

quick = "--quick" in sys.argv
suffix = "_quick" if quick else ""
ROUTES = {"A2": "Enolisation (phosphate removes C2-H proton)",
          "B2": "MGO route (OH leaves, helped by phosphate)",
          "C": "Glyoxal route (retro-aldol C2-C3 split)"}
METALS = [("none", "no metal"), ("Cu", "Cu(II)"), ("Fe3", "Fe(III)")]


def fmt_t(k):
    if not k or k <= 0:
        return "-"
    t = math.log(2) / k
    for unit, s in (("yr", 3.15e7), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1)):
        if t >= s:
            return f"{t / s:.3g} {unit}"
    return f"{t:.2g} s"


res = {}
for f in glob.glob(f"results/*{suffix}.json"):
    if not quick and f.endswith("_quick.json"):
        continue
    d = json.load(open(f))
    if "G" in d:
        res[d["name"]] = d

print("LaboratorioLeo Step 2.1 - how fast does the primed sugar break apart?")
print("B3LYP/def2-SVP, IEF-PCM water; quasi-RRHO free energies; transition-state theory\n")
flags = []
for r, title in ROUTES.items():
    print(f"Route {r}: {title}")
    print(f"  {'':9s} {'dG‡ 25C':>8s} {'dG‡ 121C':>9s} {'dG rxn 121C':>12s} {'k 121C (/s)':>12s} "
          f"{'t1/2 121C':>10s} {'vs none':>8s}  TS check")
    k0 = res.get(f"{r}_none", {}).get("G", {}).get("394.15", {}).get("k_per_s")
    for m, label in METALS:
        d = res.get(f"{r}_{m}")
        if not d:
            print(f"  {label:9s} (not finished)")
            continue
        g25, g121 = d["G"]["298.15"], d["G"]["394.15"]
        k = g121["k_per_s"]
        rel = f"{k / k0:.1e}x" if (k0 and m != "none") else ""
        chk = d["ts_status"]
        if d["ts_n_imag"] == 1:
            chk += f" ({d['ts_imag_cm'][0]:.0f}i cm-1, {100 * (d['ts_mode_on_driven_atoms'] or 0):.0f}% on reacting atoms)"
        print(f"  {label:9s} {g25['dG_dagger_kcal']:8.1f} {g121['dG_dagger_kcal']:9.1f} "
              f"{g121['dG_rxn_kcal']:12.1f} {k:12.2e} {fmt_t(k):>10s} {rel:>8s}  {chk}")
        if not d["ts_status"].startswith("verified"):
            flags.append(f"{d['name']}: TS not verified; scan barrier {d['scan_barrier_kcal']:+.1f} kcal/mol (electronic) is the fallback estimate")
        if d.get("reactant_drift_toward_product", 0) > 0.4:
            flags.append(f"{d['name']}: the reaction partly happened while optimising the reactant "
                         f"({100 * d['reactant_drift_toward_product']:.0f}% of the way) - step may be nearly barrierless here")
        if d.get("scf_unconverged"):
            flags.append(f"{d['name']}: SCF did not converge at {d['scf_unconverged']} even with the fallback solver")
        if not d.get("reactant_converged", True):
            flags.append(f"{d['name']}: reactant optimisation did not converge")
        if d["R_n_imag"] or d["P_n_imag"]:
            flags.append(f"{d['name']}: reactant/product has {d['R_n_imag']}/{d['P_n_imag']} imaginary modes (not a true minimum)")
        ms = d["metal_spin"]
        if ms.get("R") is not None:
            # unpaired electrons expected on the metal: Cu(II) ~0.5-1, high-spin Fe(III) ~4-5
            lo = 0.4 if m == "Cu" else 4.0
            low = {k2: v for k2, v in ms.items() if v is not None and v < lo}
            if low:
                flags.append(f"{d['name']}: spin on metal drops below {lo} "
                             f"({', '.join(f'{k2}={v:.2f}' for k2, v in ms.items() if v is not None)}) - "
                             f"electron may have moved from sugar to metal (the oxidation step)")
            ideal = 0.75 if m == "Cu" else 8.75
            bad = {k2: v for k2, v in d["S2"].items() if abs(v - ideal) > 0.1 * ideal + 0.05}
            if bad:
                flags.append(f"{d['name']}: spin contamination <S2> "
                             f"({', '.join(f'{k2}={v:.2f}' for k2, v in d['S2'].items())}; ideal {ideal}) - "
                             f"electronic state uncertain, treat energies with caution")
        if g121["dG_rxn_kcal"] > g121["dG_dagger_kcal"] - 1:
            flags.append(f"{d['name']}: product is not below the TS by >1 kcal/mol - check P.xyz")
    print()

print("How to read this")
print("  Lower dG‡ = faster. Every 1.4 kcal/mol lower at 25 C (1.8 at 121 C) is ~10x faster.")
print("  'vs none' = how many times faster the metal makes that step at retort temperature.")
print("  A retort hold is ~45-90 min: steps with t1/2 well under that run to completion;")
print("  t1/2 of days or more barely happen during processing.")
print("  Uncertainty: about +/-3 kcal/mol (~50x in k), more for the charged iron complexes.\n")
print("Benchmarks to compare (claude/maillard-step2-benchmarks.md): A6 Ea ~100-130 kJ/mol")
print("for fragment formation; A4 metals raise glyoxal 1.3-1.5x at 121 C.\n")
if flags:
    print("Needs a look before using the numbers:")
    for f in flags:
        print("  - " + f)
else:
    print("No flags: all transition states verified.")
