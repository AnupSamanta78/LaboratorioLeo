#!/usr/bin/env python3
"""
step4_rate_model.py: LaboratorioLeo Step 4 (v0). How much taurine does the retort destroy through the
metal-sugar-carbonyl (glyoxal/methylglyoxal) route, and which process levers move it most?

Approach: calibrated competitive-capture model.
  1. Lysine anchor (measured): the share of lysine converted to dicarbonyl adducts (CML + CEL) in canned
     pet foods, from measured CML (van Rooijen et al. 2014, J Agric Food Chem: canned foods average 37 mg CML
     per kg dry matter) plus an assumed CEL/CML ratio, divided by typical lysine content.
  2. Taurine/lysine per-molecule ratio R (computed, LaboratorioLeo Step 2.2): ~7.5 (reactive-amine
     fraction 0.21 vs 0.028 at 121 C, pH 6.6), taurine's follow-up steps equal or faster.
  3. Taurine share lost f_T = 1 - exp(-R * f_K)   (linear for small f_K; cannot exceed 100%).
  4. Levers scale dicarbonyl formation (and, for pH, amine capture) by multipliers:
       time-temperature profile at equal lethality F0 (z = 10 C; Maillard Ea 97-125 kJ/mol, benchmark A6),
       pH, reducing sugar, trace metals/chelation (benchmark A4).
Monte Carlo over the uncertain inputs gives medians and 90% intervals.

Scope: food-side, in-can loss through free GO/MGO only. NOT included: a direct sugar (Amadori-type) route
for taurine (not computed; bounded separately below), leaching, oxidants (Step 3c: minor, non-selective),
and dog-side losses (gut microbial degradation, the main documented effect of canned diets in cats).
"""
import json
import math
import sys

import numpy as np

RNG = np.random.default_rng(20261218)
N = 200_000
R_GAS = 8.314462618

MW = {"CML": 204.22, "CEL": 218.25, "Lys": 146.19, "FL": 308.33, "Taurine": 125.15}


def lognormal(median, p95_over_median, n):
    """Lognormal with given median and ratio p95/median (so 90% interval = median / f .. median * f)."""
    sigma = math.log(p95_over_median) / 1.645
    return median * np.exp(sigma * RNG.standard_normal(n))


# --------------------------------------------------------------------------------------------
# 1. inputs
# --------------------------------------------------------------------------------------------
inputs = {}
# measured CML in canned pet foods (mean of commercial cans; spread across products is large)
inputs["CML_mg_per_kgDM"] = lognormal(37.0, 2.5, N)
# CEL/CML ratio in heated foods (assumption: no canned-pet-food CEL value in hand)
inputs["CEL_over_CML"] = RNG.uniform(0.3, 1.0, N)
# protein and lysine content of wet dog food (dry-matter basis; typical meat-based recipes)
inputs["protein_frac_DM"] = RNG.uniform(0.35, 0.50, N)
inputs["lys_frac_protein"] = RNG.uniform(0.06, 0.08, N)
# fraction of measured CML+CEL that came from FREE dicarbonyls (rest: oxidation of Amadori products, a
# known major CML source). 1.0 makes the taurine estimate an upper bound for the free-dicarbonyl route.
inputs["free_dicarbonyl_share"] = RNG.uniform(0.3, 1.0, N)
# taurine/lysine per-molecule damaged-share ratio (Step 2.2): median 7.5; the 90% interval x/÷2.7 reflects
# +-0.3 pKa uncertainty on each amine (factor ~10^0.42) and the taurine pKa heat-shift proxy (glycine)
inputs["R"] = lognormal(7.5, 2.7, N)
# Fructoselysine (Amadori) in canned pet foods, for the separate sugar-route bound (van Rooijen 2014)
inputs["FL_mg_per_kgDM"] = lognormal(4534.0, 2.0, N)

lys_mmol = inputs["protein_frac_DM"] * inputs["lys_frac_protein"] * 1e6 / MW["Lys"]   # mmol/kg DM
cml_mmol = inputs["CML_mg_per_kgDM"] / MW["CML"]
cel_mmol = cml_mmol * inputs["CEL_over_CML"]                               # molar CEL/CML ratio
f_K = (cml_mmol + cel_mmol) / lys_mmol                                      # all CML+CEL
f_K_free = f_K * inputs["free_dicarbonyl_share"]                            # free GO/MGO part


def f_T_from(fk, R):
    return 1.0 - np.exp(-R * fk)


f_T_upper = f_T_from(f_K, inputs["R"])          # if all CML+CEL came from free dicarbonyls
f_T = f_T_from(f_K_free, inputs["R"])           # central estimate


# --------------------------------------------------------------------------------------------
# 2. levers (multipliers on the dicarbonyl-route damage)
# --------------------------------------------------------------------------------------------
def equal_F0_maillard_ratio(dT, Ea, T_ref=394.15, z=10.0):
    """Hold at T_ref+dT for the time that gives the same lethality F0 as a hold at T_ref.
    Returns Maillard extent (Arrhenius, activation energy Ea, J/mol) relative to the T_ref hold."""
    time_ratio = 10.0 ** (-dT / z)
    rate_ratio = math.exp(-Ea / R_GAS * (1.0 / (T_ref + dT) - 1.0 / T_ref))
    return time_ratio * rate_ratio


Ea = RNG.uniform(97e3, 125e3, N)
levers = {}
# HTST: +10 C at equal F0 (theoretical, uniform heating; in practice limited by heat penetration to the can centre)
levers["Time-temperature: +10 C hold at equal F0 (HTST)"] = np.array(
    [equal_F0_maillard_ratio(10.0, e) for e in Ea[:2000]])
# pH -0.3: amine capture x0.5 for both nutrients (neutral fraction scales 10^dpH below the pKa);
# dicarbonyl formation also slower (base-catalysed enolisation): extra factor 0.7-1.0 (assumption)
levers["pH lowered by 0.3 units"] = 10 ** (-0.3) * RNG.uniform(0.7, 1.0, N)
# reducing sugar halved (first-order dependence of fragmentation on sugar)
levers["Reducing sugar halved"] = RNG.uniform(0.45, 0.6, N)
# chelation: benchmark A4, ~10x trace metals raised glyoxal 1.3-1.5x at 121 C/45 min; removing the metal
# contribution at normal-to-high pet-food mineral levels: 3-35% reduction (low confidence)
levers["Chelate copper and iron (e.g. chelated minerals)"] = 1.0 - RNG.uniform(0.03, 0.35, N)


def stats(x):
    return {"median": float(np.median(x)), "p5": float(np.percentile(x, 5)), "p95": float(np.percentile(x, 95))}


out = {"f_K_CML_CEL": stats(f_K), "f_K_free_dicarbonyl": stats(f_K_free),
       "taurine_loss_dicarbonyl_route": stats(f_T), "taurine_loss_upper_bound": stats(f_T_upper), "levers": {}}
for name, m in levers.items():
    out["levers"][name] = {"multiplier": stats(m), "reduction_pct": stats(100 * (1 - m))}
combo = (levers["pH lowered by 0.3 units"][:2000] * levers["Reducing sugar halved"][:2000] *
         levers["Chelate copper and iron (e.g. chelated minerals)"][:2000] *
         levers["Time-temperature: +10 C hold at equal F0 (HTST)"])
out["levers"]["All four combined"] = {"multiplier": stats(combo), "reduction_pct": stats(100 * (1 - combo))}

# --------------------------------------------------------------------------------------------
# 3. separate bound: direct sugar (Amadori-type) route for taurine (NOT computed in Steps 1-3)
# --------------------------------------------------------------------------------------------
f_K_FL = (inputs["FL_mg_per_kgDM"] / MW["FL"]) / lys_mmol
# If taurine formed Amadori-type adducts with the same per-molecule advantage R as on the carbonyl route
sugar_bound = f_T_from(f_K_FL, inputs["R"])
out["lysine_as_fructoselysine"] = stats(f_K_FL)
out["taurine_sugar_route_if_like_lysine_xR"] = stats(sugar_bound)


# --------------------------------------------------------------------------------------------
# 4. report
# --------------------------------------------------------------------------------------------
def pct(s, nd=2):
    return f"{100 * s['median']:.{nd}f}% (90%: {100 * s['p5']:.{nd}f}-{100 * s['p95']:.{nd}f}%)"


lines = ["LaboratorioLeo Step 4 v0: in-can taurine loss through the metal-sugar-carbonyl route",
         f"Monte Carlo n = {N:,}", "",
         f"Lysine converted to CML+CEL (measured CML, assumed CEL/CML): {pct(out['f_K_CML_CEL'], 3)}",
         f"  of which from free GO/MGO (assumed 30-100%):            {pct(out['f_K_free_dicarbonyl'], 3)}",
         f"Taurine permanently damaged, GO/MGO route (central):     {pct(out['taurine_loss_dicarbonyl_route'])}",
         f"Taurine, upper bound (all CML+CEL from free GO/MGO):     {pct(out['taurine_loss_upper_bound'])}",
         "", "Levers (reduction of the GO/MGO-route damage, median and 90% interval):"]
for name, d in out["levers"].items():
    r = d["reduction_pct"]
    lines.append(f"  {name:52s} {r['median']:5.0f}%  ({r['p5']:.0f}-{r['p95']:.0f}%)")
lines += ["", "Separate, NOT computed: direct sugar (Amadori-type) route for taurine",
          f"  Lysine present as fructoselysine in canned foods (measured): {pct(out['lysine_as_fructoselysine'], 1)}",
          f"  Taurine IF it behaved like lysine with the same x{np.median(inputs['R']):.1f} advantage: "
          f"{pct(out['taurine_sugar_route_if_like_lysine_xR'], 0)}  <- a what-if bound, not a prediction"]
report = "\n".join(lines)
print(report)
json.dump(out, open("step4_results.json", "w"), indent=1)
open("step4_report.txt", "w").write(report + "\n")

if "--test" in sys.argv:
    # sanity checks
    assert abs(equal_F0_maillard_ratio(0.0, 110e3) - 1.0) < 1e-12
    r = equal_F0_maillard_ratio(10.0, 125e3)
    assert 0.2 < r < 0.3, r                                    # ~0.26 for Ea 125 kJ/mol
    assert abs(f_T_from(np.array([1e-4]), 7.5)[0] - 7.5e-4) < 1e-6
    m = 0.181 / 200.0                                          # 37 mg CML / 204 g/mol vs ~200 mmol lysine
    assert 0.0005 < m < 0.0013
    print("tests OK")
