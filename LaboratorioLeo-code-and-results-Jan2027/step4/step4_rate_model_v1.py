#!/usr/bin/env python3
"""
step4_rate_model_v1.py: LaboratorioLeo Step 4 (v1) and Step 5 (processing-condition optimisation).

What changed from v0: v0 modelled only the metal-sugar-carbonyl (glyoxal/methylglyoxal) route. Step 2.3
(20 Dec 2026) computed the direct sugar route (Schiff base -> Amadori rearrangement): the Amadori step is
rate-limiting for both amines, with verified transition states, dG_dagger(121 C) 22.7 (taurine) vs 21.9
(lysine) kcal/mol. v1 adds that route and optimises process levers against the total.

Model: calibrated competitive capture, one route at a time, routes combined as independent hazards.
  Route A (sugar, Amadori):    f_T,A = 1 - exp(-R_A * m_A * f_K,FL)
      f_K,FL  share of lysine present as fructoselysine in canned pet foods (measured, van Rooijen 2014)
      R_A     taurine/lysine per-molecule ratio = 7.5 (neutral-amine fraction, Step 2.2) x exp(-ddG/RT)
              ddG = +0.8 kcal/mol (Step 2.3, like-for-like) with method uncertainty sigma 1.0 kcal/mol
      m_A     lever multiplier on the taurine rate (1 = current practice)
  Route B (GO/MGO fragments):  f_T,B from v0 (calibrated to measured CML + assumed CEL)
  Total:  f_T = 1 - (1 - f_T,A)(1 - f_T,B)

Levers (multipliers on each route's taurine rate):
  time-temperature at equal lethality F0 (z = 10 C): Arrhenius with Ea (route A 80-125 kJ/mol, assumption
    spanning reported early-Maillard/Amadori values; route B 97-125 kJ/mol as v0)
  pH lowered by dpH: taurine neutral fraction recomputed from its 121 C value (0.21 at pH 6.6), times a
    0.8-1.0 factor for slower sugar ring-opening/enolisation (assumption); route B as v0
  reducing sugar cut by a fraction s: first order in sugar, (1 - s) x U(0.9, 1.1) for route A; route B as v0
  chelated minerals: route A x U(0.95, 1.0) (Amadori not metal-catalysed); route B as v0

Optimisation (Step 5): grid search over dT (0..+10 C), dpH (0..-0.5), sugar cut (0..70%), chelation
(on/off), minimising median total taurine loss; report the frontier with uncertainty. Constraints are the
food-safety lethality (held fixed by construction) and practical limits stated in the report.

Scope: food-side, in-can loss only. Not included: leaching, dog-side digestion/absorption, reversibility of
taurine Amadori products (an adduct may release taurine later), heat penetration in real cans.
"""
import json
import math
import sys

import numpy as np

RNG = np.random.default_rng(20261220)
N = 100_000
R_GAS = 8.314462618
RT_KCAL = 1.987204e-3 * 394.15
MW = {"CML": 204.22, "Lys": 146.19, "FL": 308.33}
F_NEUTRAL_TAU = 0.21                      # Step 2.2, 121 C, pH 6.6
F_NEUTRAL_LYS = 0.028


def lognormal(median, p95_over_median, n):
    sigma = math.log(p95_over_median) / 1.645
    return median * np.exp(sigma * RNG.standard_normal(n))


def neutral_mult(f0, dpH):
    """Neutral (reactive) amine fraction after shifting pH by dpH, relative to f0 at the reference pH."""
    k = (1 - f0) / f0                     # = 10^(pKa - pH)
    return (1 / (1 + k * 10 ** (-dpH))) / f0


def equal_F0_ratio(dT, Ea, T_ref=394.15, z=10.0):
    return 10.0 ** (-dT / z) * np.exp(-Ea / R_GAS * (1.0 / (T_ref + dT) - 1.0 / T_ref))


# ------------------------------------------------------------------ inputs
lys_mmol = RNG.uniform(0.35, 0.50, N) * RNG.uniform(0.06, 0.08, N) * 1e6 / MW["Lys"]   # mmol lysine / kg DM
f_K_FL = (lognormal(4534.0, 2.0, N) / MW["FL"]) / lys_mmol
cml = lognormal(37.0, 2.5, N) / MW["CML"]
f_K_GO = cml * (1 + RNG.uniform(0.3, 1.0, N)) / lys_mmol * RNG.uniform(0.3, 1.0, N)    # v0 central
R_neutral = lognormal(7.5, 2.7, N)
ddG = RNG.normal(0.8, 1.0, N)
R_A = R_neutral * np.exp(-ddG / RT_KCAL)
R_B = R_neutral
Ea_A = RNG.uniform(80e3, 125e3, N)
Ea_B = RNG.uniform(97e3, 125e3, N)
pH_extra_A = RNG.uniform(0.8, 1.0, N)
pH_extra_B = RNG.uniform(0.7, 1.0, N)
sugar_noise = RNG.uniform(0.9, 1.1, N)
sugar_B = RNG.uniform(0.45, 0.6, N)        # v0: halving sugar -> x0.45-0.6 on route B
chel_A = RNG.uniform(0.95, 1.0, N)
chel_B = 1.0 - RNG.uniform(0.03, 0.35, N)


def multipliers(dT=0.0, dpH=0.0, sugar_cut=0.0, chelate=False):
    mA = np.ones(N)
    mB = np.ones(N)
    if dT:
        mA = mA * equal_F0_ratio(dT, Ea_A)
        mB = mB * equal_F0_ratio(dT, Ea_B)
    if dpH:
        mA = mA * neutral_mult(F_NEUTRAL_TAU, dpH) * pH_extra_A ** (abs(dpH) / 0.3)
        mB = mB * neutral_mult(F_NEUTRAL_TAU, dpH) * pH_extra_B ** (abs(dpH) / 0.3)
    if sugar_cut:
        mA = mA * (1 - sugar_cut) * sugar_noise
        # route B: v0 calibrated 'halved' -> x0.45-0.6; scale log-linearly with the cut
        mB = mB * sugar_B ** (math.log(1 - sugar_cut) / math.log(0.5))
    if chelate:
        mA = mA * chel_A
        mB = mB * chel_B
    return mA, mB


def losses(mA, mB):
    fA = 1 - np.exp(-R_A * mA * f_K_FL)
    fB = 1 - np.exp(-R_B * mB * f_K_GO)
    return fA, fB, 1 - (1 - fA) * (1 - fB)


def st(x):
    return {"median": float(np.median(x)), "p5": float(np.percentile(x, 5)), "p95": float(np.percentile(x, 95))}


def pct(s, nd=1):
    return f"{100*s['median']:.{nd}f}% (90%: {100*s['p5']:.{nd}f}-{100*s['p95']:.{nd}f}%)"


# ------------------------------------------------------------------ baseline
fA0, fB0, fT0 = losses(*multipliers())
out = {"baseline": {"sugar_route": st(fA0), "fragment_route": st(fB0), "total": st(fT0),
                    "R_sugar": st(R_A), "lysine_as_FL": st(f_K_FL),
                    "P_sugar_route_dominant": float(np.mean(fA0 > fB0))}}

# ------------------------------------------------------------------ single levers
single = {
    "Time-temperature: +10 C at equal F0 (HTST)": dict(dT=10.0),
    "pH lowered by 0.3": dict(dpH=-0.3),
    "Reducing sugar halved": dict(sugar_cut=0.5),
    "Chelated copper and iron": dict(chelate=True),
}
out["levers"] = {}
for name, kw in single.items():
    _, _, fT = losses(*multipliers(**kw))
    red = 100 * (1 - fT / fT0)
    out["levers"][name] = {"total_loss": st(fT), "relative_reduction_pct": st(red)}

# ------------------------------------------------------------------ optimisation grid (Step 5)
grid = []
for dT in (0.0, 5.0, 10.0):
    for dpH in (0.0, -0.2, -0.3, -0.5):
        for s in (0.0, 0.3, 0.5, 0.7):
            for ch in (False, True):
                _, _, fT = losses(*multipliers(dT, dpH, s, ch))
                grid.append(dict(dT=dT, dpH=dpH, sugar_cut=s, chelate=ch, total=st(fT),
                                 reduction=st(100 * (1 - fT / fT0))))
grid.sort(key=lambda g: g["total"]["median"])
out["grid_best"] = grid[:5]
# a 'moderate' recipe that stays well inside practical limits
_, _, fTm = losses(*multipliers(5.0, -0.2, 0.3, True))
out["moderate_recipe"] = {"settings": "+5 C at equal F0, pH -0.2, reducing sugar -30%, chelated minerals",
                          "total": st(fTm), "reduction": st(100 * (1 - fTm / fT0))}

# ------------------------------------------------------------------ report
L = ["LaboratorioLeo Step 4 v1 + Step 5: in-can taurine loss and processing levers",
     f"Monte Carlo n = {N:,}; medians with 90% intervals", "",
     "BASELINE (current practice, calibrated to measured fructoselysine and CML in canned pet foods)",
     f"  Lysine present as fructoselysine (measured):        {pct(out['baseline']['lysine_as_FL'])}",
     f"  Taurine/lysine per-molecule ratio, sugar route:     {np.median(R_A):.1f} "
     f"(90%: {np.percentile(R_A,5):.1f}-{np.percentile(R_A,95):.1f})",
     f"  Taurine tied up, direct sugar route (Amadori):      {pct(out['baseline']['sugar_route'])}",
     f"  Taurine damaged, GO/MGO fragment route (v0):        {pct(out['baseline']['fragment_route'])}",
     f"  TOTAL in-can taurine loss:                          {pct(out['baseline']['total'])}",
     f"  Probability the sugar route is the larger one:      {100*out['baseline']['P_sugar_route_dominant']:.0f}%",
     "", "SINGLE LEVERS (relative reduction of total taurine loss)"]
for name, d in out["levers"].items():
    r = d["relative_reduction_pct"]
    L.append(f"  {name:44s} {r['median']:4.0f}%  ({r['p5']:.0f}-{r['p95']:.0f}%)   total -> {100*d['total_loss']['median']:.1f}%")
L += ["", "OPTIMISATION (grid: dT 0/5/10 C at equal F0, pH 0/-0.2/-0.3/-0.5, sugar cut 0-70%, chelation)",
      "  Best five settings:"]
for g in out["grid_best"]:
    L.append(f"   dT +{g['dT']:.0f} C, pH {g['dpH']:+.1f}, sugar -{100*g['sugar_cut']:.0f}%, "
             f"chelation {'on ' if g['chelate'] else 'off'} -> total {pct(g['total'])}; "
             f"reduction {g['reduction']['median']:.0f}% ({g['reduction']['p5']:.0f}-{g['reduction']['p95']:.0f}%)")
m = out["moderate_recipe"]
L += [f"  Moderate recipe ({m['settings']}):",
      f"   total {pct(m['total'])}; reduction {m['reduction']['median']:.0f}% "
      f"({m['reduction']['p5']:.0f}-{m['reduction']['p95']:.0f}%)",
      "", "Practical limits (not modelled): HTST is limited by heat penetration to the can centre (works best",
      "for thin profiles, pouches, or agitated retorts); pH must stay well above 4.6 (low-acid canning rules",
      "unchanged) and within palatability; reducing sugar comes mostly from starch/vegetable ingredients and",
      "affects texture and colour. Absolute losses are uncertain by a factor of ~10; relative reductions are",
      "robust because the same uncertain inputs appear in baseline and lever scenarios."]
report = "\n".join(L)
print(report)
json.dump(out, open("step4_v1_results.json", "w"), indent=1)
open("step4_v1_report.txt", "w").write(report + "\n")

if "--test" in sys.argv:
    assert abs(neutral_mult(0.21, 0.0) - 1) < 1e-12
    assert 0.5 < neutral_mult(0.21, -0.3) < 0.6          # ~0.56
    assert abs(float(equal_F0_ratio(0.0, 1e5)) - 1) < 1e-12
    print("tests OK")
