# Step 4 rate model v1 + Step 5 optimisation: results (20 Dec 2026)

**Script:** `step4_rate_model_v1.py` (workspace; Monte Carlo n = 100,000; ~1 s on a laptop; no VM).
**What changed from v0:** v1 adds the direct sugar (Amadori) route from Step 2.3 and optimises process levers against total taurine loss.

## Model
- **Route A (sugar → Amadori):** calibrated to measured fructoselysine in canned pet foods (van Rooijen 2014: 4534 mg/kg DM; 7.3% of lysine, 90% range 3.5–15%).
  - Taurine/lysine ratio = 7.5 (neutral-amine fraction) × exp(−ΔΔG‡/RT).
  - ΔΔG‡ = +0.8 kcal/mol (Step 2.3, both Amadori TSs verified), σ = 1.0.
- **Route B (GO/MGO fragments):** carried over unchanged from v0.
- **Total loss:** f = 1 − (1 − f_A)(1 − f_B).
- **Lever assumptions:**
  - Time–temperature at equal F0 (z = 10 °C): Ea 80–125 kJ/mol for route A, 97–125 for route B.
  - pH: neutral fraction recomputed from 0.21 at pH 6.6, times a 0.8–1.0 factor.
  - Reducing sugar: first order.
  - Chelation: route A ×0.95–1.0; route B as in v0.

## Baseline (current practice)
| Quantity | Median | 90% range |
|---|---|---|
| Taurine/lysine ratio, sugar route | 2.7 | 0.3–27 |
| Taurine tied up, sugar route | 17.9% | 1.7–89% |
| Taurine damaged, fragment route | 0.7% | 0.2–3.0% |
| **Total in-can taurine loss** | **18.7%** | 2.2–89% |
| Probability the sugar route is the larger route | 99% | |

## Single levers (relative reduction of total loss)
| Lever | Reduction | Total after |
|---|---|---|
| +10 °C at equal F0 (HTST) | 76% (56–80%) | 4.4% |
| pH −0.3 | 46% (24–53%) | 9.9% |
| Reducing sugar halved | 46% (24–52%) | 9.9% |
| Chelated Cu/Fe | 3% (0–8%) | 18.2% |

## Optimisation (grid over dT 0/5/10 °C, pH 0 to −0.5, sugar cut 0–70%, chelation on/off)
- **Best setting:** +10 °C, pH −0.5, sugar −70% → total 0.4% (0.0–4.4%), a 98% reduction. This is the corner of the grid and is not practical as a recipe.
- **Moderate recipe:** +5 °C at equal F0, pH −0.2, sugar −30%, chelated minerals → **total 4.1% (0.4–37%), a 78% reduction (59–82%)**.

## Interpretation
- **Absolute loss is uncertain by about 10×.** That uncertainty comes mostly from the ±1 kcal/mol uncertainty in the barrier difference.
- **Relative reductions are robust,** because the same uncertain inputs appear in the baseline and in every lever scenario.
- **Ranking of levers:** time–temperature profile > pH ≈ reducing sugar ≫ chelation. Chelation mattered more in v0 only because v0 modelled just the metal-dependent route.
- **Practical limits (not modelled):**
  - HTST gains depend on heat penetration (pouches, thin profiles, agitated retorts).
  - pH must stay well above 4.6, so low-acid canning rules are unchanged, and acceptable for palatability.
  - Reducing sugars come from starch and vegetables, which affect texture and colour.
- **Not included:** reversibility of taurine Amadori adducts (taurine may be released later), leaching, and dog-side bioavailability.

## Next
- Validate in the lab: free taurine and the taurine–fructose adduct before and after retorting, with and without added sugar, at two pH values and two time–temperature profiles.
- Put the moderate-recipe result into preprint v2 and the website (Step 4 → v1; Step 5 → first results).
