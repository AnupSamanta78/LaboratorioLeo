# Step 5: optimising processing conditions, first results (20 Dec 2026)

**Script:** `step5_optimise.py`. Built on rate model v1. Uses 5,000 common-random-number Monte Carlo samples per evaluation. Bayesian optimisation is a Gaussian process with expected improvement (scikit-learn). Total run time about 11 s on a laptop; no VM.

## Setup
- **Variables (baseline in brackets):**
  - T 115–130 °C [121]
  - F0 6–12 min [8, assumed]
  - pH 6.0–6.6 [6.6]
  - Reducing sugar 30–100% [100]
  - Moisture 74–82% [78]
  - Headspace normal or vacuum/N₂ [normal]
  - Minerals inorganic or chelated [inorganic]
  - Antioxidant no/yes [no]
  - Hold time follows from T and F0 (z = 10 °C).
- **Objective:** median of the normalised loss = (taurine loss + 0.5 × lysine blocked + 0.5 × CML) / 2, relative to baseline (1.00 = current practice).
- **Constraints:**
  - F0 ≥ 6 min (safety margin above the 3-min botulinum cook; enforced by the bounds).
  - Starch gelatinisation is complete at every setting in the box (above 100 °C and ≥ 74% moisture).
- **New assumptions in Step 5:**
  - Moisture dilutes the bimolecular amine routes: rate × [(100 − w)/w] / (22/78).
  - A vacuum/N₂ headspace multiplies oxidative chemistry (fragment route, CML from Amadori oxidation) by 0.6–0.9.
  - Antioxidant multiplies the same chemistry by 0.75–1.0.
  - Neither touches the Amadori step itself.

## Results
| | Baseline | Moderate box optimum | Full box optimum |
|---|---|---|---|
| Settings | 121 °C, F0 8, pH 6.6, sugar 100%, moisture 78% | 126 °C, F0 6 (1.9-min hold), pH 6.3, sugar 60%, moisture 80%, vacuum/N₂, chelated, antioxidant | 130 °C, F0 6 (0.8-min hold), pH 6.0, sugar 30%, moisture 82%, all on |
| Taurine loss | 18.8% (2.3–90%) | **1.8% (0.2–19%), −90%** | 0.2%, −99% |
| Lysine blocked | 7.5% | 0.6%, −92% | 0.1%, −99% |
| CML | 37 mg/kg DM | 2 mg/kg DM, −96% | ~0, −100% |
| Objective | 1.00 | 0.083 | 0.009 |

- **Single-lever potency** (objective at the lever's limit in the full box; lower is stronger):
  - pH 6.0 → 0.24
  - T 130 °C → 0.27
  - Sugar 30% → 0.32
  - F0 6 → 0.76
  - Moisture 82% → 0.79
  - Vacuum/N₂ → 0.93
  - Chelation → 0.93
  - Antioxidant → 0.96
- **Bayesian optimisation vs random search:** BO reached a better objective in 60 evaluations (about 1% of the 6,000 random draws), because it located the corner optimum precisely.

## Interpretation (important)
- **The model is monotonic:** every lever reduces every harm. So the optimum always sits at the edge of the allowed box. The optimiser mainly confirms that, and ranks the levers.
- **The real decisions are the limits,** and they sit outside the model: heat penetration (a short hold at 126–130 °C needs pouches, thin packs or agitated retorts), palatability, texture and colour (pH, sugar, moisture), the product specification (moisture), and the process authority's sign-off on any F0 change.
- **Full-box results are extrapolations** far beyond the calibration point. Report the moderate box and the lever ranking; treat full-box numbers as illustrative.
- **Oxygen, mineral form and antioxidants** matter mostly for CML and the minor fragment route, not for the main taurine route.
- **Bayesian optimisation becomes genuinely useful** once real trade-offs enter the model, such as measured palatability or colour penalties, heat-penetration models, or lab data with noise.

## QAOA (optional, planned)
- With 8 binary moderate/no-change levers, the problem has 256 combinations, and brute force solves it in milliseconds.
- In log form the objective is nearly additive (separable), so QAOA would be a demonstration only.
- Plan: map it to a QUBO, solve with QAOA on a statevector simulator, compare with brute force, and optionally run one short hardware job after a dry run.

## Next
- Lab design: 2 × 2 × 2 factorial (T/F0 profile, pH 6.6 vs 6.3, sugar 100% vs 60%) measuring free taurine, the taurine–fructose adduct, furosine/FL and CML.
- Website: mark Step 5 with first results; adjust the wording to the factors actually modelled.
