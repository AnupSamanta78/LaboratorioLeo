# Step 4 (v0): calibrated rate model of in-can taurine loss, 18 Dec 2026

**Script:** `step4_rate_model.py` (workspace; Monte Carlo n = 200,000; runs in seconds, no VM).

## Approach
A calibrated competitive-capture model for the metal–sugar–carbonyl (GO/MGO) route.
1. **Lysine anchor (measured):** canned pet foods average 37 mg CML per kg DM (van Rooijen et al. 2014, J Agric Food Chem; 67 commercial foods). Converted to the share of lysine present as CML + CEL, using a CEL/CML molar ratio of 0.3–1.0 (assumption), protein 35–50% DM and lysine 6–8% of protein.
2. **Free-dicarbonyl share:** 30–100% of that CML/CEL comes from free GO/MGO. Food CML also forms by oxidation of Amadori products. At 100%, the result becomes an upper bound.
3. **Taurine/lysine per-molecule ratio:** R = 7.5 from Step 2.2 (90% range ×/÷ 2.7 for pKa uncertainty).
4. f_T = 1 − exp(−R·f_K).
5. **Levers** are multipliers on the route:
   - **Time–temperature at equal F0:** z = 10 °C; Maillard Ea 97–125 kJ/mol (benchmark A6).
   - **pH −0.3:** amine capture ×0.5, formation ×0.7–1.0 (assumption).
   - **Reducing sugar halved.**
   - **Chelation:** 3–35% reduction, scaled from benchmark A4 (~10× trace metals raised glyoxal 1.3–1.5× at 121 °C).

## Results
| Quantity | Median | 90% interval |
|---|---|---|
| Lysine as CML + CEL | 0.15% | 0.06–0.39% |
| …from free GO/MGO | 0.09% | 0.03–0.27% |
| **Taurine permanently damaged, GO/MGO route** | **0.7%** | **0.15–3.0%** |
| Taurine, upper bound (all CML/CEL from free GO/MGO) | 1.1% | 0.3–4.4% |

| Lever (reduction of GO/MGO-route damage) | Median | 90% interval |
|---|---|---|
| +10 °C hold at equal F0 (HTST; theoretical, limited by heat penetration) | 77% | 75–79% |
| pH lowered by 0.3 | 57% | 51–64% |
| Reducing sugar halved | 47% | 41–54% |
| Chelate copper/iron | 19% | 5–33% |
| All four combined | 96% | 94–97% |

## What it means
- **The carbonyl route is real but small in absolute terms:** about **1% of taurine per can** (up to a few %). Taurine's per-molecule vulnerability (~7.5× lysine) still holds. The fragments are simply scarce: only ~0.1–0.4% of lysine ends up as CML/CEL.
- **Lever ranking for this route:** time–temperature profile > pH > reducing sugar > chelation. Chelation is weaker than Steps 1–2.1 implied. Metals speed up fragmentation enormously *when bound to the sugar*, but measured whole-system effects are modest (benchmark A4).
- **The biggest food-side unknown is a route never computed:** a direct sugar (Amadori-type) reaction of taurine. Lysine in canned pet food is ~7% fructoselysine (measured, van Rooijen 2014). *If* taurine reacted with sugars like lysine, with the same ×7.5 advantage, the loss could be 15–85% (median 42%). That's a what-if bound, not a prediction: whether taurine forms stable Amadori products under retort conditions is not established here.
- **Context:** the documented processing effect in cats is gut-side. Heat-processed diets increased intestinal microbial degradation of taurine (Hickman et al. 1990; Morris et al. 1994).

## Implications for the hypothesis
- **Supported:** taurine is a per-molecule-favoured Maillard target (Step 2.2).
- **Revised:** the GO/MGO route alone is unlikely to cause large in-can taurine losses (~1%).
- **Next decisive question:** does taurine react directly with reducing sugars (Amadori-type) at retort conditions, and is the product stable?
  - **Computational route:** a Step 2.2-style DFT chain for taurine + glucose/glyceraldehyde vs butylamine.
  - **Experimental route:** measure free taurine, N-carboxyethyl-taurine and a taurine–sugar Amadori product before and after retorting.
- **Communication:** "7–8× lysine's share" should be paired with "≈1% of taurine per can via this route" to avoid implying large losses.

## Limits
- Calibrated to commercial-can averages (wide product spread).
- CEL/CML ratio assumed; free-dicarbonyl share assumed.
- Lever multipliers are first-order (pH and chelation effects partly assumed).
- HTST benefit assumes uniform heating.
- Leaching, oxidants (Step 3c: minor, non-selective) and dog-side losses are not modelled.
