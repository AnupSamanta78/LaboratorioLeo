# Step 3c question 3: radical attack on taurine vs lysine (pass 1 results)

**Source:** `~/step3c_q3a/summary.md` (pass 1: food-pH forms, taurine zwitterion and butylammonium; •OH and ferryl), read 16 Dec 2026. B3LYP/def2-SVP, PCM water. Run plan: `step3c-q3-run-plan.md`. Pass 2 (amine forms, •OH) was still to be read.

## Results
| Substrate | Site | Radical | ΔG rxn 121 °C | Scan barrier (E) | Verified TS | ΔG‡ 121 °C | k(121 °C), M⁻¹s⁻¹ |
|---|---|---|---|---|---|---|---|
| taurine (zw) | C–N | •OH | −20.4 | 20.1 | No (ν −151) | – | – |
| taurine (zw) | C–S | •OH | −19.4 | −4.8 | Yes (ν −382) | 4.4 | 2.8 × 10¹⁰ |
| lysine model (ammonium) | C–N | •OH | −13.5 | 0.6 | Yes (ν −889) | 7.4 | 6.2 × 10⁸ |
| taurine (zw) | C–N | ferryl | −10.3 | 15.3* | – | – | – |
| taurine (zw) | C–S | ferryl | −9.3 | 0.0 (edge)* | – | – | – |
| lysine model (ammonium) | C–N | ferryl | −3.4 | 12.0* | – | – | – |

*Ferryl barriers are relative to the first scan point; no TS search (by design).

## •OH: fails an experimental benchmark, so don't use it
- The model gives taurine + •OH at the C–S site as near diffusion-limited (k ≈ 3 × 10¹⁰).
- **Experiment says the opposite.** Pulse-radiolysis work (Aruoma et al., Biochem J 1988;256:251, PMID 2851980) found that taurine does *not* react rapidly with •OH. ESR work (Shi et al., Ann Clin Lab Sci 1997) found that hypotaurine, but not taurine, effectively scavenges •OH.
- **Likely causes:**
  - B3LYP underestimates radical H-abstraction barriers.
  - The gas-phase/PCM model handles the ion–radical pre-complex poorly (the zwitterion C–S TS lies below separated reactants).
- **Consequence:** the computed •OH rates (taurine and lysine) are not credible as numbers. The experimental literature is the better guide: **direct •OH attack is not a major taurine-loss route.** In food, •OH would also be scavenged by far more abundant sugars, proteins and lipids.

## Ferryl: suggestive, not conclusive
- **Thermodynamics (consistent across 5 functionals):** H-abstraction by ferryl is more favourable from taurine (ΔG −9 to −10; ΔE range −11.0 to −4.5) than from the lysine model (ΔG −3.4; ΔE −3.7 to +3.0).
- **Kinetics (rough scans):**
  - C–N site: lysine has the lower barrier (12.0 vs 15.3 kcal/mol for taurine).
  - Taurine C–S site (the site bacterial TauD attacks with its own Fe(IV)=O): **unresolved.** The maximum sits at the scan edge, which means either barrierless or a scan artefact.
- Barriers of ~12–15 kcal/mol would be fast at 121 °C if ferryl is present, but ferryl concentrations in the can are unknown.

## Verdict for the oxygen side of the hypothesis
- Q1 (C): the sugar doesn't switch O₂ on.
- Q2: Fenton leans toward ferryl.
- Q3:
  - •OH is not a credible direct route (experiment).
  - Ferryl is thermodynamically more favourable against taurine than against lysine, but kinetics are unresolved.
- **Net:** no strong evidence that direct oxidant attack is a major taurine-loss route. The **metal–sugar–carbonyl route (Step 2) remains the main supported mechanism.** Ferryl at taurine's C–S site is the one open lead; a verified TS (`--ts all`) or an experimental check would settle it.

## Method lesson
Benchmark radical rates against measured values before trusting them. Here, a literature check caught a model error that the calculations alone would not have revealed.
