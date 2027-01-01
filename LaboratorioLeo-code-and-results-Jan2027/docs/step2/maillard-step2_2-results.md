# Maillard Step 2.2 results: what do the fragments attack? Taurine vs lysine

**Completed:** 7 December 2026, on the Google Cloud VM pka-study (n2-standard-48).
- **Builds on:** `maillard-step2_1-results.md`.
- **Related docs:** plan, screening and sourced corrections in `maillard-step2_2-plan.md`; lock-in pilot in `maillard-step2_2-pilot-results.md`.
- **Scope:** food-side retention only, not bioavailability in the dog.

## Question
When glyoxal (GO) or methylglyoxal (MGO) forms in retorted wet dog food, does it attack taurine as well as lysine, and is the damage permanent?

## Models and method
- **Taurine:** taurine itself (H₂N–CH₂CH₂–SO₃⁻).
- **Lysine:** n-butylamine as a model of the ε-amine.
- **Screening:** GFN2-xTB with ALPB water.
- **Verification:** DFT, B3LYP/def2-SVP with IEF-PCM water, quasi-RRHO free energies at 25 and 121 °C, and transition-state theory rates. Each TS is verified: exactly one imaginary frequency, with the motion on the reacting atoms and the hydride geometry checked midway.
- **Barriers** are measured from pre-assembled complexes with H₂PO₄⁻ as the catalyst. Both models are taken through the same steps.

## The chain, step by step (MGO route)
| Step | Taurine | Lysine model | Status |
|---|---|---|---|
| 1. First bond (amine + MGO/GO) | Essentially barrierless | Essentially barrierless | xTB screen |
| 2. Lock-in: water loss to the imine, H₂PO₄⁻-catalysed | ΔG‡ 17.6 (121 °C), ΔG rxn −1.0 | ΔG‡ 18.5, ΔG rxn +0.9 | DFT, both TSs verified |
| 3. Permanent: 1,2-hydride shift to the N-carboxyethyl product | ΔG‡ **19.5** (953i cm⁻¹, 98% on H/C/C; H–C2 1.53 Å, H–C1 1.35 Å) | ΔG‡ **21.6** (1023i cm⁻¹, 95%; H–C2 1.51 Å, H–C1 1.37 Å) | DFT, both hydride-shift TSs verified, like-for-like |
| Reaction energy of step 3 | −13.4 | −22.5 | Irreversible for both |

**Rates within the complex at 121 °C (transition-state theory)**

| | Lock-in half-life | Permanent-step half-life |
|---|---|---|
| Taurine | ~0.5 ms | ~6 ms |
| Lysine | ~1.5 ms | ~80 ms |

A retort hold lasts 30–90 minutes, so once captured, both nutrients go on to the permanent product almost at once.

**Method note (the run on 6 Dec):** in the first taurine run (E_tau), the transition state it found was the proton hand-off (5.0 kcal/mol), not the hydride shift. A targeted follow-up (F_tau) scanned only the hydride, starting after the hand-off, and found the true hydride TS. Both its barrier and its geometry match lysine's. That like-for-like value, 19.5, is the one reported.

## Combining with the sourced corrections
- **Reactive (neutral amine) fraction at 121 °C and pH 6.6:** taurine 0.21, lysine 0.028. So per molecule, taurine is **about 7.5× more likely to be captured**. The sources are in the plan doc.
- **Follow-up steps:** taurine's are equal or faster: 3.5× faster at lock-in and 14× faster at the permanent step. Both gaps are within method uncertainty, which is larger here because the complexes differ in charge (−2 vs −1).
- **Estimate:** in retorted wet food, **the share of taurine permanently damaged through the MGO Maillard route is about 7–8× the share of lysine damaged** (conservative). If taurine's faster follow-up steps are real, the factor would be higher.
- **Absolute amounts:** lysine is 10–40× more abundant, so it still takes more hits in absolute terms. Taurine captures about 0.2–0.7 carbonyls for every one lysine captures.

## Conclusions
1. **Taurine is a full Maillard target.** Its chain is caught → locked in → permanent, DFT-verified at the decisive steps, just as for lysine.
2. **Proportionally, taurine is hit harder,** at about 7–8× lysine's damaged share (estimated, conservative).
3. **New marker:** N-carboxyethyl-taurine (the CEL analogue) is predicted to form in retorted wet food. A targeted search on 5 December 2026 found no published report of it. Measuring it by LC-MS would be a direct test of the hypothesis.
4. **Phosphate** catalyses both the lock-in and the permanent step, adding to its Step 2.1 role in sugar breakdown. That makes it a candidate process lever.

## Caveats
- **Models:** butylamine stands in for lysine in protein (accessibility and environment ignored); water is implicit; there is one catalytic phosphate.
- **Missing free-energy terms:** pre-equilibria (carbinolamine formation, complex assembly) are not included.
- **Ratio inputs:** the pH inside the can at 121 °C is assumed to be 6.6. The taurine pKa heat shift uses glycine as a proxy. Taurine levels come mainly from dry-diet data. Lysine already blocked as Amadori products is not included.
- **Routes not computed at DFT level:** glyoxal (CML-type) and malondialdehyde. The xTB screen shows them following the same pattern.
- **Other losses not covered:** leaching, direct oxidation of taurine, and dog-side digestion.
- **Absolute % loss per can** needs the reaction-rate model (roadmap step 4).

## Compute record
- **Pilot (D_tau, D_lys):** at most about 22 h for the pair.
- **E_tau/E_lys:** 20.4 h and 21.9 h, run in parallel.
- **F_tau:** completed on 7 Dec, single reaction on 48 cores.
- All runs used auto-stop. Code: GitHub `AnupSamanta78/LaboratorioLeo`, `step2_2/`.

## Next
- **Reaction-rate model (roadmap step 4):** predicted % taurine and lysine lost per can, calibrated against published lysine loss.
- **Quantum ladder:** 32-qubit run done on ibm_fez (`../quantum/quantum-ladder-32q-results.md`); exact comparison pending.
- **Optional:** glyoxal and malondialdehyde at DFT level; arginine competition.
