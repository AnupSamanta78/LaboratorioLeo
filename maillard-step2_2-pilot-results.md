# Maillard Step 2.2 DFT pilot results: lock-in step, taurine vs lysine

- **Completed:** 6 December 2026, on VM pka-study (n2-standard-48). Launched 5 Dec, 08:41 ET.
- **Follows:** `claude/maillard-step2_2-plan.md`, which holds the screening and the sourced corrections.

## Reaction
Water loss from the methylglyoxal (MGO) carbinolamine to the imine, catalysed by H2PO4⁻. One proton relay: P–OH → leaving OH, then N–H → phosphate.
- **D_tau:** taurine, 29 atoms, charge −2.
- **D_lys:** n-butylamine as the lysine ε-amine model, 32 atoms, charge −1.

**Method**
- **Level of theory:** B3LYP/def2-SVP with IEF-PCM water.
- **Workflow:** scan → TS search with the PCM Hessian → frequencies.
- **Free energies:** quasi-RRHO. Barriers are measured from the pre-assembled complex.

## Results
| | ΔG‡ 25 °C | ΔG‡ 121 °C | ΔG rxn 121 °C | TS check |
|---|---|---|---|---|
| Taurine | 17.4 | **17.6** | −1.0 | Verified (677i cm⁻¹, 94% on the reacting atoms) |
| Lysine (butylamine) | 18.4 | **18.5** | +0.9 | Verified (280i cm⁻¹, 80% on the reacting atoms) |

**Rates within the complex (transition-state theory, 121 °C)**

| | Rate | Half-life |
|---|---|---|
| Taurine | ~1,400 s⁻¹ | ~0.5 ms |
| Lysine | ~450 s⁻¹ | ~1.5 ms |

The intrinsic difference is −1.0 kcal/mol, so taurine's step runs about 3.5× faster than lysine's.

## Interpretation
1. **Phosphate makes the lock-in step fast for both amines.**
   - The catalysed barrier is about 18 kcal/mol, against about 35–41 for the uncatalysed xTB screen.
   - Once phosphate is positioned, dehydration takes milliseconds at 121 °C. Over a retort cycle lasting tens of minutes, this step is not the bottleneck.
2. **Taurine is not slower than lysine; if anything it is faster.**
   - The 1.0 kcal/mol gap is within method uncertainty, made larger by the complexes' different charges (−2 vs −1, a known weak spot for PCM).
   - Conservative reading: the lock-in steps are comparable.
3. **Combined with the sourced corrections:** the assumption behind the 7–8× figure holds. Per molecule, taurine is about 7.5× more likely than lysine to be caught at 121 °C, and its follow-up step is no slower. So **the fraction of taurine damaged is estimated at about 7–8× the fraction of lysine damaged.**
   - If the 3.5× intrinsic edge is real, the factor could reach about 25×.
   - The headline uses the conservative 7–8×.
4. **The imine is not yet the permanent product.** The reaction energy is about 0 (−1.0 / +0.9), so the imine can still hydrolyse back. The irreversible step is the rearrangement toward N-carboxyethyl-taurine (the CEL analogue), and it has not been computed. The xTB screen puts the end products strongly downhill (−36 to −38) for both amines.

## Caveats
- **Models:** butylamine stands in for lysine in protein, which ignores accessibility and the local environment.
- **Solvent and catalysis:** water is implicit, and there is only one catalytic phosphate.
- **Missing free-energy terms:** no binding free energy for assembling the complex, and the pre-equilibrium of carbinolamine formation is not included.
- **Ratio inputs:** the taurine pKa heat shift uses glycine as a proxy. The pH inside the can at 121 °C is assumed to be 6.6.

## Next (remaining Step 2.2 DFT)
1. MGO imine → CEL-type rearrangement, taurine vs lysine: the irreversible step. Highest priority.
2. GO: catalysed dehydration plus the CML-type rearrangement, taurine vs lysine.
3. MDA + taurine enaminal, as a calibration against the literature adducts.
4. Optional: arginine via a proper mechanism, and the cysteine competition.

**Cost:** the pilot ran about 22 hours for the pair, so a pair of reactions costs about $40–55. Items 1–3 come to roughly 4–5 pairs, about $180–270 in total. The rearrangement TSs may need more care and cost more. This estimate assumes the real pilot timing; check the VM billing for the exact figure.
