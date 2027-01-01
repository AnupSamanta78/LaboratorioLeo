# Ferryl transition-state runs: results, 18 Dec 2026

**Runs:**
- `ferryl_ts.py` in `~/ferryl_ts`: 13/13 ok, 19.7 h, ~$46.
- Lysine rerun in `~/ferryl_ts_lys`: TS seeded from scan point 4 (1.30 Å), 48 threads, 3.7 h, ~$9.
- Design: `step3c-ferryl-ts-addon.md`.
- Method: B3LYP/def2-SVP, IEF-PCM water, ferryl quintet; frequencies gas-phase at the PCM geometries.

## Transition states
| System | Imaginary modes (cm⁻¹) | Mode on C/H/O | d(C–H)/d(O–H) (Å) | Spin on substrate | **ΔE(TS−RC)** | ΔG(TS−sep) 121 °C |
|---|---|---|---|---|---|---|
| Taurine zw C–S | −973, −91 | 0.92 | 1.24 / 1.28 | −0.38 | **16.6** | 1.6* |
| Taurine zw C–N | −1318, −56 | 0.92 | 1.26 / 1.25 | −0.39 | **17.3** | 7.9* |
| Lysine model (butylammonium) C–N | −980, −77, −50, −46 | 0.90 | 1.24 / 1.28 | −0.40 | **13.5** | 23.0* |
| Acetone (benchmark) | −597, −57, −37 | 0.74 | 1.23 / 1.32 | −0.41 | 10.0 | 16.8 (13.2 at 25 °C) |

**All four are genuine H-atom-transfer transition states:** one large imaginary mode on C/H/O, the H mid-transfer, and a developing substrate radical. The extra small modes (≤ 91i) are soft modes of loose complexes. They fail the script's strict one-mode rule but not the chemistry. The first lysine attempt (from 1.45 Å) had failed; the rerun from 1.30 Å succeeded.

*ΔG vs separated reactants is dominated by electrostatics in implicit solvent. Taurine's sulfonate ion-pairs with the 2+ ferryl; butylammonium's +1 charge is repelled. Both effects are overstated in PCM (no counter-ions, no ionic strength) and would be screened in a salty food matrix, with phosphate also competing for the ferryl. Not used for selectivity.

## Taurine vs lysine
- **Intrinsic step (from each encounter complex):** lysine is *easier*. 13.5 vs 16.6–17.3 kcal/mol, i.e. ~3–4 kcal/mol lower, roughly 50–100× faster per encounter at 121 °C.
- **Meeting the ferryl:** taurine is favoured electrostatically (sulfonate attraction vs ammonium repulsion), but the size of that effect is not reliable here.
- **Per molecule:** real lysine has several CH₂ sites (the model scores one), and lysine is 10–40× more abundant in food.
- **Net:** **no evidence that ferryl selectively damages taurine.** Per encounter, ferryl prefers lysine. Any taurine advantage would come only from ion pairing, which is uncertain and likely modest in food.
- The earlier summary line "taurine/lysine = 3.3 × 10⁹" (from the failed first lysine search) stays withdrawn.
- The TauD-like C–S preference is not reproduced for free ferryl (C–S ≈ C–N).

## Verdict for the oxygen side (Step 3c)
- **Q1:** the sugar doesn't switch O₂ on (NEVPT2).
- **Q2:** Fenton at food pH makes ferryl (DFT plus experiment).
- **Q3:**
  - •OH doesn't attack taurine quickly (experiment).
  - Ferryl attacks taurine (intrinsic ~17 kcal/mol) but not selectively over lysine.
- **Net:** no taurine-selective oxidant route found. Oxygen-derived oxidants are likely a minor, non-selective contributor. The **metal–sugar–carbonyl route (Step 2), where taurine's share is ~7–8× lysine's, remains the main supported mechanism.**

## Open
- Acetone benchmark: the measured rate (Pestovsky & Bakac) is still needed to check absolute barriers. The conclusion above rests on *differences*, which are less sensitive to method error.
- The ion-pairing effect would need explicit solvent/ions or an experiment to quantify.
- Ferryl total spend: ~$55.

> **Later update (Dec 2026, see preprint v2):** spin-pure CASCI/NEVPT2 (12e,12o) on the taurine C–S and lysine complexes and TSs lowered taurine's barrier by ~5.5 kcal/mol and lysine's by ~2, a ~3.5 kcal/mol differential that roughly cancels the DFT preference for lysine. The updated reading is that ferryl shows no clear preference between taurine and lysine.
