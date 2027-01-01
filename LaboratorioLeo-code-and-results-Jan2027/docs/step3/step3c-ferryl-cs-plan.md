# Step 3c follow-up: does ferryl attack taurine's C–S carbon? (plan + scan diagnosis)

**Decided:** 16 Dec 2026 (Anup chose to pursue this lead). Builds on `step3c-q3-results.md`.

## Why this lead
- **Q3 scans:** ferryl taking H from the taurine zwitterion is more favourable (ΔG −9 to −10 kcal/mol) than from the lysine ammonium model (−3.4).
- **Nature's precedent:** bacterial taurine dioxygenase (TauD) uses its own Fe(IV)=O to abstract the C1 (C–S carbon) hydrogen of taurine. Its ferryl was the first enzymatic Fe(IV)=O ever characterised. The enzyme positions taurine; free ferryl in food has no such help.
- **Experimental support for the Q2 result:** Bataineh, Pestovsky & Bakac (Chem. Sci. 2012, 3, 1594) showed that at pH 6–7, Fe(II) + H₂O₂ proceeds mainly via Fe(IV), with the •OH path only 1–10%. Food pH ≈ 6.6, so ferryl, not •OH, is the relevant Fenton oxidant in the can.
- **Caveats from the same work:**
  - The Fe(IV) formed at pH 6–7 was a *less efficient* oxidant (toward DMSO) than [Fe(IV)O(H₂O)₅]²⁺ made in acid (our model species).
  - Fe(IV) is rapidly consumed by Fe(II), which competes with substrates.

## Scan diagnosis (16 Dec, from existing data, no new compute)
Relaxed O···H scans, start 1.90 Å, step 0.15 Å, B3LYP/def2-SVP, PCM; energies relative to the 1.90 Å point.

| Scan | Profile | Rough barrier |
|---|---|---|
| Lysine model (butylammonium) C–N | Clean hill, peak at 1.45 Å (+12.0) | ~12 kcal/mol |
| Taurine zwitterion C–N | Clean hill, peak at 1.30 Å (+15.3) | ~15 kcal/mol |
| Taurine zwitterion C–S | −22.8 at 1.75 Å (unconverged), −20.0 at 1.60, hill at 1.30 (−10.9), product −30.2 | ~9–12 kcal/mol from the reorganised complex |

**What the −23 kcal/mol drop at the C–S start is** (checked with `~/inspect_cs.py`):
- **Not proton transfer:** taurine keeps all 3 N–H.
- **Not an electronic change:** spins are unchanged (substrate ~0, Fe +3.2, ⟨S²⟩ ≈ 6.07).
- **Not sulfonate binding to Fe:** Fe still has 6 O ligands.
- **What it is:** the taurine **sulfonate (SO₃⁻) swings toward the 2+ ferryl complex** (Fe···O(sulfonate) 5.29 → 3.86 Å), forming a second-sphere ion pair.

The 23 kcal/mol magnitude is likely overstated: the point is unconverged, the start was a rough guess, and continuum solvent underscreens close ion pairs.

**The reaction itself is a clean H-atom abstraction.** Along the scan:
- C–H stretches: 1.23 → 1.49 → 2.99 Å.
- Spin builds on taurine: −0.33 → −0.70 → −0.98.
- Fe goes from Fe(IV) toward Fe(III): spin +3.2 → +4.27.

This is the same mechanism TauD uses.

**Reading:**
- Ferryl attack at taurine's C–S site looks **comparable to, or slightly easier than, lysine's C–N site**, and easier than taurine's own C–N site. These are rough numbers: coarse grid and several unconverged points.
- **A new, testable idea:** the negatively charged sulfonate may pre-bind the cationic ferryl near the C–S carbon (a crude analogue of TauD's binding pocket). In food, phosphate and other anions would compete for that pairing.

## Revised plan (cheaper, targeted)
1. **Verified TS searches seeded from the scan peaks:** C–S at 1.30 Å, taurine C–N at 1.30 Å, lysine C–N at 1.45 Å. Frequencies verify one imaginary mode. Barriers are reported against each system's own reactant complex and against separated reactants.
2. **Benchmark:** ferryl + a substrate with a measured aqueous rate (Pestovsky/Bakac alcohol or ether data), same method. Accept absolute barriers only if within ~2–3 kcal/mol; otherwise report relative taurine-vs-lysine only.
3. Feed the result into the Step 4 rate model, with Fe(IV) competing with Fe(II) and other substrates.

- **Cost:** ~$30–50 (down from $60–90).
- **Code:** a TS seed from a chosen scan point is needed, because the script's default seed for C–S would be the edge point. Requires the current `step3c_survey.py` from the VM.

## Limits
- The model ferryl is the acid-solution species; the neutral-pH Fe(IV) may be less reactive.
- Ferryl concentrations in the can are unknown.
- A verified barrier ranks the pathway; it doesn't quantify loss per can.
