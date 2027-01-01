# Step 2.3 results: does taurine react directly with sugars? (20 Dec 2026)

**Run:** pka-study, 18–20 Dec 2026 (v2 patch on 19 Dec: looser, resumable scans). Wall time 14–21 h per reaction, about $85–100 in total.
**Method:** B3LYP/def2-SVP, IEF-PCM water, quasi-RRHO. Glyceraldehyde stands in for the sugar, with H2PO4− as the two-way catalyst. Barriers are measured from the pre-assembled complex. Lysine is modelled as butylamine.

## Raw results (ΔG‡ and ΔG_rxn in kcal/mol at 121 °C)
| Step | Taurine | Lysine | TS check |
|---|---|---|---|
| E1 Schiff base (water loss) | ΔG‡ 13.0, ΔG_rxn −1.3 | ΔG‡ 11.6*, ΔG_rxn −4.5 | taurine verified (381i, 89%); **lysine NOT verified** |
| E2 Amadori (C2–H removal) | ΔG‡ 22.7, ΔG_rxn +2.4 | ΔG‡ 21.9, ΔG_rxn +1.7 | both verified (1185i, 98% and 959i, 97%) |
*Taken from an unverified TS, so it is indicative only.

## Correction to the automatic report
The report script printed "100% of taurine tied up" and a taurine/lysine ratio of 1.5e5. **Both are invalid.** When the lysine Schiff-base TS failed verification, the script fell back to the lysine *electronic scan peak* (+30.4) and compared it with taurine's *free-energy* barrier (13.0). Those are different quantities. The script error is mine; it is withdrawn.

## Corrected reading
- **The Amadori step is rate-limiting for both amines** (~22 vs ~12–13 kcal/mol for the Schiff base). Both Amadori TSs are verified, so they give a like-for-like comparison.
- **Intrinsic barrier difference: +0.8 kcal/mol (taurine slightly higher).** That makes taurine 0.38× as fast per encounter.
- **Per-molecule taurine/lysine ratio:** 7.5 (neutral-amine fraction) × 0.38 = **~2.7**.
- **Calibrated to measured fructoselysine** (~7% of lysine in canned pet foods; 3.5–15% across foods): **~18% of taurine tied up as sugar adducts (range 9–33%)**.
- **Uncertainty:** ±1 kcal/mol on the gap gives ~5–50%, and ±2 kcal/mol gives ~1.5–90%. The sign and size of the gap are within method error, so the robust statement is "taurine reacts with sugars at a rate comparable to lysine, per molecule."

## Experimental anchors (found 20 Dec 2026)
- Saidi & Warthesen 1990 (J Dairy Sci, heat stability of taurine in milk): taurine was lost through browning with lactose at about the same rate as lysine. That fits a per-molecule ratio of ~1–3 and rules out the 1.5e5 artefact.
- Tsai et al. 1991 (J Food Biochem): with glucose at pH 6.4, taurine browned faster than proline.

## What it means for the hypothesis
- The sugar (Amadori) route, not the GO/MGO route (~1%), is the plausible main way taurine is tied up in the can. Our central estimate is in the tens of percent.
- Amadori products can revert or degrade further, so "tied up" is not the same as "lost to the dog". The bioavailability question remains.
- **Decisive test:** measure free taurine and the taurine–fructose (Amadori) adduct before and after retorting.

## Open items
- Rerun the lysine Schiff-base TS (not rate-limiting, but it would close the table).
- Fix report_step2_3.py so it never mixes scan barriers with free-energy barriers.
