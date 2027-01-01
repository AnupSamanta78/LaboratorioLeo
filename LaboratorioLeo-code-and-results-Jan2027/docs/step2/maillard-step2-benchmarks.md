# Maillard Step 2.0: benchmark table (what the calculations must reproduce)

Compiled: 29 November 2026. Purpose: before running Step 2.1/2.2 on `pka-study` (now 48 vCPU), fix the published numbers our DFT barriers and rate model must agree with. Each row gives the source and how firm the value is.

Status key: **Verified** = read in an abstract or full text this session. **To confirm** = seen second-hand or with garbled formatting; check against the original paper before use. **Textbook** = standard reference value, cite a handbook in the paper.

## A. Sugar → enediol → fragments (Step 2.1)

| # | What | Value | Conditions | Source | Status |
|---|---|---|---|---|---|
| A1 | Enediol is required before sugar reacts with oxygen | Qualitative; kinetics fit two steps: enolisation, then enediol + O2 | Monosaccharide autoxidation, physiological conditions | Biochem J, PMC1568594 (author list to add) | Verified |
| A2 | Triose phosphate → MGO (first-order) | 1.94 × 10⁻⁵ s⁻¹ (glycerone/DHAP phosphate); GAP value in paper | Krebs-Ringer phosphate buffer, physiological conditions | Phillips & Thornalley 1993, Eur J Biochem 212:101 | DHAP value verified; GAP value to confirm |
| A3 | Enediolate partitions between elimination (→ MGO) and reprotonation | Elimination/protonation ratio 6.5 in loose buffer complex | Aqueous, buffer-catalysed | Richard group, U. Buffalo (TIM elimination kinetics paper) | Verified |
| A4 | Metals at retort conditions | Fe(II), Mn(II), Cr(III): glyoxal ↑ 1.3–1.5×, glucosone ↑ 1.2–1.5×. Cu(II) and Fe(II) significantly ↑ MGO at pH 5.5. At pH 7.5, Fe(II) and Fe(III) ↓ MGO. Cu(II) ↑ 3-DG | Glucose 4.25%, **121 °C, 45 min autoclave**, pH 5.5 and 7.5; ~10× typical trace-metal levels; ± DTPA chelator | Glycoconjugate J 2020, doi 10.1007/s10719-020-09964-6 | Verified |
| A5 | Fragment formation depends on phosphate and trace metals | Qualitative | Glucose 50 mM, pH 7.4, 37 °C, 3 weeks | Thornalley, Langborg & Minhas 1999, Biochem J 344:109 | Verified |
| A6 | Activation energy for MGO formation (Amadori route) | ~125 kJ/mol (vs 97 kJ/mol for 3-DG) | Glucose/glycine, pH 6.8 | Martins, WUR thesis (edepot.wur.nl/121418) | Verified |
| A7 | Multi-response kinetic models at UHT/retort temperatures | Glucose–lysine model with GO, MGO, CML, CEL fitted at 100–160 °C; milk model 110–140 °C | Food model systems | PubMed 39299926; J Agric Food Chem 2026 (PMC13220311) | Verified (parameters to extract) |

**Notes for Step 2.1**
- **Leaving-group mismatch.** A2/A3 are for triose *phosphates*, where phosphate is an excellent leaving group. Free glyceraldehyde (our Step 1 model) must lose hydroxide instead, which should be much slower. Treat A2 as an upper bound for route B, or add glyceraldehyde-3-phosphate as a second model.
- **Fe(II) vs Fe(III) tension.** Step 1 predicted Fe(III) primes the sugar far more strongly than Fe(II). At 121 °C (A4), it was Fe(II), not Fe(III), that raised glucosone at pH 5.5. The authors attribute this to Fenton chemistry: Fe(II) + O2/H2O2 makes reactive oxygen species that do the oxidising. Step 2.1 should include an Fe(II)/oxygen route alongside the direct Fe(III) electron-transfer route. Otherwise we risk claiming the wrong iron form matters.
- A4 used a chelator (DTPA) arm. It is the closest published analogue to the open question in Step 1 about whether chelated minerals block the effect.

## B. Fragments → lysine / arginine / cysteine / taurine (Step 2.2)

| # | What | Value | Conditions | Source | Status |
|---|---|---|---|---|---|
| B1 | MGO + Nα-acetylcysteine (hemithioacetal, reversible) | k_f ≈ 1.4 × 10¹ M⁻¹ s⁻¹; k_r ≈ 7.5 × 10⁻³ s⁻¹ | pH 7.4, 37 °C | Lo et al. 1994, J Biol Chem 269:32299, as quoted by Kingkeohoi & Chaplen 2005, Cytotechnology 48:1 | To confirm (exponent signs garbled in secondary copy) |
| B2 | MGO + Nα-acetylarginine (reversible adducts, then slow irreversible imidazolone MG-H1) | k₂ ≈ 8.5 × 10⁻³ M⁻¹ s⁻¹ (sign to confirm); reverse and irreversible constants in paper | pH 7.4, 37 °C | Lo et al. 1994 | To confirm |
| B3 | MGO + Nα-acetyllysine (reversible glycosylamine, bis-glycosylamine) | In paper | pH 7.4, 37 °C | Lo et al. 1994 | To confirm (not yet read) |
| B4 | Fraction of MGO in free (unhydrated) form | ~1.9% of total free MGO; Lo's arginine and lysine constants are based on total free MGO | pH 7.4, 37 °C | Lo et al. 1994, via Kingkeohoi & Chaplen 2005 | To confirm |
| B5 | MGO hydration in water | Mostly hydrated: ~60% diol / 40% tetrol; aldehyde C=O hydrates (ΔG ≈ −1.4 kcal/mol), ketone does not (+2.5) | Aqueous | Axson et al. 2010, PNAS (PMC2872392) | Verified |
| B6 | Free lysine + GO / MGO | Fast, **reversible** Lys loss: ~40% within 1 min (5 mM each); recovers over 4 h. CML yield ≤ 6% (80 °C); CEL ≤ 0.8% | 100 mM phosphate, pH 7.4, 37 and 80 °C | "Free L-Lysine and Its Methyl Ester React with Glyoxal and Methylglyoxal…", Int J Mol Sci 2022, 23:3446 (PMC8998464) | Verified (percentages computed from the paper's tables) |
| B7 | Scale reference: MGO + aminoguanidine | 0.39 ± 0.06 M⁻¹ s⁻¹ | pH 7.4, 37 °C | Lo, Selwood & Thornalley 1994, Biochem Pharmacol | Verified |
| B8 | MGO + amino acids / polyphenols / thiols, fitted second-order constants | Ranking and k values in paper | Physiological conditions, 1 week | Cömert & Gökmen 2019, Food Res Int | To confirm (check whether taurine is in panel) |
| B9 | Taurine + reactive carbonyl (malondialdehyde) | Reacts readily via its amino group (qualitative) | Supraphysiological concentrations | Li et al. 2011 (PMC7067324) | Verified |
| B10 | **Taurine + GO / MGO rate constant** | **No measured value found** | — | — | **Gap** |
| B11 | Amine pKa (uncharged-fraction correction) | Taurine NH₃⁺ ≈ 9.06; lysine ε-NH₃⁺ ≈ 10.5 | 25 °C | Standard tables | Textbook |

**Notes for Step 2.2**
- **B10 is the key finding.** No published rate constant was found for taurine reacting with glyoxal or methylglyoxal. This is where LaboratorioLeo's calculation can add something new. It also means the taurine number cannot be validated directly. Plan: compute taurine and lysine barriers with the same method, calibrate the lysine value against B3, and report taurine *relative to* lysine.
- **Reversibility matters.** B1, B3 and B6 show the first adducts form fast and come apart again. The loss that counts for the dog is the irreversible fraction (CML, CEL, MG-H1, or the taurine equivalent). The rate model must keep reversible and irreversible steps separate.
- **Arginine and cysteine are competitors.** Both trap MGO (B1, B2). Leaving them out would overstate both lysine and taurine losses.
- **Hydration correction.** Only free carbonyl reacts (B4, B5). Our DFT barriers apply to unhydrated MGO. Multiply by the free fraction before comparing with Lo's constants, which are based on total MGO.
- **Uncharged-amine correction (B11).** At pH 6.5, about 0.3% of taurine amine is uncharged versus about 0.01% of lysine ε-amine, roughly 30× in taurine's favour. This must be weighed against lysine's much higher concentration in meat-based food.

## Pass/fail tests for Step 2.1–2.2

1. Our computed MGO + lysine-model rate at 37 °C, pH 7.4 (after hydration and protonation corrections) is within ~10× of B3.
2. The same method reproduces the ordering cysteine ≫ arginine (B1 > B2).
3. The rate model run at 121 °C/45 min reproduces the direction of A4: metals raise GO; chelator removes the effect.
4. Activation energy for fragment formation is in the range of A6 (~100–130 kJ/mol).

If test 1 or 2 fails, fix the method (functional, basis, explicit waters) before trusting any taurine number.

## Still to do
- Obtain the full text of Lo et al. 1994 (open access PDF at jbc.org) and fill in B1–B4 exactly.
- Obtain Cömert & Gökmen 2019 rate table (B8).
- Extract Ea and k values from the glucose–lysine 100–160 °C model (A7) for the retort-temperature rate model.
- Literature check on Cu(II)/Fe(III) complexes of enediols (McGill work flagged in Step 1).
