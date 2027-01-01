# Maillard Step 2.2 plan: what do the fragments attack? Taurine vs lysine

Drafted: 5 December 2026. Follows `maillard-step2_1-results.md`. Screening runs 1-2 and sourced corrections added 5 Dec 2026 (see end). DFT pilot launched 5 Dec 2026, 08:41 ET (D_tau, D_lys).

## Question
In retorted wet dog food, when reactive carbonyls form, which nutrients do they hit first, and is the hit permanent? Central comparison: **taurine vs lysine**, with arginine and cysteine as competitors. Food-side retention only (bioavailability in the dog is separate).

## Literature check (5 Dec 2026): key findings
1. **Taurine scavenges malondialdehyde (MDA)**, the main lipid-oxidation carbonyl: forms 1,4-dihydropyridine and enaminal adducts (review, Free Radic Res 2013, doi 10.3109/10715762.2013.792926); taurine and GABA are strong MDA scavengers, Glu/Asp weak (Nanoscale Res Lett 2013, PMC3637245).
2. **No measured rate constants for taurine + glyoxal/methylglyoxal** (taurine protecting lens proteins from glycation is only hypothesised). Confirms the gap noted in Step 2.0 (benchmark B10).
3. **Lipid oxidation is a second source of GO/MGO in meat** (Maillard + protein/lipid oxidation); in processed oysters lipid oxidation tracked CML (glyoxal-derived) more than CEL (Front Nutr 2022, doi 10.3389/fnut.2022.883789).
4. **Model sugar is meat-relevant:** ~50% of MGO in grilled pork came from triose-phosphate fragmentation; heating shifted AGEs from glyoxal-derived (CML) toward MGO-derived (CEL etc.) (J Agric Food Chem, doi 10.1021/acs.jafc.1c06835).
5. **Wet/canned dog foods carry the highest AGE load:** CEL in wet/canned >4x fresh across 41 UK dog foods (Butternut Box study, reported by Petfood Industry); canned wet diet raised plasma AGEs in dogs (J Anim Physiol Anim Nutr 2024, PMID 38279966).
6. **Some taurine loss is dog-side, not can-side:** heat processing affected digestion/absorption of dietary [14C]taurine in cats (J Nutr 1990, PMID 2144588); cooking losses track water loss/leaching (Spitze et al. 2003, PMID 12864905). Out of scope here, but keep the distinction explicit.
7. **Arginine matters for glyoxal:** a cyclic arginine adduct was reported to eclipse CML as the primary glyoxal-derived AGE (bioRxiv 2025, doi 10.1101/2025.05.27.656459). Arginine competition needs a proper model.
8. **No report found of taurine analogues of CML/CEL** (N-carboxymethyl-/N-carboxyethyl-taurine) in a targeted search (5 Dec 2026). If they form in retorted food, they are a new, measurable (LC-MS) marker and a direct validation route.

## Design
**Electrophiles (3):** glyoxal (GO), methylglyoxal (MGO) [sugar + lipid routes], malondialdehyde (MDA) [lipid route; also the calibration case, since taurine is known to react with it].

**Nucleophiles (4):**
| Nutrient | Model | Reactive group | pKa (25 C) |
|---|---|---|---|
| Taurine | taurine (H2N-CH2CH2-SO3-) | amine | ~9.06 |
| Lysine | n-butylamine (epsilon-amine model) | amine | ~10.5 |
| Arginine | methylguanidine | guanidine | ~13.8 |
| Cysteine | methanethiol/methanethiolate | thiol | ~8.3 |

**Steps per pair:** first addition (C-N/C-S bond formation), then the step that makes it permanent (dehydration -> imine/enaminal; GO/MGO + amine -> CML/CEL-type rearrangement; MGO + Arg -> hydroimidazolone; cysteine hemithioacetal is reversible).

## Corrections needed to compare with real food
- Reactive fraction of each nucleophile at food pH from pKa, including temperature (sourced values below).
- Free (unhydrated) carbonyl fraction (MGO ~1.9% free at pH 7.4, 37 C; GO mostly hydrated; MDA mostly enolate at pH > 4.5). Same carbonyl for both nucleophiles, so it cancels in the taurine:lysine ratio.
- Concentrations in wet dog food (sourced values below).
- Reversibility: separate fast reversible adducts from permanent ones.

## Benchmarks / calibration
- Lo et al. 1994 (J Biol Chem 269:32299): MGO + N-acetyl-Lys/Arg/Cys rate constants (need full text).
- Free Lys + GO/MGO reversible loss: ~40% within 1 min, recovering over 4 h (Int J Mol Sci 2022, PMC8998464).
- Taurine + MDA enaminal/dihydropyridine adducts (above) as qualitative calibration.

## Compute plan (staged to control cost)
1. **Screening (workspace, free):** GFN2-xTB with implicit water (ALPB). Runs 1-2 done (below).
2. **Corrections:** sourced values done (below).
3. **DFT verification (VM):** B3LYP/def2-SVP + PCM for the decisive steps. Pilot (2 reactions) running; disk enlarged to 96 GB; corrected auto-stop.
4. **Optional quantum:** only if a key TS shows multireference character (unlikely for closed-shell amine chemistry).

## Hypothesis angle
Taurine as a **sacrificial carbonyl scavenger**: if taurine captures carbonyls faster than lysine (more uncharged amine at food pH), added taurine could protect lysine at the cost of taurine. The competition ratio determines whether this is a loss mechanism for taurine, a protective role, or both.

## Screening run 1 (5 Dec 2026): first bond (scripts screen_xtb.py, screen_v2.py)
- First pass (12 pairs, 0.1 A steps) not usable for barriers (sudden state switches). Refined pass for the 6 decisive pairs (relaxed start, 0.05 A steps, forward + backward).
- **Amines + GO/MGO: first addition essentially barrierless** for both taurine and lysine (the pre-reaction complex relaxes straight into the C-N bond). Consistent with fast, reversible lysine loss in experiment. No meaningful intrinsic difference between taurine and lysine.
- **Amines + MDA (enol): addition thermoneutral (~0 to +1.5 kcal/mol)**, i.e. reversible.
- Cysteine thiolate adducts did not stay bonded (reversible, as known). Neutral methylguanidine direct attack had high barriers (17-31): the simple arginine model misses the known mechanism.
- First-step competition is set by protonation and abundance (see sourced corrections below; the earlier illustrative 1-2 : 1 estimate is superseded).

## Screening run 2 (5 Dec 2026): permanence path (scripts thermo_paths.py, dehydration_scan.py)
**Thermodynamics** (free energy at 121 C relative to free amine + fragment, kcal/mol; xTB/ALPB, harmonic with 100 cm-1 floor, 1 M standard state):
| Fragment | Amine | Carbinolamine | Imine/enaminal + H2O | Permanent product |
|---|---|---|---|---|
| GO | taurine | -25.0 | -26.1 | -47.4 (N-carboxymethyl-taurine) |
| GO | lysine | -23.3 | -22.9 | -47.9 (CML analogue) |
| MGO | taurine | -24.5 | -24.1 | -38.1 (N-carboxyethyl-taurine) |
| MGO | lysine | -21.4 | -20.0 | -36.3 (CEL analogue) |
| MDA | taurine | -7.7 | -19.0 (enaminal = end point) | - |
| MDA | lysine | -2.8 | -17.8 (enaminal) | - |
- Taurine forms the same kinds of adducts as lysine, equally or slightly more favourably (1-4 kcal/mol, within screening error).
- CML/CEL-type end products are strongly downhill (-36 to -48): **permanent once formed, for taurine as for lysine.**
- MDA: the enaminal is much more stable than the first adduct, consistent with the reported taurine-MDA enaminal adducts (qualitative calibration passed).
- Caveat: xTB makes the first adducts too stable in absolute terms (experiment shows them reversible); compare taurine vs lysine, not absolute values.

**Kinetics of water loss** (uncatalysed, one water shuttling protons; electronic barriers from 16-step concerted scans; profiles still jump 5-8 kcal/mol between points):
| Case | Barrier (kcal/mol) |
|---|---|
| GO + taurine | 24.9 |
| GO + lysine | 21.5 |
| MGO + taurine | 41.1 |
| MGO + lysine | 35.3 |
- Uncatalysed barriers are high, so in food this step is likely catalysed (phosphate, as in Step 2.1).
- Taurine 3-6 kcal/mol higher than lysine here, within the noise of these scans: **no reliable kinetic difference yet.**

**Combined screening picture:** taurine attacks the fragments as readily as lysine, is more often in its reactive form at food pH, and forms equally permanent end products. The open question is the speed of the catalysed steps toward permanence (DFT pilot).

## Sourced corrections (5 Dec 2026)
**Inputs:**
| Quantity | Value | Source |
|---|---|---|
| Total lysine, canned adult dog food | 24.2 g/kg DM (range 16.3-32.8; n=5); reactive:total lysine 0.97 | van Rooijen et al. 2014, J Nutr Sci 3:e35 (PMC4473178), Table 1 |
| Taurine in dog foods | ~0.05-0.14% DM in reported analyses (0.14 and 0.07% DM in two dry diets; 0.05% DM in an FDA-tested dog food); canned cat foods are formulated to ~0.20% DM | J Anim Sci/Transl Anim Sci txaa141 (2020); FDA CVM certificate (2018); AAFCO cat profile as reported |
| pH of retorted canned pet food | 6.53-6.66 (canned cat food at 113-127 C retort) | Hagen-Plantinga et al. 2017, J Nutr Sci 6:e23 (PMC5468739) |
| Ionization enthalpy, primary alkylamine (lysine side-chain model) | methylamine: pK 10.645, dH 55.34 kJ/mol | Goldberg, Kishore & Lennen 2002, J Phys Chem Ref Data 31:231 |
| Ionization enthalpy, amino-acid amine (taurine proxy; taurine not tabulated) | glycine amine: pK 9.780, dH 44.2 kJ/mol | same |
Note: no direct taurine analysis of canned dog foods found yet; ranges from dry diets used as a proxy.

**Calculation** (van 't Hoff, ignoring heat-capacity terms; food pH held at 6.6, i.e. assumed phosphate-buffered; equal intrinsic reactivity; all lysine epsilon-amines accessible):
| | Taurine pKa | Lysine pKa | Reactive fraction taurine / lysine | Per-molecule ratio |
|---|---|---|---|---|
| 25 C | 9.06 | 10.50 | 0.0035 / 0.00013 | 27.5x |
| 121 C | 7.17 | 8.14 | 0.21 / 0.028 | **7.5x** |

| Taurine in food (% DM) | Lysine:taurine moles | Capture taurine:lysine at 121 C |
|---|---|---|
| 0.05 | 41:1 | 0.18 |
| 0.10 | 21:1 | 0.36 |
| 0.20 | 10:1 | 0.72 |

**Interpretation:**
- During retorting, **per molecule, taurine is about 7-8x more likely than lysine to be caught** by a reactive carbonyl (heating narrows taurine's advantage from ~27x at room temperature).
- Because lysine is 10-40x more abundant, lysine still absorbs more of the total hits (taurine captures ~0.2-0.7 carbonyls per lysine capture).
- **Consequence for retention: the fraction of taurine damaged would be ~7-8x the fraction of lysine damaged**, if the follow-up (permanence) steps run at similar speeds. This is what the DFT pilot tests.
- Caveats: pH inside a can at 121 C not measured (assumed 6.6); taurine pKa temperature dependence uses glycine as proxy; lysine accessibility in protein < 100%; lysine blocking in canned food is mainly by sugars (Amadori), which this comparison does not include; taurine values from dry diets.
