# Maillard Step 1 results: do copper and iron prime the sugar for oxidation?

Completed: 29 November 2026 (Google Cloud VM `pka-study`, project `laboratorioleo`)

## Question
Does binding to trace metals (copper, iron) make the sugar lose its proton (lower its pKa) — the step that turns it into the electron-rich form that oxidises easily?

## Method (classical only)
- Model sugar: glyceraldehyde; proton removed from its CH2-OH oxygen (O3).
- Metal complexes: Cu(II)(H2O)2(sugar); Fe(III)/Fe(II)(H2O)4(sugar), high-spin. Competing site checked: a water bound to the metal.
- B3LYP/def2-SVP, IEF-PCM water; geometry optimisation + frequencies (free energies, 298 K).
- pKa by proton exchange with charge-matched references: sugar vs ethylene glycol (exp. 15.1); metal complexes vs the metal surrounded by water (exp. pKa: Fe(III) 2.2, Fe(II) 9.5, Cu(II) 7.5).
- A first pass using ethylene glycol for the metal complexes gave unphysical values (Fe(III) ≈ −36) because of charge mismatch; replaced by the charge-matched references above.

## Results
| System | Proton removed from | pKa |
|---|---|---|
| Sugar alone | sugar OH | 17.2 |
| Iron(III) | sugar OH | 0.2 |
| Iron(III) | metal-bound water | 7.1 |
| Iron(II) | sugar OH | 5.4 |
| Iron(II) | metal-bound water | n/a (structure failed to converge) |
| Copper(II) | sugar OH | 1.0 |
| Copper(II) | metal-bound water | 8.2 |

Uncertainty: about ±2–3 pKa units, likely more for the highly charged iron complexes.

## Conclusions
- On its own the sugar keeps its proton at food pH (~6–7).
- Bound to Cu(II), Fe(III) or Fe(II), the sugar's pKa falls to food pH or below: the metals prime the sugar for oxidation. Supports the hypothesis.
- Strength: Fe(III) ≈ Cu(II) (pKa ~0–1, difference within error) > Fe(II) (~5). The proton leaves the sugar rather than the metal's own water.
- Assumes the sugar is already metal-bound; how much sugar is bound in real food (competition with proteins, amino acids, phosphate) is not addressed.
- Does not measure the amount of oxidation; that needs the electron-transfer step, rates, and lab measurements.

## Implications / next steps
- Metals are a lever for minimising oxidation: forms or ingredients that keep Cu and Fe from binding sugars (chelation), plus antioxidants and low oxygen.
- Because Fe(III) primes far more strongly than Fe(II), oxygen exposure (which converts Fe(II) to Fe(III)) matters doubly.
- Open question: do the chelated mineral forms used in pet food (for absorption) also block sugar binding during processing?
- Step 2 candidates: electron transfer from the primed sugar to the metal (quantum-relevant); enolisation (C–H proton) route; literature review first (e.g., McGill work on Fe complexes of Maillard enediols).
- For future runs: request a higher CPU quota (32–48), use a cheaper frequency method, run key structures first.
