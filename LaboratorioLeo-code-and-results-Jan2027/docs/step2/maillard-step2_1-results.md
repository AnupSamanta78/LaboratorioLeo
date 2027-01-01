# Maillard Step 2.1 results: how fast do copper/iron-primed sugars break into reactive fragments?

Completed: 5 December 2026 (Google Cloud VM `pka-study`, n2-standard-48, project `laboratorioleo`; quantum check on IBM Quantum `ibm_fez`)
Builds on: `../step1/maillard-step1-metal-pka-results.md`. Benchmarks: `maillard-step2-benchmarks.md`. Run log and costs: `maillard-step2-progress.md`.

## Question
Once Cu(II) or Fe(III) has primed the sugar (Step 1), how readily does it break into the reactive fragments glyoxal (GO) and methylglyoxal (MGO)? Food-side chemistry only (retention, not bioavailability in the dog).

## Method (classical, plus a quantum check)
- Model sugar: glyceraldehyde (as Step 1). Relevant to meat: ~50% of methylglyoxal in heated pork comes from triose-phosphate fragmentation (J Agric Food Chem, doi 10.1021/acs.jafc.1c06835).
- B3LYP/def2-SVP, density fitting, IEF-PCM water (PySCF + geomeTRIC). Per reaction: optimise reactant -> relaxed scan of the reacting bond(s) -> transition-state (TS) search with analytic PCM Hessian -> product -> PCM frequencies. Quasi-RRHO free energies at 25 C and 121 C; transition-state theory rates.
- "Verified TS" = exactly one imaginary frequency with the motion on the reacting atoms. Otherwise the highest scan point (electronic energy) is reported as an upper-bound estimate along the chosen path.
- Three routes x three cases (no metal, Cu(II)(H2O)2, high-spin Fe(III)(H2O)4):
  - **C, glyoxal route:** retro-aldol C2-C3 split of the O3-alkoxide (the Step 1 deprotonated sugar) -> formaldehyde + glycolaldehyde enolate (glyoxal precursor).
  - **A2, first step of breakdown (enolisation):** HPO4(2-) removes the C2-H proton -> enediolate.
  - **B2, MGO route:** enediolate loses OH (H2PO4- protonates the leaving group) -> enol of methylglyoxal.
- Design history: v1 used a single water to shuttle protons. That forced a proton onto the metal-bound oxygen (route A) and effectively created free hydroxide at pH 6.5 (route B); those barriers were discarded. v2 uses phosphate, present in wet food and known to drive fragment formation (benchmarks A2, A5). The v1 water-only enolisation (A_none, 40.0 kcal/mol at 121 C, verified) is kept as an uncatalysed baseline.
- Iron-phosphate runs used looser convergence for reactant/scan/product only (cost control); TS searches and frequencies stayed strict.

## Results (free-energy barriers at 121 C, kcal/mol, measured from the pre-assembled complex)
| Route | No metal | Cu(II) | Fe(III) |
|---|---|---|---|
| C, glyoxal route | no peak: energy rises steadily to +10.3 at 3.3 A (scan) | **16.2** (verified) | **13.9** (verified) |
| A2, phosphate removes C-H | **8.0** (verified; reaction +6.0) | **15.4** (verified; reaction -13.0)* | <=11.5 (scan only; not verified)* |
| B2, OH loss -> MGO enol | **7.0** (verified; reaction -11.2) | <=9.2 (scan only; reaction -30.9) | uphill: reaction +12.5; scan maximum +45.7 (not verified)* |
| A, water-only enolisation (v1 baseline) | **40.0** (verified) | - | - |

\* Soft values: A2_Cu reactant drifted during optimisation; A2_Fe3 reactant had 2 imaginary modes and no genuine TS was found; B2_Fe3 reactant had 1 imaginary mode and the TS check failed. Treat as estimates.

### Resting-state view of the glyoxal route (approximate)
Counting the cost of deprotonating the sugar from Step 1 pKa values (pH ~6.5): no metal ~14-15 (pKa 17.2) + >=10 split = **>=25**; Cu(II) ~0 (pKa 1.0) + 16.2 = **~16**; Fe(III) ~0 (pKa 0.2) + 13.9 = **~14**. Both metals make the glyoxal route ~9-11 kcal/mol easier, roughly 10^4-10^5 times faster at 121 C, excluding the (uncalculated) cost of the metal binding the sugar. The full resting-state correction for all routes (calibrated C-H acidity and phosphate pKa) is still to be done; until then, A2 values across metals are not directly comparable (different complex charges).

## Electron transfer: the metals oxidise the sugar
Mulliken spin on the metal (DFT, from the frequency stage; Cu(II) intact ~0.6, Fe(III) high spin ~4.2-4.4):
| Reaction | Reactant -> TS -> Product |
|---|---|
| C_Cu | 0.58 -> 0.44 -> 0.16 |
| A2_Cu | 0.64 -> 0.60 -> 0.23 (copper-enediolate product already largely Cu(I) + radical) |
| B2_Cu | 0.17 -> 0.17 -> 0.66 (starts from the copper-enediolate: already reduced) |
| C_Fe3 | 4.18 -> 4.05 -> 3.89 |
| A2_Fe3 / B2_Fe3 | 3.84-3.89 throughout |

**Quantum-validated check (C_Cu):** active space 9 electrons / 10 orbitals (20 qubits) from UKS natural orbitals (gas phase); exact CASCI vs SQD (LUCJ circuit from UCCSD amplitudes; qiskit-addon-sqd) on **ibm_fez, job dc9hv7i47qes73bjlqc0** (20,000 shots per structure).
| | CASCI (exact) | SQD from ibm_fez | Error |
|---|---|---|---|
| Reactant energy (Ha) | -2131.277743 | -2131.277708 | 0.04 mHa |
| TS energy (Ha) | -2131.221320 | -2131.221286 | 0.03 mHa |
| Spin on Cu / sugar, reactant | 0.76 / 0.20 | 0.76 / 0.20 | - |
| Spin on Cu / sugar, TS | 0.09 / 0.89 | 0.09 / 0.89 | - |
Multireference character (1 - leading determinant weight): reactant 0.11, TS 0.19 -> moderate; supports the DFT barrier. Raw hardware bit occupations showed the correct pattern under heavy noise (occupied orbitals 57-79% vs ideal ~100%); SQD configuration recovery removed it. At 20 qubits the exact match partly reflects the small problem size: this is **quantum validation of the workflow, not quantum advantage**.

## Conclusions
1. **Both metals strongly accelerate the glyoxal route** (verified TS for Cu and Fe), consistent with Step 1's finding that both prime the sugar. Strongest result.
2. **The metals oxidise the sugar.** Across routes and methods (DFT spin populations; quantum-validated active space; ibm_fez-derived wavefunction), the unpaired spin moves from the metal onto the sugar: an electron moves from sugar to metal. The copper-enediolate is oxidised almost on formation. This is the oxidative core of metal-driven Maillard damage.
3. **Enolisation needs a catalyst:** water alone 40 kcal/mol (effectively never); phosphate 8.0 (within the complex). Phosphate is a candidate process lever.
4. **For MGO, the first step is the bottleneck** without metal and with copper (OH loss: 7.0 no metal, <=9.2 Cu). (Correction to an earlier interim note: copper does not make OH loss barrierless; the scan rises to +9.2 before falling.)
5. **Copper and iron may steer differently (hypothesis):** with Fe(III), OH loss to the MGO enol is uphill (+12.5) and costly along the scanned path, consistent with benchmark A4 (iron lowered MGO at pH 7.5, 121 C). Iron may disfavour MGO and favour the oxidative/glyoxal path, while copper permits both. Soft; needs confirmation.

## Implications / levers (to be tested)
- Keep Cu/Fe from binding sugars: chelation; mineral form.
- Limit oxygen: if Cu(I) must be re-oxidised to Cu(II) to strike again, oxygen sustains catalytic turnover; Fe(II) -> Fe(III) also needs oxygen.
- Phosphate level/form: switches on enolisation.
- Antioxidants that intercept the sugar radical.

## Caveats
- Glyceraldehyde is a small model sugar; implicit water; ~+/-3 kcal/mol uncertainty (more for charged iron complexes); doubly charged phosphate is a known PCM weak spot (A2_none reaction +6 vs ~+13 expected from pKa values).
- Barriers are from pre-assembled complexes; resting-state correction and metal-sugar binding free energies not yet included.
- Soft values (marked *) need strict re-optimisation before publication (~half a day VM, ~$25-35).
- Not modelled: Fe(II)/oxygen (Fenton) route; final oxidation of glycolaldehyde to glyoxal.
- Lipid oxidation is a second source of GO/MGO in meat (literature); this step covers the sugar route only.

## Compute record
- VM: ~125-135 h of n2-standard-48 (~$2.33/h) across v1, Phase 1 and Phase 2; Step 2.1 total ~$290-320, mostly covered by the $300 free-trial credit (account upgraded to paid).
- Problems met: duplicate run launch (overwrote logs; use `grep -a`), auto-stop watcher matching itself (fixed with `[r]un_` pattern), disk full from scratch files when two frequency jobs ran together (run large Hessian jobs one at a time; 50 GB disk).
- QPU: one ibm_fez job (two circuits, 20,000 shots each), well within the Open Plan allowance.

## Next
- Resting-state corrections (workspace, no VM cost).
- Step 2.2: what the fragments attack - taurine vs lysine (with arginine/cysteine competition), including malondialdehyde from lipid oxidation. Plan: `maillard-step2_2-plan.md`.
- Quantum scaling ladder (copper 32 qubits next) toward larger active spaces.
