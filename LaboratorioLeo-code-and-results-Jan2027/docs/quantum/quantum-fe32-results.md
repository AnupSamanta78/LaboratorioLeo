# Iron(III) glyoxal-route step (C_Fe3): 32-qubit hybrid SQD on ibm_fez

**Run:** 10 December 2026.
- **QPU:** IBM `ibm_fez`, job **dcdientorb1c738sgmv0**, **0.21 RU** (estimate 0.23).
- **Analysis:** VM pka-study, 48 cores, 54 min including CASCI, SQD and the null control.
- **Script:** `sqd_fe_32q.py` (README_fe32.md).
- **Structures:** Step 2.1 optimized C_Fe3 reactant (R) and transition state (TS), [Fe(III)(H₂O)₄(sugar-O3⁻)]²⁺, high-spin sextet (5 unpaired electrons).
- **Related:** `quantum-ladder-32q-results.md` (copper, same size), `quantum-ladder-64q-results.md`.

## Setup
- **Active space:** 15 electrons in 16 orbitals = 32 qubits, from UKS natural orbitals (B3LYP/def2-SVP, gas phase). That's 5 doubly occupied orbitals, the 5 singly occupied ones (Fe 3d 66–79%) and 6 empty ones. Alpha 10 / beta 5.
- **Circuit:** LUCJ (ffsim, UCCSD amplitudes), 33 physical qubits, depth 472–480, 837–853 two-qubit gates. No error suppression, so it's comparable with the copper 20/32-qubit jobs.
- **Shots:** 20,000 per structure.
- **Post-processing:** SQD (qiskit-addon-sqd), 1000 samples per batch, 3 batches.
- **Exact reference:** CASCI. Null control: SQD on uniformly random bitstrings.

## Hardware signal (bit-by-bit outcomes, reactant)
| Bits | Ideal | Measured |
|---|---|---|
| 0–9 (alpha, occupied) | ~100% | ~52–69% (avg ~59%) |
| 10–15 (alpha, empty) | ~0% | ~44–50% (avg ~46%) |
| 16–20 (beta, occupied) | ~100% | ~48–58% (avg ~53%) |
| 21–31 (beta, empty) | ~0% | ~33–48% (avg ~38%) |

The staircase is present but faint: a gap of ~13–15 points, against ~25 for copper at 32 qubits and ~45 at 20 qubits, at the same circuit size.

## Results
| | CASCI (exact), Ha | SQD (from ibm_fez), Ha | SQD error | SQD from random bitstrings, Ha |
|---|---|---|---|---|
| Reactant | −1906.549110 | −1906.547404 | 1.71 mHa | −1906.545726 |
| Transition state | −1906.503654 | −1906.501710 | 1.94 mHa | −1906.501008 |
| **TS − R (kcal/mol)** | **28.5** | **28.7** | **0.2** | 28.1 |

**Null control: passed.** QPU samples give lower (better) energies than random bitstrings, by 1.68 mHa (R) and 0.70 mHa (TS). Both exceed the 0.5 mHa criterion. This is the first formal confirmation in the ladder that the hardware samples carry usable information.
- **Honest caveat:** random bitstrings also give a barrier within 0.4 kcal/mol of exact, because errors cancel between R and TS. The QPU's measurable contribution is in the absolute energies, not the barrier.

**Spin populations (total 5):**
| | Exact: Fe / sugar / waters | QPU-derived: Fe / sugar / waters |
|---|---|---|
| Reactant | 4.28 / 0.57 / 0.15 | 4.29 / 0.56 / 0.15 |
| Transition state | 3.89 / 0.99 / 0.12 | 3.89 / 0.99 / 0.12 |

- **Electron transfer reproduced:** spin on Fe drops by 0.40 from R to TS while spin on the sugar rises by 0.42. An electron moves from the sugar to the iron, i.e. iron oxidizes the sugar. This agrees with the DFT trend in Step 2.1 (4.18 → 4.05).

**Multireference character (1 − leading weight):** R 0.103, TS 0.165. That's moderate and almost the same as copper at 32 qubits (0.13 / 0.165). This corrects an earlier 20-qubit test on an unoptimized starting structure, which gave 0.08. **High-spin iron(III) on the sugar is no more multireference than copper**, so DFT is supported for this step.

## Copper vs iron at 32 qubits
| | Copper (dcbbiuko36ts73d5f540) | Iron (dcdientorb1c738sgmv0) |
|---|---|---|
| Two-qubit gates | 832–885 | 837–853 |
| Hardware signal gap | ~25 points | ~13–15 points |
| Barrier, exact vs SQD | 32.3 vs 32.6 | 28.5 vs 28.7 |
| SQD absolute error, R / TS | 2.48 / 2.84 mHa | 1.71 / 1.94 mHa |
| Electron transfer (metal spin, R → TS) | 0.75 → 0.17 (1 electron) | 4.29 → 3.89 (of 5) |
| Multireference, R / TS | 0.13 / 0.165 | 0.103 / 0.165 |
| Null control | not run | **passed** |

## Conclusions
1. **The hybrid workflow reproduces the exact answer for iron at 32 qubits:** the barrier to 0.2 kcal/mol, and the spin populations to 0.01.
2. **Iron oxidizes the sugar, as copper does,** confirmed by the exact, QPU-derived and DFT results.
3. **The QPU samples carry measurable signal** (null control passed), even with a faint hardware staircase.
4. **Classical methods handle this step:** it is only moderately multireference. For quantum to add more than validation, the target should be iron spin-state changes and iron + oxygen (Fenton), which need new DFT structures first.

## Caveats
- Gas-phase active space without dynamic correlation. CAS barriers aren't comparable with the DFT free-energy barrier (13.9 kcal/mol at 121 °C, in water).
- Small model sugar (glyceraldehyde); four explicit waters.
- One QPU run; device noise varies from day to day.
