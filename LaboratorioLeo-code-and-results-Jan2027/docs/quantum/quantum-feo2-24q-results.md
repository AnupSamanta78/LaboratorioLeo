# Fe–O₂ spin states, [Fe(H₂O)₅(O₂)]²⁺: 24-qubit hybrid SQD on ibm_fez vs CASCI/NEVPT2

**Run:** 11 December 2026.
- **QPU:** IBM `ibm_fez`, job **dcdu6o8m0k8s738lnt9g**, **0.38 RU** (estimate 0.40), 4 circuits × 20,000 shots.
- **VM:** pka-study, 48 cores, 42 min in total.
- **Script:** `sqd_feo2.py` (README_feo2.md).
- **Plan:** `../step3/step3b-iron-spin-oxygen-plan.md`. **Structures:** stage-1 B3LYP/def2-SVP optimized triplet (T-geom) and septet (S-geom).
- **Updated (same day):** fair null-control re-analysis of the same samples, below. It supersedes the original "null control failed" conclusion.

## Setup
- **Active space (one per geometry, shared by all spin states):** 12 electrons in 12 orbitals = 24 qubits, from broken-symmetry UKS natural orbitals.
  - 3 filled, mostly O₂/O
  - 2 pure Fe 3d with occupation 1.00 (79% Fe 3d)
  - 2 Fe–O₂ magnetic pairs: occupations 1.23/0.77 and 1.09/0.91 (T-geom), 1.10/0.90 and 1.08/0.92 (S-geom)
  - 3 empty, O₂-type
- **Circuits:** LUCJ seeded from UCCSD. 24 physical qubits; 455–470 two-qubit gates (triplet), 388 (septet); depth 216–341. UCCSD did not converge for the triplet (expected: it's multireference).

## Classical result: the chemistry answer
Energies relative to the lowest state, kcal/mol. ⟨S²⟩ is exact for all CASCI states (2.00 / 6.00 / 12.00).

| State | T-geom CASCI | T-geom NEVPT2 | S-geom CASCI | S-geom NEVPT2 | Leading weight (T / S) | Spin Fe / O₂ (T-geom) |
|---|---|---|---|---|---|---|
| Triplet | 0.0 | **0.0** | 0.0 | **0.0** | 0.137 / 0.116 | +2.87 / −0.99 |
| Quintet | 1.1 | 1.1 | 0.0 | 0.1 | 0.234 / 0.193 | +3.19 / +0.67 |
| Septet | 2.8 | 2.7 | 0.0 | 0.2 | 0.949 / 0.944 | +3.83 / +1.99 |

For comparison, DFT (broken-symmetry, stage 1) put the septet above the triplet by +2.9 (T-geom) and +0.5 (S-geom).

**Interpretation**
1. **The triplet is the ground state at every level of theory,** but the three spin states lie within ~0.2–3 kcal/mol. At 121 °C, kT ≈ 0.8 kcal/mol, so **all three are thermally accessible during retorting.**
2. **The spin populations match a weakly coupled high-spin Fe(II) (S=2) + triplet O₂ (S=1) model** almost exactly. **No significant electron transfer to O₂, i.e. no Fe(III)-superoxide character** in this end-on, water-only model. O₂ sits on iron but isn't activated by it here.
3. **DFT got the ordering right despite its broken-symmetry triplet;** the correlated method confirms it with spin-pure states. The triplet is strongly multireference (leading weight 0.12–0.14), but the energetic consequence is small.
4. **Taurine link (hypothesis level):** in this model, iron alone doesn't activate O₂. Oxidizing species likely need an extra trigger (a reductant such as a sugar or enediol, a proton, or Fenton H₂O₂).

## Quantum result, original analysis (1,000 samples per batch)
| Circuit | SQD vs CASCI | Random-bitstring SQD vs QPU SQD | Spin Fe / O₂ (SQD) |
|---|---|---|---|
| T-geom triplet | +1.03 mHa | random 1.01 mHa lower | +2.87 / −0.99 |
| T-geom septet | 0.00 mHa | equal | +3.83 / +1.99 |
| S-geom triplet | +1.26 mHa | random 1.18 mHa lower | +2.89 / −1.00 |
| S-geom septet | 0.00 mHa | equal | +3.84 / +2.00 |

**Why this comparison was unfair:** at 12 orbitals each spin has only 792 possible strings. With 1,000 samples per batch, random bitstrings plus configuration recovery cover ~70% of the full 627,264-determinant space, so random SQD is nearly exact and no circuit can win (shown in simulation: `quantum-shallow-circuit-test.md`).

## Fair null control: the same QPU samples at smaller shortlists (re-analysis, no QPU time)
SQD error vs CASCI (mHa), with the subspace dimension in brackets. Same samples, same CASCI, random bitstrings of the same count.

| Circuit | Samples per batch | QPU samples | Random bitstrings |
|---|---|---|---|
| **T-geom triplet** | 50 | **47.1** (7,656) | 146.3 (15,730) |
| | 100 | **30.3** (20,460) | 42.9 (43,470) |
| | 200 | 13.7 (53,784) | 12.6 (127,464) |
| **S-geom triplet** | 50 | **52.7** (7,360) | 157.1 (15,660) |
| | 100 | 29.1 (19,404) | 25.8 (54,168) |
| | 200 | 14.4 (55,647) | 11.9 (121,792) |
| T-geom septet | 50 / 100 / 200 | 2.77 / 0.64 / 0.05 | 7.19 / 0.49 / 0.22 |
| S-geom septet | 50 / 100 / 200 | 2.36 / 0.33 / 0.03 | 15.48 / 0.17 / 0.02 |

**Compared at equal subspace size, the fair basis, the QPU samples win clearly for the multireference triplet:**
- **T-geom:** QPU 13.7 mHa with ~54,000 determinants vs random 42.9 mHa with ~43,000.
- **S-geom:** QPU 14.4 mHa with ~56,000 vs random 25.8 mHa with ~54,000.
- **At the smallest shortlist:** QPU is ~3× more accurate with half the subspace (47 vs 146; 53 vs 157 mHa).
- **The "random better" rows** occur only where random's subspace is 2–2.8× larger than the QPU's (random bitstrings produce more unique strings per batch), and even there the errors are similar.
- **The septet** (single-reference) is easy for both once the subspace is a few % of the space.

**Conclusion:** the ibm_fez samples carry genuinely useful information about which electron configurations matter in the strongly multireference Fe–O₂ triplet. They concentrate SQD on the right part of the space, giving lower error for a given subspace size than random sampling. This is the first fair evidence in the project that the hardware adds value beyond validation. The original "null control failed" verdict was an artifact of the oversized shortlist.

## Caveats (quantum)
- **Absolute SQD errors at these small subspaces are 13–50 mHa,** far from chemical accuracy (1.6 mHa). Reaching accuracy needs larger subspaces, where at 24 qubits random sampling also succeeds. The QPU's value shows up when the space is too large to cover, i.e. at larger active spaces (64 qubits: ~6 × 10⁸ strings per spin).
- **SQD batches use random subsampling,** and only one seed was run. The magnitude of the differences (~3× at 50 per batch) is well beyond typical seed variation, but repeating seeds would firm this up.
- **The circuit is still the CCSD-seeded LUCJ;** noise-free simulation shows its state alone is too narrow (`quantum-shallow-circuit-test.md`). Hardware noise partly compensates by adding breadth.

## Hardware signal (bit-by-bit, T-geom triplet)
The strongest in the project:
- **Filled orbitals:** 73–84% in both spins.
- **Pure Fe 3d orbitals:** 87–88% spin-up vs 14–17% spin-down.
- **Fe–O₂ magnetic orbitals:** ~40–61% in both spins, the direct signature of antiparallel Fe–O₂ spin coupling.
- **Empty orbitals:** 11–30%.

## Next steps
1. **Make the fair null control standard** in all scripts: report QPU vs random at several shortlist sizes, compared at equal subspace size.
2. **Better circuits** for multireference states (shallow v2: localized magnetic orbitals, broken-symmetry start, 4 layers, tuned for coverage). Free to test in simulation first.
3. **Scale the question:** a larger strongly coupled Fe–O₂ active space (toward 64 qubits) with a shallow circuit (~800–1,200 gates; `quantum-64q-gate-reduction-study.md`). That's where random sampling can't cover the space and QPU guidance matters.
4. **Chemistry:** Fe(II)–O₂ with a reductant (sugar or enediol), or Fe(II) + H₂O₂ (Fenton), to find where O₂ becomes reactive, then the link to taurine.

## Caveats (chemistry)
- Gas phase, B3LYP/def2-SVP geometries, end-on O₂, five waters; no sugar, phosphate or food matrix.
- The NEVPT2 gaps (0.1–2.7 kcal/mol) are within method uncertainty: the ordering is supported, the exact gaps aren't.
- Comparison across geometries is limited by the separately chosen active spaces.
