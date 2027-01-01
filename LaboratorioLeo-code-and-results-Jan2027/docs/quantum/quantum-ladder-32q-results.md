# Quantum ladder rung 2: 32-qubit SQD of the copper glyoxal-route step (C_Cu)

**Run:** 7 December 2026, on IBM `ibm_fez`, job **dcbbiuko36ts73d5f540**. It was submitted from Anup's Mac.
- **Exact classical check:** the night of 7–8 December on the VM pka-study. It reused the saved QPU samples (`--samples`) and took about 30 minutes in total.
- **Script:** `sqd_cu_32q.py`.
- **Structures:** the Step 2.1 copper reactant (R) and transition state (TS). These are the same structures as the 20-qubit run, job `dc9hv7i47qes73bjlqc0`.

**Setup**
- **Active space:** 15 electrons in 16 orbitals, built from UKS natural orbitals (B3LYP/def2-SVP, gas phase). That is 32 qubits, up from 9e/10o and 20 qubits.
- **Circuit:** LUCJ, built with ffsim from UCCSD amplitudes. After transpiling, it has depth about 470–490 and 832–885 two-qubit gates.
- **Shots:** 10,000 per structure.
- **Post-processing:** SQD with qiskit-addon-sqd: 1000 samples per batch, 3 batches.
- **Exact reference:** CASCI, about 1.5 × 10⁸ determinants.
- **QPU time:** dry-run estimate about 8 s (0.14 RU), capped at 120 s. Results came back about 25 s after submission.

## Results
| | CASCI (exact), Ha | SQD (from ibm_fez), Ha | SQD error |
|---|---|---|---|
| Reactant | −2131.325671 | −2131.323186 | 2.48 mHa |
| Transition state | −2131.274120 | −2131.271278 | 2.84 mHa |
| TS − R (kcal/mol) | **32.3** | **32.6** | **0.3 kcal/mol** |

**Where the unpaired electron sits (Mulliken spin population)**

| | Exact: on Cu / on sugar | QPU-derived: on Cu / on sugar |
|---|---|---|
| Reactant | 0.75 / 0.21 | 0.75 / 0.21 |
| Transition state | 0.18 / 0.80 | 0.17 / 0.81 |

**Multireference character** (1 − leading determinant weight): reactant 0.129, TS 0.165. This is moderate, and the TS is not much more multireference than the reactant, which supports the DFT barrier.

## Interpretation
1. **The barrier is accurate:** the QPU-derived value is within 0.3 kcal/mol of the exact one, well inside chemical accuracy (1 kcal/mol).
2. **The electron transfer is reproduced exactly:** spin populations match to within 0.01. The sugar → copper electron transfer (sugar oxidation) holds in a model 60% larger than the 20-qubit one.
3. **Absolute errors grew,** from 0.03–0.04 mHa at 20 qubits to about 2.5–2.8 mHa at 32 qubits. That is just above chemical accuracy in absolute terms, and it is expected: the space is about 3,000× larger and the circuits are noisier. The errors are nearly equal for R and TS, so they cancel in the barrier.
4. **Framing:** at 32 qubits the exact answer is still classically computable, as this check shows. This rung **validates the workflow at a larger size; it is not quantum advantage.** The next rungs, toward 50+ qubits, are where exact classical checks become impractical.

## Comparison with the 20-qubit rung
| | 20 qubits (9e/10o) | 32 qubits (15e/16o) |
|---|---|---|
| SQD error, R / TS | 0.04 / 0.03 mHa | 2.48 / 2.84 mHa |
| Barrier, exact vs SQD | 35.4 vs 35.4 kcal/mol | 32.3 vs 32.6 kcal/mol |
| Spin on Cu at the TS, exact vs SQD | 0.09 vs 0.09 | 0.18 vs 0.17 |
| Multireference, R / TS | 0.11 / 0.19 | 0.13 / 0.17 |
