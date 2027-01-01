# Quantum ladder rung 3: 64-qubit SQD of the copper glyoxal-route step (C_Cu)

**Status (10 Dec 2026):** QPU run done. DMRG reference done. SQD post-processing and the null control were **stopped on purpose** before finishing, to save VM cost, because the hardware samples were already shown to carry no signal (see below).
- **Plan:** `quantum-ladder-step3-plan.md`
- **Previous rung:** `quantum-ladder-32q-results.md`

## Run record
- **QPU job:** **dccm3mahqbjc73acluug** on IBM `ibm_fez` (Heron, 156 qubits), submitted from Anup's Mac on 9 Dec 2026.
- **Circuits:** 2 (reactant R, transition state TS). LUCJ, 31 electrons in 32 orbitals = 64 qubits.
- **Real-backend dry run:** 68–74 physical qubits, depth 1,091–1,682, 3,712–4,153 two-qubit gates. Estimate ~0.61 RU, cap 150 s.
- **Shots:** ~50,000 per circuit. With twirling on, IBM split each circuit into 32 randomized versions of 1,563 shots (32 × 1,563 = 50,016). The job page's "Shots" field shows 1,563, which is per version.
- **Error suppression:** dynamical decoupling (XpXm) plus gate and measurement twirling.
- **Script:** `sqd_cu_52q.py --ncas 32`.

## Hardware signal: bit-by-bit outcomes (reactant circuit)
Share of shots in which each qubit read 1. Occupied orbitals should read ~100% and empty ones ~0% in an ideal run.

| Job | Qubits | Two-qubit gates | Occupied orbitals | Empty orbitals | Gap |
|---|---|---|---|---|---|
| dc9hv7i47qes73bjlqc0 | 20 | (rung 1) | ~57–79% | ~14–40% | ~45 points |
| dcbbiuko36ts73d5f540 | 32 | ~830–885 | ~49–70% | ~25–48% | ~25 points |
| **dccm3mahqbjc73acluug** | **64** | **~3,700–4,150** | **~50%** | **~50%** | **0** |

**At 64 qubits the output is indistinguishable from random, qubit by qubit.** Full-bitstring view: nearly every outcome appeared once, with at most ~8 repeats in 50,000 shots, so only a trace of non-random structure remains.

**Most likely cause:** accumulated gate error at ~4,000 two-qubit gates (~5× rung 2), despite suppression. An uncorrected measurement-twirl flip would also produce flat 50% bars. This is considered unlikely (SamplerV2 is expected to undo the flips) but hasn't been formally ruled out.

**Side result:** the 20- and 32-qubit charts show real hardware signal, so the rung 1–2 agreement with exact CASCI isn't purely an artefact of SQD's classical post-processing. The formal null control on those samples is still to do.

## DMRG reference (block2, Fiedler ordering, VM pka-study, 48 cores)
| | Reactant | Transition state |
|---|---|---|
| M=250 (Ha) | −2131.545403 (dw 6.99e-5) | −2131.446737 (dw 2.61e-4) |
| M=500 | −2131.554747 (dw 5.70e-5) | −2131.457012 (dw 1.27e-4) |
| M=1000 | −2131.561679 (dw 4.26e-5) | −2131.463484 (dw 6.53e-5) |
| M=1500 | −2131.564866 (dw 3.54e-5) | −2131.466063 (dw 4.32e-5) |
| Extrapolated | **−2131.581598 ± 3.35 mHa** | **−2131.470625 ± 0.91 mHa** |
| Leading-determinant weight | 0.834 | 0.789 |
| Singly occupied natural orbital | 1.019 | 1.026 |

- **Wall time:** ~2.6 h for both structures (much faster than the 8–12 h estimate).
- **Multireference character is moderate,** consistent with the 20- and 32-qubit rungs.
- **The reactant isn't fully converged** (still falling ~3 mHa per step), hence the larger error bar.

## Caution: the 64-qubit active-space barrier isn't usable
- **TS − R** from DMRG is ~62 kcal/mol (M=1500) to ~70 kcal/mol (extrapolated), against 35.4 (20 qubits) and 32.3 (32 qubits).
- **The likely cause is unbalanced active spaces.** The 32 natural orbitals were picked separately for R and TS, by occupation. Their character differs (Cu 3d shares in the log), and the reactant's space recovers more correlation (+0.256 Ha vs 32 qubits) than the TS's (+0.196 Ha). That inflates the gap.
- **Don't quote a 64-qubit barrier.** A future large-active-space run needs a matched orbital selection for R and TS (e.g. AVAS or orbital mapping between structures) and full DMRG convergence.

## Conclusions
1. **Depth limit found.** On ibm_fez, this LUCJ circuit design carries chemical signal at ~850 two-qubit gates (32 qubits) but none at ~4,000 (64 qubits), even with error suppression. This is the "honest negative" outcome defined in the plan.
2. **No 64-qubit SQD verdict.** It was deliberately not completed. The bit-by-bit data already show the samples carry no usable signal.
3. **The copper–sugar step is classically well handled.** It is only moderately multireference at every size tested, so scaling quantum effort on this reaction adds noise without new insight.
4. **Next direction (Anup, 10 Dec):** point the hybrid workflow at chemistry where classical shortcuts are least reliable, starting with iron(III) and iron + oxygen (Fenton), at sizes where today's hardware carries signal (~20–32 qubits). Optionally, run a 40–48-qubit probe with fewer operations or on Nighthawk to map where the signal fades.

## Cost
- **QPU:** ~0.6 RU from the Open Plan (3.3 RU available beforehand).
- **VM:** ~12 h idle overnight on 9–10 Dec (~$20–30), plus ~9 h for this run (~$21).
- **Mac:** a 9-hour single-core SQD attempt, abandoned.

## Lessons
- Save raw samples before slow post-processing (now built into the script).
- Run SQD at ≥48 qubits on the VM, not on a laptop (single-core, no OpenMP on macOS).
- Look at bit-by-bit outcomes on the IBM job page first. It's a free, immediate check for hardware signal.
- Run a dry run on a real backend before every QPU submission (done; estimate 0.61 RU).
