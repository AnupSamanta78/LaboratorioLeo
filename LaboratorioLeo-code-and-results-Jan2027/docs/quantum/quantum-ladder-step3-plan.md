# Step 3 plan: 64-qubit quantum calculation of the copper step, with error suppression (quantum ladder, rung 3)

**Drafted:** 8 December 2026. **Updated** the same day: the run is now 64 qubits with error suppression (it was 52).
- **Website roadmap:** Step 3. The wording is being rewritten, because "quantum model" is inaccurate. What grows from rung to rung is the active space: the electrons and orbitals the QPU handles.
- **Builds on:** `quantum-ladder-32q-results.md` (rung 2) and the 20-qubit run (rung 1).
- **Code:** `sqd_cu_52q.py` (handles any size with `--ncas`) and `README_52q.md`, for GitHub `AnupSamanta78/LaboratorioLeo`.

## Question
At 64 qubits, well past the size where an exact classical answer is practical, does the QPU-derived (SQD) result still:
1. reproduce the barrier of the copper glyoxal-route step,
2. show the sugar → copper electron transfer, and
3. beat a pure-noise control?

## Why copper again (and not iron yet)
The ladder is only meaningful if one thing changes per rung. Keeping the copper reactant and transition state from Step 2.1 means that only the active-space size and error suppression change from rung 2. Two directions come next once this rung is settled: iron(III), which is high-spin d⁵ and more multireference, and copper or iron oxidizing taurine directly.

## Design
- **Structures:** Step 2.1 copper R and TS, [Cu(II)(H₂O)₂(sugar-O3⁻)]⁺ doublet. Unchanged.
- **Active space:** 31 electrons in 32 orbitals = **64 qubits**, from UKS natural orbitals (B3LYP/def2-SVP, gas phase). Rung 2 used 15e/16o and rung 1 used 9e/10o.
- **Circuit:** LUCJ (ffsim, from UCCSD amplitudes), one repetition, heavy-hex-friendly interactions.
- **Error suppression (new):** dynamical decoupling (XpXm) plus gate and measurement twirling, through the SamplerV2 options (`--suppress`). There is no ZNE or PEC, because those act on expectation values and SQD needs raw samples. Error-correction codes aren't available at useful scale on current hardware.
- **Shots:** 50,000 per structure.
- **Post-processing:** SQD (qiskit-addon-sqd) with configuration recovery, 2,000 samples per batch on the VM.
- **Classical reference:** DMRG (block2). Fiedler ordering, bond dimensions 250 → 500 → 1,000 → 1,500, extrapolated against the discarded weight, with an error bar. Exact CASCI is impossible at this size.
- **Null control:** SQD on uniformly random bitstrings, same count.

## Feasibility, measured in the workspace (8 Dec 2026, simulated ibm_fez)
| | Rung 2 (32 qubits) | 52 qubits (considered) | **Rung 3 (64 qubits, chosen)** |
|---|---|---|---|
| Physical qubits | 32 | 53–55 | 67 |
| Depth after transpiling | ~470–490 | ~1,117–1,126 | 1,258–1,674 |
| Two-qubit gates | 832–885 | 2,611–2,735 | 4,230–4,371 |
| Shots per structure | 10,000 | 20,000 | 50,000 |
| Estimated QPU time | ~8 s | ~15 s | **~38 s (~0.63 RU)**, capped at 150 s |
| Classical reference | CASCI, ~30 min | DMRG, ~4–6 h (est.) | DMRG, ~8–12 h (est.) |

- **QPU allowance:** 3.3 RU left (8 Dec 2026). The run uses about 0.6 RU, and the cap limits it to 2.5 RU at worst.
- **DMRG reference code:** tested against exact CASCI on NH₂ (9e/10o). Energy, spin density matrices and leading-determinant weight all matched.
- **End-to-end test at 16 qubits:** passed. That includes local sampling, the DMRG reference and the null control.
- **Suppression options:** validated against the SamplerV2 options schema in the dry run.

## Null control (to revisit later)
At 16 qubits, SQD on random bitstrings also recovered the exact answer. A close SQD-vs-reference match therefore doesn't by itself show that the QPU samples carried information. Rungs 1–2 didn't include this control. Anup decided on 8 Dec to address it later; the command for the rung-2 samples is in `README_52q.md`.

## Main risk
About 4,300 two-qubit gates is roughly 5× rung 2. Suppression and configuration recovery are the defenses, and whether they're enough is the open question this rung answers.

## Success criteria (set before the run)
| Outcome | Criterion |
|---|---|
| Barrier reproduced | SQD barrier within 1 kcal/mol of DMRG |
| Electron transfer reproduced | Spin on Cu at the TS within 0.05 of DMRG; R → TS drop on Cu clearly visible |
| QPU carries signal | QPU-derived SQD energy below the random-bitstring control by more than 0.5 mHa for both R and TS |
| Honest negative | If the null control matches, report it as the depth limit of this circuit design, not a failure of the chemistry |

## Budget
- **QPU:** ~0.63 RU estimated; cap 150 s.
- **VM:** ~8–12 h for DMRG + SQD at 32 orbitals (~$20–30 at $2.33/h).
- **Workspace:** dry runs and tests done at no cost.

## Run order
1. **On the Mac, run `--dry-run --backend ibm_fez --ncas 32 --shots 50000 --suppress`** for the real-backend estimate. Agree on it before submitting.
2. **On the Mac, run `--qpu`** with the same options, then save `sqd64_result_qpu_samples.npz`.
3. **On the VM, run `--samples … --ncas 32 --reference dmrg --null-control`** for the reference, analysis and verdict.
4. **Write `quantum-ladder-64q-results.md` and update website Step 3** with the new wording.

## Framing
This rung tests whether the hybrid workflow holds at a size where exact classical checks are no longer practical. It is not quantum advantage: DMRG still reaches a near-exact answer at 32 orbitals, at higher classical cost. The QPU's role stays narrow. It handles the one step classical shortcuts are least reliable for, the electron moving from sugar to metal, inside a classical pipeline.
