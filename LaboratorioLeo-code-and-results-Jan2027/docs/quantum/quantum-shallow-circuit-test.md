# Shallow-circuit test and a fairer null control (Fe–O₂ triplet, 24 qubits, simulation)

**Date:** 11 December 2026, workspace (noise-free statevector simulation; no QPU, no VM). Runtime ~90 min.
- **Script:** `shallow_test.py`.
- **Problem:** [Fe(H₂O)₅(O₂)]²⁺ triplet, 12 electrons in 12 orbitals (24 qubits), nelec (7, 5), broken-symmetry natural orbitals. Idealized (unoptimized) structure, so absolute numbers differ from the VM run; the comparisons are what matter.
- **Exact (CASCI):** −1791.173437 Ha, leading weight 0.154 (strongly multireference). Full space: 627,264 determinants.

## Key finding: the 11 Dec null control was unfair at this size
At 12 orbitals each spin has only 792 possible strings. With 1,000 samples per batch, random bitstrings plus configuration recovery cover most of them, so the SQD subspace approaches **~70% of the full space** and random SQD is nearly exact. No circuit can beat that. **A fair null control compares sources at smaller shortlists** (subspace a few % of the full space). That's also the realistic regime at 64 qubits, where each spin has ~6 × 10⁸ strings.

## Circuits
| Circuit | State energy error | ⟨S²⟩ | Two-qubit gates (simulated ibm_fez) |
|---|---|---|---|
| Old: LUCJ seeded from UCCSD (as run on ibm_fez) | +98.4 mHa | 3.82 (not a triplet) | 504 (depth 312) |
| Shallow: 2 layers of neighbour-only orbital mixing + spin coupling + 2 layers; 47 parameters tuned by energy minimization with a spin penalty | +261.5 mHa | 2.00 | 233 (depth 188) |

## SQD error vs exact (mHa), by samples per batch (subspace dimension in brackets)
| Source | 50 | 100 | 200 | 400 | 1000 |
|---|---|---|---|---|---|
| Old, noise-free | 107.1 (390) | 106.3 (480) | 106.3 (480) | 106.3 (480) | 106.3 (480) |
| **Old, 50% random mixed in** (hardware-like) | **59.0** (13,098) | **27.9** (45,526) | **10.0** (130,272) | 1.5 (273,004) | 0.23 (423,701) |
| Shallow, noise-free | 261.5 (6) | 261.5 (6) | 261.5 (6) | 261.5 (6) | 261.5 (6) |
| Shallow, 50% random mixed in | 162.6 (15,996) | 67.9 (46,384) | 12.5 (127,968) | 1.6 (271,320) | 0.05 (430,335) |
| **Random only (null control)** | 147.5 (13,328) | 112.9 (49,476) | 18.1 (127,875) | 2.3 (275,910) | 0.08 (445,863) |

## Interpretation
1. **At fair shortlist sizes, the old circuit's samples beat random clearly:** 59 vs 148 mHa at 50 samples per batch, 28 vs 113 at 100, 10 vs 18 at 200, at the same subspace size. The circuit does point SQD at the important configurations. The 11 Dec "failure" was an artifact of 1,000 samples per batch.
2. **The circuit alone is too narrow:** noise-free, its samples span only ~480 determinants and SQD stalls at ~106 mHa. Mixed with randomness (as hardware noise does), it's much better. The circuit supplies the right configurations; randomness supplies breadth.
3. **My 2-layer shallow circuit failed.** Energy tuning drove it to an almost single-configuration triplet (6 determinants, +262 mHa). It's not expressive enough from this starting point. Plausible reasons: an Aufbau starting determinant in natural orbitals (the wrong spin pattern for an antiparallel Fe–O₂ state); too few layers; Fe and O₂ magnetic orbitals not adjacent; and tuning for energy rather than for configuration coverage.
4. **The old circuit is still the best of the three,** and it's only ~500 two-qubit gates at 24 qubits, but it wouldn't scale to 64 qubits (~4,000 gates).

## Next steps
1. **Re-analyse the real ibm_fez samples** (job `dcdu6o8m0k8s738lnt9g`) at 50–200 samples per batch, with the null control. That's the fair hardware test: no QPU time, ~30–40 min of VM.
2. **Shallow circuit, version 2 (free, workspace):** localized Fe and O₂ magnetic orbitals placed next to each other; a broken-symmetry starting determinant (Fe spins up, O₂ spins down); 4 layers; tuned for SQD coverage rather than energy alone.
3. **Change the null-control rule** in all scripts: report QPU vs random at several shortlist sizes, with the subspace dimension, not at a single fixed size.
