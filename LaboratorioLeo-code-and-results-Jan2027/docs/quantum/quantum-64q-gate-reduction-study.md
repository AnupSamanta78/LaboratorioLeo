# Getting a 64-qubit circuit under the noise limit: gate-count study (free, no QPU)

**Date:** 11 December 2026, workspace.
- **Backend:** simulated ibm_fez (FakeFez). For the fractional runs, RZZ/RX were added to the target with the CZ/SX error rates and durations as stand-ins.
- **Circuit:** 32 orbitals = 64 qubits, (16, 15) electrons, LUCJ (ffsim) with random parameters of the same shape as the real runs. Gate counts depend on circuit shape, not chemistry.
- **Why:** hardware signal was strong at ~470 two-qubit gates (Fe–O₂, 24 qubits), clear at ~850 (Cu/Fe–sugar, 32 qubits) and gone at ~4,000 (Cu, 64 qubits, even with DD + twirling). Target: ≤ ~1,000–1,500 two-qubit gates at 64 qubits.

## Results
| Circuit variant (64 qubits) | Two-qubit gates, CZ only | With fractional RZZ | Depth (CZ / fractional) |
|---|---|---|---|
| Full LUCJ, opposite-spin pairs every 4th orbital (as run on 9 Dec) | 4,465 | 4,400 | 1,760 / 1,228 |
| Opposite-spin pairs every 8th orbital | 4,173 | 4,111 | 2,310 / 1,466 |
| No opposite-spin pairs | 3,129 | 3,068 | 679 / 321 |
| **Spin-coupling part only (no orbital rotation)** | **367** | **299** | 105 / 75 |
| Orbital rotation with generator limited to near neighbours | 4,178–4,465 | 4,115–4,400 | — |
| **2 layers of neighbour-only orbital rotations, before and after** | **846** | **777** | 375 / 284 |
| **4 layers** | **1,185** | **1,117** | 353 / 271 |
| 8 layers | 1,995 | 1,927 | 585 / 452 |

(The real ibm_fez dry run on 9 Dec gave 3,712–4,153 gates for the full LUCJ, the same scale as FakeFez.)

## Findings
1. **Orbital rotations are ~92% of the gates.** The full orbital-mixing networks (one per spin, ~500 rotations each at 32 orbitals) dominate. The spin-coupling part is only ~300–370 gates.
2. **Fractional gates cut depth ~30%** (less idle time, so less decoherence) **but barely cut two-qubit gate count (−1.5%)**: each orbital rotation still needs two two-qubit operations. A useful supplement, not the fix.
3. **Sparser opposite-spin pairs save little** (−7%). Removing them entirely (−30%) would delete exactly the spin coupling the Fe–O₂ chemistry needs. Not acceptable.
4. **Truncating the orbital-rotation generator doesn't help:** the transpiler still builds the full network.
5. **Replacing the full orbital rotations with a few layers of neighbour-only rotations does.** 2 layers ≈ 780–850 gates, the same as the 32-qubit runs that carried signal. 4 layers ≈ 1,120–1,190 gates, within target.

## Trade-off and what it needs
- **Shallow neighbour-only rotations are less flexible than the full orbital rotation,** and their parameters can't be read straight from CCSD.
- **They would need to be optimized:** closed-loop SQD (Seelam et al., Fig. 2b, in the project files), or pre-optimized classically at smaller size.
- **Orbital ordering matters:** strongly coupled orbitals (Fe 3d with their O₂ π* partners) should sit next to each other so a few neighbour layers can connect them.
- **This is also the fix for the 11 Dec Fe–O₂ lesson,** where the CCSD-seeded circuit lost to random bitstrings: either way, better circuit parameters are the bottleneck, not hardware noise.

## Proposed next quantum experiment
A 64-qubit strongly coupled metal–oxygen active space with:
- 2–4 layers of neighbour-only orbital rotations around the LUCJ spin-coupling block
- fractional RZZ gates, plus dynamical decoupling
- parameters optimized in a closed loop (or classically at 24–32 qubits, then transferred)
- 20,000–50,000 shots
- null control

Expected ~800–1,200 two-qubit gates: within the range where ibm_fez carried signal. Validate first at 24 qubits against CASCI (Fe–O₂ triplet, where the CCSD-seeded circuit failed the null control).
