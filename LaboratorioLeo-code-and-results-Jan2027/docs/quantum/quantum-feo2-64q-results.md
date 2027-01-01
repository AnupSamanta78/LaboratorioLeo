# Fe–O₂ at 64 qubits: results (Release 3)

**Date:** 2026-12-12
**Hardware job:** dce7gllorb1c738tf3n0 (ibm_fez, 0.47 RU, 50,000 shots, DD + twirling)
**Circuit:** trimmed LUCJ, 2 orbital-rotation layers (triplet 721 two-qubit gates / 66 qubits; septet 314)
**System:** Fe–O₂ (B3LYP geometry fe_spin/feO2_2S2.xyz), 32-orbital active space = 64 qubits
**Classical reference:** DMRG (block2, SZ mode, extrapolated): triplet −1791.400141 ± 0.19 mHa; septet −1791.397054 ± 0.10 mHa
**Analysis:** SQD re-analysis of saved samples on the pka-study VM (48 cores, 1,781 s total, no new QPU time)

## Raw results (error vs DMRG in mHa; subspace = determinants)

| State | Samples/batch | QPU error | QPU subspace | Random error | Random subspace | SQD spin Fe / O₂ |
|---|---|---|---|---|---|---|
| Triplet | 50 | 807 | 3,190 | 11,315 | 2,601 | +1.90 / +0.00 |
| Triplet | 100 | 584 | 10,609 | 11,091 | 10,201 | +2.07 / −0.18 |
| Triplet | 200 | 533 | 44,254 | 9,230 | 40,401 | +2.22 / −0.32 |
| Septet | 50 | 227 | 2,040 | 8,959 | 2,601 | +3.84 / +1.99 |
| Septet | 100 | 206 | 7,392 | 8,959 | 10,201 | +3.84 / +2.00 |
| Septet | 200 | 178 | 26,934 | 7,040 | 40,401 | +3.85 / +2.00 |

Septet − triplet gap: DMRG +1.9 kcal/mol; SQD (QPU) −221 to −362 kcal/mol (wrong sign); random about −1,400.

## What this shows

1. **The hardware samples carry real signal at 64 qubits.** At equal or smaller subspace size, the QPU samples land 14–18× closer to DMRG than random bitstrings for the triplet and 40–50× closer for the septet. The null control passes clearly. This matches the staircase in the bit-by-bit chart. It's the first 64-qubit run in this project with usable signal; the copper 64-qubit run had none.
2. **The septet spin picture is reproduced.** SQD gives Fe +3.85 / O₂ +2.00, the textbook high-spin picture (+4 / +2).
3. **The energies are not chemically usable.** The triplet is still about 0.53 Ha (~335 kcal/mol) above DMRG, and the triplet–septet gap has the wrong sign. The subspace (~10⁴ determinants) is a vanishingly small part of the full space (~10¹⁷).
4. **The triplet is the hard state, as expected.** Its iron/O₂ spins are coupled antiparallel (strong multireference). SQD's spins move toward the expected picture as the subspace grows (Fe +1.90 → +2.22; O₂ 0 → −0.32) but are far from converged (reference about +3 / −1).

## Claims allowed / not allowed

- ✅ "At 64 qubits on IBM Quantum, hardware samples for iron–oxygen spin coupling beat random guessing by more than 10×, and reproduced the high-spin septet's spin picture."
- ✅ "The chemistry answer at this size comes from classical DMRG: triplet ground state, septet about 2 kcal/mol above, in agreement with DFT and the 24-qubit run."
- ❌ Do not quote SQD energies or the SQD gap as chemistry.
- ❌ No speed, cost, or advantage claims. DMRG is still the reference and the cheaper path at this size.
- ⚠️ DMRG ran in SZ mode, which can mix near-degenerate spin states; the triplet spin populations need an SU2 (spin-adapted) check.

## Implications for the taurine hypothesis

There are none directly. This is a capability and validation step. The chemistry conclusion (iron's spin states with O₂ are nearly degenerate; O₂ is not activated by iron alone) is unchanged and comes from DMRG/NEVPT2/DFT. It supports keeping oxygen as a manufacturing lever and moving to Step 3c (Fe–O₂ + sugar enediolate → Fenton → radical attack on taurine vs lysine).

## Possible next steps

- Cheap (no QPU): rerun the re-analysis at 500 and 1,000 samples/batch to test whether the triplet error keeps falling.
- SU2 DMRG for a clean triplet reference.
- Step 3c DFT survey (the main path).
