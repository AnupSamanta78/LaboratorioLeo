# Ferryl H-abstraction at 24 qubits: quantum check results (20 Dec 2026)

**Hardware job:** dcjsp1ks3rfc73bbgv4g on ibm_fez (Heron), open plan. 4 circuits × 20,000 shots, with dynamical decoupling and twirling. Estimated cost ~24 s (~0.40 RU), hard cap 60 s.
**Circuits:** quintet LUCJ, 12 electrons in 12 orbitals = 24 qubits. On hardware: 25–29 physical qubits, 448–496 two-qubit gates, depth 233–398.
**Structures:** Step 3c ferryl runs (B3LYP/def2-SVP/PCM geometries). Taurine C–S and butylammonium (lysine model) C–N, each as reactant complex (RC) and transition state (TS).
**Classical prep:** pka-study VM, 20 Dec, about 70 min. UKS quintet natural orbitals (gas phase), with CASCI and NEVPT2 for the triplet, quintet and septet.
**Analysis:** Anup's Mac (new Python 3.12 environment `~/qenv-mac`), 363 s. Scripts: `ferryl_sqd_prep.py`, `ferryl_sqd_quantum.py`.

## Classical reference (active space, gas phase)
- **Quintet is the ground state at all four structures** (NEVPT2).
- **The TS electronic picture is identical for taurine and lysine:**
  - Substrate spin −0.28 vs −0.27.
  - Fe +3.91 vs +3.87.
  - Leading-determinant weight 0.60 vs 0.62.
- **Barriers, ΔE(TS − RC) in kcal/mol:**

| | Taurine | Lysine |
|---|---|---|
| CASCI | 53.8 | 47.2 |
| NEVPT2 | 12.1 | 23.6 |
| Gas-phase UKS (B3LYP) | 17.6 | 25.6 |

- **Dynamic correlation (NEVPT2 vs DFT, same conditions)** lowers taurine's barrier by ~5.5 and lysine's by ~2 kcal/mol, a ~3.5 kcal/mol differential in taurine's favour.
- **Applied to the PCM DFT intrinsic barriers** (taurine 16.6, lysine 13.5), this roughly cancels the 3.1 kcal/mol lysine preference. Updated reading: **no clear ferryl preference between taurine and lysine.** This is still not a taurine-selective route.
- **Caveats:** small active space, separate orbitals at each geometry, gas phase. Several kcal/mol of uncertainty.

## Hardware results
**Bit check** (occupied vs empty orbitals, percentage-point gap; 0 = noise):

| | Gap |
|---|---|
| tau_RC | 20 |
| tau_TS | 38 |
| lys_RC | 24 |
| lys_TS | 24 |

**SQD error vs CASCI, mHa** (QPU / random-bitstring control; subspace sizes in parentheses):

| | 50 samples per batch | 100 samples per batch | 300 samples per batch |
|---|---|---|---|
| tau_RC | 16.0 / 35.3 ✓ | 4.4 / 14.2 ✓ | 1.08 / 0.44 |
| tau_TS | 19.1 / 22.1 ✓ | 10.7 (35k) / 10.4 (67k), tie | 2.3 / 0.7 |
| lys_RC | 16.8 / 30.9 ✓ | 4.7 / 19.2 ✓ | 0.71 / 1.53 ✓ |
| lys_TS | 20.9 / 29.8 ✓ | 12.2 (43k) / 11.3 (66k) | 2.5 / 1.2 |

- **The null control passes at the fair setting (50 per batch) for all four structures.** At 100 it passes clearly for both reactant complexes.
- **At the transition states, 100 per batch is a tie.** The random control there needs 1.5–1.9× more configurations to match.
- **At 300 per batch,** random draws cover 45–65% of the full space, so the comparison is not informative.
- **SQD reproduces the CASCI spin picture at every structure,** including the substrate radical at the TS (taurine −0.27/−0.28, lysine −0.26/−0.27) and the rise of Fe spin to ~3.9.

## What this shows
1. **First iron–oxo H-abstraction transition states on IBM hardware with real signal.** The bit-check gaps of 20–38 points compare with 0 at 64-qubit copper and about 25 at 32-qubit copper.
2. **Hardware-derived SQD confirms the classical picture:** same mechanism and same radical character for taurine and lysine.
3. **The TSs are harder:** more multireference, with a weaker null-control margin.

## Claims allowed / not allowed
- ✅ "On IBM Quantum ibm_fez at 24 qubits, hardware samples for ferryl attacking taurine and a lysine model beat random sampling and reproduced the classical spin picture at the transition state."
- ✅ "Classically, dynamic correlation removes ferryl's apparent preference for lysine. No taurine-selective oxidant route was found."
- ❌ Do not quote SQD energies or barriers as chemistry. The chemistry comes from NEVPT2 and DFT.
- ❌ No speed, cost or advantage claims. CASCI solves this 12-orbital space exactly in seconds.

## Next
- Record the exact QPU usage from the job page.
- Website Step 3: replace the "Next" line with this result.
- Preprint v2: add to the quantum section and update the Step 3c ferryl conclusion to "no clear preference".
