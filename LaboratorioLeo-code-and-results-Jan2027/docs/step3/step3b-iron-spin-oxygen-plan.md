# Step 3b: iron spin states and iron + oxygen (classical first, then hybrid)

**Drafted:** 10 December 2026, after the iron(III)–sugar 32-qubit run (`../quantum/quantum-fe32-results.md`). **Updated** 11 December 2026 with the stage-1 results and the stage-2 design.
- **Code:** `fe_spin_states.py` + `README_step3b.md` (stage 1); `sqd_feo2.py` + `README_feo2.md` (stage 2).
- **Release 3 wording (Anup, 8–10 Dec):** quantum work goes where classical methods are least reliable, to help pin down which metal-driven reactions are behind taurine loss.

## Why this target
- **Copper–sugar and iron(III)–sugar are only moderately multireference** (1 − leading weight 0.10–0.17 at 32 qubits), so DFT handles them. The quantum runs validated the workflow but added no new chemistry.
- **Iron spin states and iron–oxygen species are the textbook case where DFT is unreliable.**
- **Food link:** iron with oxygen (Fe(II) + O₂, Fenton chemistry, ferryl) drives oxidation in meat-based foods: lipid oxidation, the second main source of the carbonyls that damage taurine (Step 2.2 literature check), plus possible direct radical attack on taurine.

## Stage 1 results: DFT survey (VM, 10–11 Dec 2026, ~8 h, no QPU)
B3LYP/def2-SVP optimization of every spin state, then single points with 5 functionals. Energies in kcal/mol relative to the lowest state.

| System | Ground state, all 5 functionals | Next state above it | Verdict |
|---|---|---|---|
| [Fe(II)(H₂O)₆]²⁺ | high spin (2S=4), correct | 27–34 | Benchmark passed |
| [Fe(III)(H₂O)₆]³⁺ | high spin (2S=5), correct | 15–27 | Benchmark passed |
| [Fe(IV)O(H₂O)₅]²⁺ (ferryl) | quintet (2S=4), correct (Pestovsky 2005) | 12–19 | Benchmark passed |
| **[Fe(H₂O)₅(O₂)]²⁺** | **triplet (2S=2)** | **septet only 1.1–3.0** | **Uncertain: target** |

Fe–O₂ detail (relative to the triplet): septet +3.0 (PBE), +1.8 (TPSSh), +1.7 (B3LYP*), +1.3 (B3LYP), +1.1 (PBE0); quintet +13.5 to +15.3; singlet +28 to +51.

**Spin contamination (⟨S²⟩) is decisive:**
- The DFT Fe–O₂ "triplet" has ⟨S²⟩ = **3.84–3.96 instead of 2.00**, with spin on Fe of +3.73 to +3.87. It's a broken-symmetry state: high-spin Fe(II) (4 up) with O₂ (2 down). A single determinant cannot represent this spin coupling, so DFT's triplet–septet gap isn't reliable.
- **Other contaminated states lie well above their ground states:** Fe(II) singlet ⟨S²⟩ 0.61–0.74 and triplet 2.60–2.71; ferryl triplet 2.34–2.56. The benchmark conclusions are unaffected.
- **Fe(III) states are clean.**

**Lesson for the decision rule:** "gap spread > 5 kcal/mol" flagged all three benchmarks, but only through states 12–40 kcal/mol above the ground state. The useful criterion is near-degenerate lowest states, or strong contamination of a low-lying state. Only Fe–O₂ meets it.

## Stage 2 design: Fe–O₂ spin states (`sqd_feo2.py`)
- **Geometries:** DFT-optimized triplet and septet structures (`fe_spin/feO2_2S2.xyz`, `feO2_2S6.xyz` on the VM).
- **One shared active space per geometry,** from broken-symmetry UKS natural orbitals (Fe 3d + O₂ π/π* and partners). Default 12 orbitals = 24 qubits, where ibm_fez carried the clearest signal. The same orbitals for every spin state, so gaps are balanced (64-qubit lesson).
- **Classical:** spin-pure CASCI for S = 1, 2, 3, plus NEVPT2, the best estimate including dynamic correlation.
- **Quantum:** LUCJ circuits for the triplet and septet at both geometries (4 circuits, 20,000 shots). SQD with spin fixed (spin_sq), against CASCI, plus the random-bitstring null control.
- **Budget:** ~0.1–0.2 RU of the ~2.5 RU left; ~1 h VM.

**Workspace test (11 Dec)**, on an idealized unoptimized structure at 16 qubits, so preliminary:
- **Broken-symmetry DFT reproduced the VM** (⟨S²⟩ 3.78, septet − BS +3.0 kcal/mol).
- **CASCI:** triplet lowest, quintet +0.8, septet +3.8. NEVPT2: +0.6 / +4.6.
- **Spin populations** match the spin-coupling model (triplet Fe +2.81 / O₂ −0.94; quintet +3.17 / +0.67; septet +3.82 / +1.98).
- **The triplet's leading weight is 0.165:** strongly multireference, the first target in the project where one configuration genuinely fails.
- **SQD = CASCI exactly at 16 qubits, and random bitstrings did too** (space too small for the null control to discriminate; hence 24 qubits by default).

## Honest limits
1. **Active-space energies alone are biased toward high spin.** NEVPT2 provides the chemistry answer. The QPU is tested on the active-space (static correlation) part, which is exactly what DFT gets wrong here.
2. **At 24 qubits, exact CASCI exists.** The quantum workflow validates and adjudicates; it doesn't beat classical computing.
3. **Gas-phase clusters at the B3LYP geometry;** no solvent or food matrix.
4. **The triplet–quintet–septet ladder is a weak spin coupling.** Gaps of ~1–5 kcal/mol are within method uncertainty. Report ranges and the ordering, not precise numbers.

## Order of work
1. ~~Stage 1 on the VM~~ (done 11 Dec).
2. **Stage 2:** dry run on the VM with the optimized structures, then submit (`README_feo2.md`).
3. **Link back to taurine:** if O₂ bound to iron favours a state that leads to superoxide or Fenton radicals, test classically (DFT) whether those species attack taurine directly.
