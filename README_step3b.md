# LaboratorioLeo Step 3b, stage 1 (classical): iron spin states and iron + oxygen

**Question:** which spin state do the iron species in wet dog food take, and do classical DFT methods agree? Where they disagree, the 32-qubit hybrid workflow (stage 2) has a real job.

**Systems:**
| System | Spin states (2S) | Known ground state |
|---|---|---|
| [Fe(II)(H₂O)₆]²⁺ | 0, 2, 4 | high spin (4): benchmark |
| [Fe(III)(H₂O)₆]³⁺ | 1, 3, 5 | high spin (5): benchmark |
| [Fe(IV)O(H₂O)₅]²⁺, aqueous ferryl | 2, 4 | quintet (4), Pestovsky et al. 2005: benchmark |
| **[Fe(H₂O)₅(O₂)]²⁺**, O₂ bound to iron | 0, 2, 4, 6 | **unknown: the target** |
| Step 2.1 iron–sugar reactant (optional) | 1, 3, 5 | unknown |

**Functionals:** PBE (0% exact exchange), TPSSh (10%), B3LYP* (15%), B3LYP (20%), PBE0 (25%). They are known to disagree on iron spin states.

## Run on the VM
1. Start `pka-study` → **SSH** → **Upload file** → `fe_spin_states.py`.
2. Install the geometry optimizer (one time):
   ```bash
   source ~/qenv/bin/activate
   pip install geometric
   ```
3. Start the run in the background. The VM shuts down when it's done:
   ```bash
   nohup bash -c "python3 fe_spin_states.py --systems feII_aq feIII_aq ferryl feO2 --threads 48 > fe_spin.log 2>&1; sudo shutdown -h now" > /dev/null 2>&1 &
   ```
4. Check progress: `tail -20 ~/fe_spin.log`. Every finished spin state is saved in `~/fe_spin/`, so a rerun skips it.

**Expected:** 13 spin states, each a B3LYP geometry optimization plus 5 single points, roughly 4–8 h on 48 cores. That's about $10–20 at the normal rate, or $2–5 on Spot (stop → Edit → VM provisioning model: Spot). If a Spot VM is interrupted, rerun the same command and it resumes.

**No QPU time is used in this stage.**

## Reading the result
For each system, the report gives the energy of each spin state relative to the lowest, per functional, then:
- **benchmark:** whether every functional finds the known ground state (the three reference systems)
- **"DFT UNRELIABLE here: a candidate for the quantum stage":** functionals disagree on the ground state, or a gap differs by more than 5 kcal/mol between them

Send Claude the report at the end of `fe_spin.log`, from `==== Spin-state energies` to the end.

## Tested
- 10 Dec 2026, workspace, [Fe(II)(H₂O)₆]²⁺, no optimization: all functionals give high spin, with gaps of 29–31 (S=1) and 40–42 kcal/mol (S=0). Benchmark passed.
- B3LYP* definition checked: with 20% exact exchange, the hand-built functional reproduces PySCF's B3LYP exactly.
