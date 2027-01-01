# LaboratorioLeo Step 3b, stage 2: spin states of O₂ bound to iron (24-qubit hybrid)

**Question:** [Fe(H₂O)₅(O₂)]²⁺: is the ground state the triplet or the septet?
- **DFT (stage 1, 11 Dec 2026):** all five functionals put the triplet 1–3 kcal/mol lower. But the DFT "triplet" is broken-symmetry (⟨S²⟩ 3.8–4.0 instead of 2.0), so that gap isn't trustworthy.
- **This run:** spin-pure answers from an active-space wavefunction, classical and quantum.

**What it computes at each geometry** (DFT-optimized triplet and septet structures):
- **Shared active space:** one active space (default 12 orbitals = 24 qubits: Fe 3d, O₂ π/π* and their partners) used for every spin state, so the gaps are balanced.
- **Classical:** spin-pure CASCI for the triplet, quintet and septet, plus NEVPT2, the classical best estimate including dynamic correlation.
- **Quantum:** one circuit per geometry for the triplet and the septet (4 circuits, 20,000 shots each). SQD runs with the spin fixed, against CASCI, plus the random-bitstring null control.

## On the VM
The stage-1 results are already on the VM in `~/fe_spin/`.
1. Start `pka-study` → SSH → **Upload file** → `sqd_feo2.py`.
2. Estimate (submits nothing, a few minutes):
   ```bash
   source ~/qenv/bin/activate
   python3 sqd_feo2.py --dry-run --backend ibm_fez --xyz-t fe_spin/feO2_2S2.xyz --xyz-s fe_spin/feO2_2S6.xyz --threads 48
   ```
   Send Claude the lines with physical qubits, depth, two-qubit gates and `estimated QPU time`.
3. Submit and analyse in one go, only after the estimate is agreed. The VM shuts down at the end:
   ```bash
   nohup bash -c "python3 sqd_feo2.py --qpu --backend ibm_fez --xyz-t fe_spin/feO2_2S2.xyz --xyz-s fe_spin/feO2_2S6.xyz --max-seconds 60 --threads 48 > feo2.log 2>&1; sudo shutdown -h now" > /dev/null 2>&1 &
   ```
4. Check: `tail -30 ~/feo2.log`.

If interrupted, re-analyse from IBM's stored samples at no QPU cost: replace `--qpu --backend ibm_fez` with `--job-id <JOB_ID>`.

**Expected:** about 1 h of VM time (~$2–3); QPU about 0.1–0.2 RU (4 circuits × 20,000 shots, 24 qubits).

## Reading the result
- **NEVPT2 column:** which spin state is lowest, and by how much. This is the chemistry answer.
- **CASCI vs SQD per spin state:** the error in mHa, then whether QPU samples beat random bitstrings.
- **Spin on Fe / O₂** (unpaired-electron count; it sums to 2, 4 and 6 for the three states): if high-spin Fe(II) (S=2) couples to O₂ (S=1), the spin-pure states should give:
  - **triplet:** Fe ≈ +3.0, O₂ ≈ −1.0 (antiparallel; differs from DFT's broken-symmetry +3.8 / −1.9 because the state is spin-pure)
  - **quintet:** Fe ≈ +3.3, O₂ ≈ +0.7
  - **septet:** Fe ≈ +4, O₂ ≈ +2

  The 10 Dec workspace test matched these closely (+2.81/−0.94, +3.17/+0.67, +3.82/+1.98). Clear departures would mean electron transfer to O₂, i.e. Fe(III)-superoxide character.
- **"triplet-septet gap, active space":** CASCI vs SQD. This is the number the QPU is tested on.

## Tested (workspace, 11 Dec 2026)
Idealized (unoptimized) Fe–O₂ structure, 8 orbitals (16 qubits), simulated sampling, so the numbers are preliminary:
- **Broken-symmetry DFT reproduced the VM survey:** ⟨S²⟩ 3.78, septet − BS +3.0 kcal/mol.
- **Spin-pure CASCI:** triplet lowest, quintet +0.8, septet +3.8 kcal/mol. NEVPT2: +0.6 / +4.6.
- **The triplet is strongly multireference:** leading weight 0.165 (it was 0.79–0.90 for the copper- and iron-sugar steps). This is the first target in the project where one configuration genuinely fails.
- **SQD reproduced CASCI exactly at 16 qubits;** random bitstrings did too, as expected for so small a space. The default 24-qubit size makes the null control meaningful.
