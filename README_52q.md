# LaboratorioLeo quantum ladder, rung 3 (website Step 3): copper run at 52 or 64 qubits

> **Chosen run (8 Dec 2026): 64 qubits (31 electrons in 32 orbitals), 50,000 shots, error suppression on.**
> Simulated ibm_fez: 67 physical qubits, depth 1,258–1,674, 4,230–4,371 two-qubit gates, estimated **~38 s (~0.63 RU)**, capped at 150 s (2.5 RU).
> Commands for this run:
> ```bash
> # Mac: real-backend estimate (submits nothing)
> python3 sqd_cu_52q.py --dry-run --backend ibm_fez --skip-exact --ncas 32 --shots 50000 --suppress --threads 4
> # Mac: submit, only after the estimate is agreed
> python3 sqd_cu_52q.py --qpu --backend ibm_fez --skip-exact --ncas 32 --shots 50000 --suppress --threads 4
> # VM: reference + analysis (copy sqd64_result_qpu_samples.npz over first)
> python3 sqd_cu_52q.py --samples sqd64_result_qpu_samples.npz --label "job <JOB_ID>" --ncas 32 \
>         --reference dmrg --null-control --samples-per-batch 2000 --threads 48
> ```
> DMRG at 32 orbitals is heavier than at 26: expect roughly 8–12 h on the VM (about $20–30). The 52-qubit instructions below still apply with `--ncas 26`.

**What:** the same copper glyoxal-route step as rungs 1 and 2 (ibm_fez jobs `dc9hv7i47qes73bjlqc0` at 20 qubits and `dcbbiuko36ts73d5f540` at 32 qubits), with the active space widened from 15 electrons in 16 orbitals to **25 electrons in 26 orbitals, or 52 qubits**.

**What's new at this size:** the exact classical answer (CASCI) needs about 10¹⁴ determinants and can no longer be computed. The script instead compares the QPU-derived result with **DMRG** (block2), a near-exact classical method, and reports its error bar. It also runs a **null control**: SQD on purely random bitstrings, which shows whether the QPU samples carry real information.

**Circuit (simulated ibm_fez, 8 Dec 2026):** 53–55 physical qubits, depth about 1,120, 2,600–2,700 two-qubit gates (about 3× rung 2).
**Budget:** one job, two circuits (reactant R and transition state TS) at 20,000 shots each. Estimated QPU time is about 15 s, capped at 120 s. Always run `--dry-run` first.

## Step 1: on your Mac, estimate against the real ibm_fez (submits nothing)
```bash
cd ~/Downloads/sqd52            # or your repo checkout
source ~/qenv32/bin/activate    # the rung-2 environment works
python3 sqd_cu_52q.py --dry-run --backend ibm_fez --skip-exact --threads 4
```
This takes about 10–20 minutes, mostly DFT. **Send Claude the lines with depth, two-qubit gates and `estimated QPU time` before submitting.**

## Step 2: submit (only after the estimate is agreed)
```bash
python3 sqd_cu_52q.py --qpu --backend ibm_fez --skip-exact --threads 4
```
Note the job ID it prints. The samples are saved to `sqd52_result_qpu_samples.npz`; copy that file to the VM.

## Step 3: on the VM, the classical reference and the analysis (no QPU time)
```bash
source ~/qenv/bin/activate
pip install block2               # DMRG; one time
python3 sqd_cu_52q.py --samples sqd52_result_qpu_samples.npz --label "job <JOB_ID>" \
        --reference dmrg --null-control --samples-per-batch 2000 --threads 48
```
Expect about 4–6 hours, mostly DMRG at bond dimension 1,000 (about $10–15 at $2.33/h). Use the auto-stop watcher as before, pattern `[s]qd_cu_52q`.

## Reading the result
- **SQD − reference:** how close the QPU-derived energy is to DMRG, in mHa. DMRG's own error bar is printed next to it.
- **Barrier (TS − R):** QPU-derived vs DMRG, in kcal/mol. The rung-2 match was 0.3 kcal/mol.
- **Spin on Cu vs sugar:** whether the sugar → copper electron transfer still shows up at 52 qubits.
- **Null control:** if random bitstrings give the same energy as the QPU samples, the hardware added nothing at this depth. That is an honest negative result, and the report should say so.

## Files
- `sqd_cu_52q.py`: the script. `--fake-backend` with `--dry-run` transpiles on a simulated ibm_fez without logging in.
- `sqd52_integrals_R.npz`, `sqd52_integrals_TS.npz`: active-space integrals (saved for reproducibility).
- `sqd52_result_*.json` and `*_samples.npz`: results and raw bitstrings.
