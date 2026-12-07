# LaboratorioLeo quantum ladder, rung 2: 32-qubit copper run

**What:** the same copper glyoxal-route step that ran on ibm_fez at 20 qubits (job `dc9hv7i47qes73bjlqc0`), with the active space widened from 9 electrons in 10 orbitals to **15 electrons in 16 orbitals, or 32 qubits**. The extra orbitals give a fuller picture of the electron moving between copper and the sugar.

**Budget:** one job with two circuits (the reactant R and the transition state TS) at 10,000 shots each, capped at 120 s of QPU time. Always run `--dry-run` first: it prints the estimated QPU time and submits nothing.

## Step 1: on your Mac, in Terminal (uses your saved IBM account)
```bash
cd ~/Downloads/sqd32            # wherever you unzipped it
python3 -m venv ~/qenv32 && source ~/qenv32/bin/activate
pip install "pyscf>=2.6" qiskit qiskit-ibm-runtime qiskit-addon-sqd ffsim
python3 sqd_cu_32q.py --dry-run --backend ibm_fez --skip-exact
```
The setup takes about 10–20 minutes, mostly the DFT for the two structures. It then prints the qubit count, the circuit depth and the line `estimated QPU time: ~… s (~… RU)`. **Send that output to Claude before submitting.**

## Step 2: submit (only after the estimate is agreed)
```bash
python3 sqd_cu_32q.py --qpu --backend ibm_fez --skip-exact
```
The script prints a job ID. Note it down.

## Step 3: full analysis on the VM, including the exact classical answer (no QPU time)
The exact answer at 32 qubits (CASCI, about 150 million determinants) needs the VM's memory.
```bash
source ~/qenv/bin/activate
python3 sqd_cu_32q.py --job-id <JOB_ID> --threads 48
```
This fetches the samples from IBM, rebuilds everything, and compares the QPU-derived (SQD) result with the exact one. It reports the energies, the spin on copper vs the sugar, and how multireference each structure is.

## Files
- `sqd_cu_32q.py`: the script.
- `sqd32_result_*.json`: the results.
- `sqd32_result_*_samples.npz`: the raw bitstrings.
