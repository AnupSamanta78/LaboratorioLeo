# LaboratorioLeo: iron(III) glyoxal-route step at 32 qubits (hybrid quantum-classical)

**What:** the same hybrid workflow as the copper runs, applied to iron(III) on the sugar, [Fe(III)(H₂O)₄(sugar-O3⁻)]²⁺. High-spin iron has five unpaired electrons. **Caveat from a 20-qubit test (10 Dec 2026):** with all five d orbitals half-filled, it came out only *weakly* multireference (1 − leading weight ≈ 0.08, vs 0.11–0.19 for copper). This run checks whether that holds at 32 qubits and at the transition state. The strongly correlated iron chemistry (spin-state changes, iron + oxygen) is the follow-up.
- **Size:** 32 qubits = 16 orbitals, the size where ibm_fez still carried a clear signal for copper.
- **Classical reference:** exact CASCI.
- **QPU:** one job, 2 circuits (reactant and transition state), 20,000 shots each, no error suppression, so it's directly comparable with the 20- and 32-qubit copper jobs. Estimated about 0.2 RU, capped at 120 s.

## Step 1 (VM): find the iron structures from Step 2.1
Start `pka-study` (Compute Engine → VM instances → Start → SSH), then run:
```bash
find ~ -path "*C_Fe3*" -name "*.xyz" 2>/dev/null
```
You need **`R.xyz`** and **`TS.xyz`** from the `C_Fe3` results folder (for example `~/step2_1/results/C_Fe3/`). Copy them next to the script:
```bash
cp <path>/C_Fe3/R.xyz ~/fe_R.xyz
cp <path>/C_Fe3/TS.xyz ~/fe_TS.xyz
```

## Step 2 (VM): put the script on the VM
In the SSH window: **Upload file** → `sqd_fe_32q.py`.

## Step 3 (VM): estimate (submits nothing)
```bash
source ~/qenv/bin/activate
python3 sqd_fe_32q.py --dry-run --backend ibm_fez --r-xyz fe_R.xyz --ts-xyz fe_TS.xyz --skip-exact --threads 48
```
Send Claude the lines with depth, two-qubit gates and `estimated QPU time`.

## Step 4 (VM): submit, then analyse, in one go
Only after the estimate is agreed:
```bash
nohup bash -c "python3 sqd_fe_32q.py --qpu --backend ibm_fez --r-xyz fe_R.xyz --ts-xyz fe_TS.xyz --reference casci --null-control --threads 48 > fe32.log 2>&1; sudo shutdown -h now" > /dev/null 2>&1 &
```
This order is used for the iron run:
1. The exact classical answer (CASCI) is computed first.
2. The job is submitted and the raw samples are saved as soon as they return.
3. SQD and the null control run.
4. The VM shuts itself down.

Check progress with `tail -20 ~/fe32.log`.

**Also check the job page on quantum.cloud.ibm.com:** look at bit-by-bit outcomes. A high-low staircase means the hardware carried signal; a flat 50% line means it didn't.

If the run stops for any reason, restart from IBM's stored samples at no QPU cost:
```bash
python3 sqd_fe_32q.py --job-id <JOB_ID> --r-xyz fe_R.xyz --ts-xyz fe_TS.xyz --reference casci --null-control --threads 48
```

## Keeping the cost down
- **The VM shuts down by itself** at the end of step 4.
- **Expected VM time:** roughly 1–2 hours (CASCI for 16 orbitals and five unpaired electrons is ~3.5 × 10⁷ determinants, plus SQD), so about $2–5 at the normal rate.
- **Spot pricing (optional, 60–91% cheaper):** stop the VM, then Edit → Management → **VM provisioning model: Spot** → Save → Start. Google may stop a Spot VM at any time. If that happens, restart it and use the `--job-id` command above; the QPU samples are safe at IBM. Switch back to Standard for long runs you don't want interrupted.

## Reading the result
- **Barrier (TS − R), exact vs QPU-derived:** within 1 kcal/mol = chemically accurate.
- **Spin on Fe vs sugar:** the total is 5 (five unpaired electrons). A drop on iron from R to TS means an electron moves from the sugar to the iron.
- **Multireference (1 − leading weight):** the 20-qubit test gave ~0.08 for the reactant. A clearly higher value at the TS would make iron a good quantum target; a similar or lower one means classical methods handle this step well too.
- **Null control:** QPU samples should give a lower (better) energy than random bitstrings.
