# LaboratorioLeo Step 2.2 - DFT pilot: taurine vs lysine

**Question:** once methylglyoxal (MGO) has added to taurine or lysine (the reversible first bond),
how fast does the water-loss step that leads toward permanent damage run, with phosphate as the
catalyst (as in wet food)?

| Name | Nutrient | Atoms | Charge |
|---|---|---|---|
| D_tau | taurine | 29 | -2 |
| D_lys | lysine (n-butylamine model of the side chain) | 32 | -1 |

Reaction: R-NH-CH(OH)-C(=O)CH3 + H2PO4- -> R-N=CH-C(=O)CH3 + H2O + H2PO4-.
H2PO4- gives a proton to the leaving OH and takes the N-H proton as the C-O bond breaks.
Method as Step 2.1: B3LYP/def2-SVP, IEF-PCM water, scan (10 steps) -> TS search -> product ->
frequencies, strict settings. Starting structures pre-shaped with xTB.

## Before you start: enlarge the disk to 100 GB (prevents the disk-full crashes from Step 2.1)
1. Console -> Compute Engine -> **Disks** -> click the disk named **pka-study**.
2. **Edit** -> Size **100** GB -> **Save**. (Can be done while the VM is stopped.)
3. Start the VM; Ubuntu grows the file system automatically at boot. Check after SSH-ing in:
   `df -h / | tail -1` should show about 97G size.

## Run (prompt must say `@pka-study`)
1. Start the VM, click **SSH**, upload `step2_2_pilot.zip` with **Upload file**.
2. Paste:
   ```bash
   mkdir -p ~/step2_2 && cd ~/step2_2 && unzip -o ~/step2_2_pilot.zip
   source ~/pka/env/bin/activate
   nohup bash run_pilot.sh > run.log 2>&1 &
   sleep 30
   nohup bash -c 'sleep 60; while pgrep -f "[r]un_reaction.py" >/dev/null; do sleep 300; done; sudo shutdown -h now' > /dev/null 2>&1 &
   tail run.log
   ```
   `tail run.log` should show `start D_tau` and `start D_lys`.
3. Close the window. Both run in parallel (24 cores each). Estimated **6-10 hours**; the VM stops
   itself when both finish.

## Check progress (after `cd ~/step2_2 && source ~/pka/env/bin/activate`)
```bash
for f in D_tau D_lys; do echo "$f: $(grep -ah 'reactant done\|scan\|TS\|frequencies\|DONE\|Error' logs/$f.log | tail -1)"; done
pgrep -af "[r]un_reaction.py"
df -h / | tail -1
```

## Results
When the VM has stopped itself: start it, SSH in, then
`cd ~/step2_2 && source ~/pka/env/bin/activate && python3 report_pilot.py`
and send the output to Claude. Then stop the VM.

Files: `reactions.json` (structures), `build_pilot.py` (how they were made; needs xTB, not
required on the VM), `run_reaction.py` (same engine as Step 2.1), `run_pilot.sh`, `report_pilot.py`.
