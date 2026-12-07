# LaboratorioLeo Step 2.2: the irreversible step (taurine vs lysine)

**Question:** after methylglyoxal (MGO) has locked onto taurine or lysine as an imine (the pilot), how fast does the step that makes the damage **permanent** run?

The accepted route to the lysine damage marker CEL is an intramolecular Cannizzaro reaction, a 1,2-hydride shift. Glomb et al. (2018) give the mechanism; Int J Mol Sci 2022, 23:3446 shows it in phosphate buffer.

| Name | Nutrient → product | Atoms | Charge |
|---|---|---|---|
| E_tau | taurine → N-carboxyethyl-taurine | 29 | −2 |
| E_lys | lysine (n-butylamine model) → CEL analogue | 32 | −1 |

**Reaction:** R-N=C(CH3)-CH(OH)2 + H2PO4⁻ → R-NH-CH(CH3)-COOH + H2PO4⁻

As the C–H hydride moves onto the imine carbon, H2PO4⁻ does two jobs: it gives a proton to the imine N, and it takes the proton from one of the OH groups.

**Method:** the same as the pilot.
- **Level of theory:** B3LYP/def2-SVP with IEF-PCM water.
- **Workflow:** scan (10 steps) → TS search → product → frequencies, with strict settings.
- **Starting structures:** pre-shaped with xTB.
- **xTB pre-check:** the concerted path peaks at about +32 (taurine) and +41 (lysine) kcal/mol. The product lies 16–20 below the reactant, so the step is irreversible.

## Run (the prompt must say `@pka-study`)
1. Start the VM, click **SSH**, and upload `step2_2_cel.zip` with **Upload file**.
2. Paste:
   ```bash
   cd ~/step2_2 && unzip -o ~/step2_2_cel.zip && cd cel
   source ~/pka/env/bin/activate
   nohup bash run_cel.sh > run.log 2>&1 &
   sleep 30
   nohup bash -c 'sleep 60; while pgrep -f "[r]un_reaction.py" >/dev/null; do sleep 300; done; sudo shutdown -h now' > /dev/null 2>&1 &
   tail run.log
   ```
   `tail run.log` should show `start E_tau` and `start E_lys`.
3. Close the window. Both reactions run in parallel, 24 cores each, for an estimated **14–22 hours**. The VM stops itself when both finish.

## Check progress
```bash
cd ~/step2_2/cel && for f in E_tau E_lys; do echo "$f: $(grep -ah 'reactant done\|scan\|TS\|frequencies\|DONE\|Error' logs/$f.log | tail -1)"; done
pgrep -af "[r]un_reaction.py"
df -h / | tail -1
```

## Results
When the VM has stopped itself, start it, SSH in, then run:
```bash
cd ~/step2_2/cel && source ~/pka/env/bin/activate && python3 report_cel.py
```
Send the output to Claude, then stop the VM.

## Files
| File | Purpose |
|---|---|
| `reactions.json` | Starting structures |
| `build_cel.py` | How the structures were made; needs xTB, not required on the VM |
| `run_reaction.py` | The same engine as the pilot |
| `run_cel.sh` | Launches both runs |
| `report_cel.py` | Prints the results |

## Follow-up: taurine's hydride shift (`hydride_tau.py`)
In the first taurine run (E_tau), the transition state found was the proton hand-off, not the hydride shift (the hydride had not moved). `hydride_tau.py` starts from that point and scans only the hydride. It found the true hydride-shift TS: 19.5 kcal/mol at 121 °C, with 953i cm⁻¹ and the H midway between the two carbons. That is compared with lysine's 21.6 (E_lys). Run it with `bash run_hydride.sh`, then report with `python3 report_hydride.py`.

## Results (7 December 2026)
| | ΔG‡ 121 °C | ΔG rxn | TS |
|---|---|---|---|
| Taurine → N-carboxyethyl-taurine | 19.5 | −13.4 | Verified hydride shift |
| Lysine model → CEL analogue | 21.6 | −22.5 | Verified hydride shift |
