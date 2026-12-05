# LaboratorioLeo Step 2.1 - how fast does the primed sugar break apart?

Step 1 showed Cu(II) and Fe(III) prime glyceraldehyde for oxidation. Step 2.1
calculates the energy barrier, and from it the rate at 25 C and at retort
temperature (121 C), for three steps, each without a metal, with Cu(II) and
with Fe(III):

| Route | Step | Why it matters |
|---|---|---|
| A2 | phosphate (HPO4 2-) removes the sugar's C2-H proton -> enediolate | gateway to oxidation; the rate-limiting step of enolisation |
| B2 | enediolate loses its OH, helped by phosphate (H2PO4-) -> enol of methylglyoxal | the methylglyoxal (MGO) route |
| C | O3-alkoxide splits C2-C3 (retro-aldol) -> formaldehyde + glycolaldehyde | the glyoxal route; starts from the Step 1 deprotonated sugar |

Version 2 (30 Nov 2026). Changes from v1, after the first run:
- Routes A and B now use phosphate as the catalyst. Wet food contains phosphate,
  and fragment formation depends on it (benchmarks A2, A5). In v1, a lone water
  carried the protons: that forced a proton onto the metal-bound oxygen (route A)
  and created a free hydroxide at pH 6.5 (route B), giving unusable barriers.
- Copper: v1 optimisations aborted when one SCF step did not converge. v2 keeps
  going and checks every final energy with a second-order (Newton) fallback.
- Route C without iron: scan lengthened from 2.7 to 3.3 A (v1 never reached the peak).
- Kept from v1: A_none (water-only enolisation, 40 kcal/mol at 121 C, verified TS)
  as an uncatalysed baseline; C_Fe3 resumes from its saved transition state.

Method: B3LYP/def2-SVP, IEF-PCM water (same as Step 1). For each reaction:
optimise the reactant, scan the reacting bonds in 12 steps, search for the
transition state from the top of the scan, optimise the product, then
frequencies in water. Barriers use quasi-RRHO free energies; rates use
transition-state theory.

## Files
- `build_reactions.py` - builds the 9 starting structures (`reactions.json`)
- `run_reaction.py`    - runs one reaction end to end; saves each stage so it can resume
- `run_all.sh`         - runs all 9 in parallel, then prints the report
- `report.py`          - barriers, rates, half-lives, metal speed-up, and flags

## Restart on pka-study (n2-standard-48) - v2

1. **Start the VM** (Compute Engine -> VM instances -> pka-study -> Start), then click **SSH**
   (the prompt must say `@pka-study`, not `@cloudshell`).
2. **Upload** `step2_1_v2.zip`: in the SSH window click **Upload file** (top right).
3. **Archive v1 runs and install v2** - copy the whole block, paste, press Enter:
   ```bash
   cd ~/step2_1 && source ~/pka/env/bin/activate
   mkdir -p v1_archive/results v1_archive/logs
   mv results/A_* results/B_* v1_archive/results/ 2>/dev/null
   mv logs/A_* logs/B_* logs/C_none.log logs/C_Cu.log v1_archive/logs/ 2>/dev/null
   mv results/C_none results/C_none.json v1_archive/results/ 2>/dev/null
   unzip -o ~/step2_1_v2.zip -d ~/step2_1
   python3 build_reactions.py
   ```
   The last command prints 9 lines: A2_none ... B2_Fe3, then C_none, C_Cu, C_Fe3.
4. **Quick test** (~10-20 min; tiny basis, numbers meaningless):
   ```bash
   OMP_NUM_THREADS=12 python3 run_reaction.py A2_none --quick 2>&1 | grep "\] \["
   ```
   It should end with a line containing `DONE`. Then: `rm -rf results/A2_none_quick*`
5. **Phase 1 - check the new design cheaply (~12-16 h, about $30-40):**
   no-metal reactions plus finishing C_Fe3, 12 cores each:
   ```bash
   ONLY="A2_none B2_none C_none C_Fe3" JOBS=4 nohup bash run_all.sh > run1.log 2>&1 &
   ```
   Send Claude the result before starting Phase 2. Stop the VM while you wait.
6. **Phase 2 - the metal reactions (~1.5-2 days, about $85-115):** 9 cores each:
   ```bash
   ONLY="C_Cu A2_Cu B2_Cu A2_Fe3 B2_Fe3" JOBS=5 nohup bash run_all.sh > run2.log 2>&1 &
   ```
7. **Check progress** any time (after `cd ~/step2_1`):
   ```bash
   for f in logs/*.log; do echo "$(basename $f .log): $(grep -h 'reactant done\|scan\|TS\|frequencies\|DONE\|Error' $f | tail -1)"; done
   ```
8. **Results**: `python3 report.py | tee step2_1_results.txt`, download
   `step2_1/step2_1_results.txt`, then **stop the VM**.

If the VM stops mid-run: start it, reconnect, and rerun the same phase command -
finished stages are skipped.

## Reading the result
- **dG‡**: barrier in kcal/mol. Every 1.8 kcal/mol lower at 121 C is ~10x faster.
- **t1/2 at 121 C**: compare with a 45-90 min retort hold. Minutes or less = the
  step goes to completion during processing; days or more = barely happens.
- **vs none**: how many times faster the metal makes the step.
- **TS check**: "verified TS" means one imaginary frequency, with the motion on
  the reacting atoms. Otherwise the scan barrier is given as an upper-bound estimate.
- **Flags** at the bottom need a look before the numbers are used, especially:
  spin on the metal dropping (electron moved from sugar to metal - the oxidation
  step itself, which is the candidate for the quantum workflow) and spin contamination.

Uncertainty: about +/-3 kcal/mol (~50x in rate), more for the charged iron complexes.
Compare with claude/maillard-step2-benchmarks.md: Ea for fragment formation
~100-130 kJ/mol (A6); metals raise glyoxal 1.3-1.5x at 121 C (A4).

## Not in this step (next)
- Fe(II) + oxygen (Fenton) route - flagged by benchmark A4
- Electron transfer from enediolate to Cu(II)/Fe(III) - open-shell, quantum-relevant
- Fragments attacking lysine vs taurine - Step 2.2
