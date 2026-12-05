#!/usr/bin/env bash
# LaboratorioLeo Step 2.2 DFT pilot: both reactions in parallel (24 cores each), then the report.
# Strict settings throughout (no LOOSE). Rerunning skips finished stages.
set -u
cd "$(dirname "$0")"
mkdir -p logs results
export OMP_NUM_THREADS=24 MKL_NUM_THREADS=24 OPENBLAS_NUM_THREADS=24 MEM=40000 NSCAN=10
for n in D_tau D_lys; do
  if [ -f "results/$n.json" ]; then echo "[$n] already done"; continue; fi
  echo "[$(date +%H:%M:%S)] start $n"
  nohup python3 run_reaction.py "$n" > "logs/$n.log" 2>&1 &
  sleep 5
done
wait
python3 report_pilot.py | tee pilot_results.txt
