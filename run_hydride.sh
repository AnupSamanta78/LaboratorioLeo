#!/usr/bin/env bash
# LaboratorioLeo Step 2.2 follow-up: taurine hydride shift, all 48 cores, then the report.
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=48 MKL_NUM_THREADS=48 OPENBLAS_NUM_THREADS=48 MEM=80000 NSCAN=10
echo "[$(date +%H:%M:%S)] start F_tau"
python3 hydride_tau.py > logs/F_tau.log 2>&1
python3 report_hydride.py | tee hydride_results.txt
