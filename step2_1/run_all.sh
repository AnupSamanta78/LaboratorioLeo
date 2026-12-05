#!/usr/bin/env bash
# LaboratorioLeo Step 2.1 - run all 9 reactions in parallel, then print the report.
#   JOBS     reactions at once           (default 9 = all at once)
#   THREADS  CPU threads per reaction     (default: cores / JOBS)
#   MEM      MB of memory per reaction    (default 12000)
#   ONLY     space-separated subset, e.g. ONLY="C_none C_Cu C_Fe3"
# Rerunning skips finished stages, so it is safe after a stop or crash.
set -u
cd "$(dirname "$0")"
JOBS=${JOBS:-9}
NCORES=$(nproc)
THREADS=${THREADS:-$(( NCORES / JOBS ))}
[ "$THREADS" -lt 1 ] && THREADS=1
export OMP_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS
export MEM=${MEM:-12000}
mkdir -p logs results

[ -f reactions.json ] || python3 build_reactions.py

# order: quickest first (route C, no water shuttle), iron last
NAMES=${ONLY:-"C_none A2_none B2_none C_Cu A2_Cu B2_Cu C_Fe3 A2_Fe3 B2_Fe3"}
echo "Running on $NCORES cores: $JOBS jobs x $THREADS threads, ${MEM} MB each"
echo "Reactions: $NAMES"

for n in $NAMES; do
  if [ -f "results/$n.json" ]; then echo "[$n] already done"; continue; fi
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 20; done
  echo "[$(date +%H:%M:%S)] start $n"
  ( python3 run_reaction.py "$n" > "logs/$n.log" 2>&1; \
    echo "[$(date +%H:%M:%S)] end $n (exit $?) - $(grep -o 'DONE.*' logs/$n.log | tail -1)" ) &
  sleep 5
done
wait
python3 report.py | tee step2_1_results.txt
