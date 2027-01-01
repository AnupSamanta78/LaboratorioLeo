#!/usr/bin/env bash
# run_step3c_classical.sh: LaboratorioLeo Step 3c, complete classical study in one run (no QPU).
#
#   1. step3c_survey.py           DFT survey: Q1 sugar-Fe-O2, Q2 Fenton, Q3 radicals vs taurine/lysine
#   2. sqd_sugar_feo2.py classical  CASCI + NEVPT2 for [Fe(H2O)3(enediolate)(O2)]+  (decides Q1 by the
#                                   pre-registered criteria in the Step 3c plan doc)
#   3. sqd_sugar_feo2.py classical  same protocol on the water-only control [Fe(H2O)5(O2)]2+ (12 orbitals,
#                                   as Step 3b) so the Q1 comparison is like for like
#   4. one VM shutdown at the end (Google Compute Engine only; never on a Mac)
#
# Usage (on pka-study, in the folder with both .py files):
#   chmod +x run_step3c_classical.sh
#   nohup ./run_step3c_classical.sh > step3c_all.log 2>&1 &
#   Extra options go to the survey, e.g.:  ./run_step3c_classical.sh --radicals OH,HO2,O2m   (drops ferryl scans)
# Control:
#   touch step3c/STOP   graceful stop of the survey; the NEVPT2 stages still run on whatever finished, then shutdown
#   kill <pid> / Ctrl-C  stops everything WITHOUT shutdown; re-running the same command resumes every stage
#   NO_SHUTDOWN=1 ./run_step3c_classical.sh ...   never shut down
# The QPU stage (sqd_sugar_feo2.py submit/analyze) is not run. The seeds it needs are saved, so it can be
# added later without redoing anything.
set -u
SURVEY_OUT=${SURVEY_OUT:-step3c}
S2_OUT=${S2_OUT:-sugar_feo2}
CTRL_OUT=${CTRL_OUT:-sugar_feo2_control}
LOG() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

interrupted=0
trap 'interrupted=1; LOG "Interrupted: stopping without shutdown (re-run to resume)."; kill 0; exit 130' INT TERM

LOG "Step 3c classical study: self-tests"
python3 step3c_survey.py --self-test >/dev/null 2>&1 || { LOG "step3c_survey.py self-test FAILED: not starting"; exit 1; }
python3 sqd_sugar_feo2.py --self-test >/dev/null 2>&1 || { LOG "sqd_sugar_feo2.py self-test FAILED: not starting"; exit 1; }

LOG "Stage 1/3: DFT survey (resumable) -> $SURVEY_OUT/summary.md"
python3 step3c_survey.py --out "$SURVEY_OUT" --no-shutdown "$@"
LOG "Stage 1 finished (exit $?)"

LOG "Stage 2/3: CASCI + NEVPT2, sugar-Fe-O2 (28 qubits-equivalent active space) -> $S2_OUT/report.md"
python3 sqd_sugar_feo2.py classical --survey "$SURVEY_OUT" --out "$S2_OUT" --no-shutdown
LOG "Stage 2 finished (exit $?)"

LOG "Stage 3/3: CASCI + NEVPT2, water-only control (12 orbitals, as Step 3b) -> $CTRL_OUT/report.md"
python3 sqd_sugar_feo2.py classical --survey "$SURVEY_OUT" --system A_FeO2 --ncas 12 --min-sugar 0 \
        --out "$CTRL_OUT" --no-shutdown
LOG "Stage 3 finished (exit $?)"

LOG "Done. Read: $SURVEY_OUT/summary.md, $S2_OUT/report.md, $CTRL_OUT/report.md"
if [ "${NO_SHUTDOWN:-0}" = "1" ]; then
  LOG "NO_SHUTDOWN=1: leaving the VM running."
elif grep -q "Google" /sys/class/dmi/id/product_name 2>/dev/null; then
  LOG "Shutting down the VM in 2 minutes (cancel: sudo shutdown -c)."
  sudo shutdown -h +2
else
  LOG "Not a Google Compute Engine VM: no shutdown."
fi
