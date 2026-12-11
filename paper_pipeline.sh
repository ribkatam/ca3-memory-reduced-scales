#!/usr/bin/env bash
# One procedure for every network scale: search, ranking, selection, paper runs, archive.
# Usage (project root): bash paper_pipeline.sh SCALE      SCALE: 0.0001, 0.001 or 0.01
# Overrides: STUDY, N_TRIALS (200), SELECT_SEEDS (6,7,8,9,10), EXE (./build/ca3_main); DRY_RUN=1 prints commands.
# Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
set -euo pipefail
SCALE=${1:?Give the scale, for example: bash paper_pipeline.sh 0.001}
EXE=${EXE:-./build/ca3_main}
N_TRIALS=${N_TRIALS:-200}
SELECT_SEEDS=${SELECT_SEEDS:-6,7,8,9,10}
TAG=$(python3 -c "import sys; print('s' + f'{float(sys.argv[1]):.10f}'.rstrip('0').split('.')[1])" "$SCALE")
if [ "$TAG" = "s0001" ]; then DEFAULT_STUDY=ca3_joint_mfa_v1; else DEFAULT_STUDY=ca3_joint_mfa_${TAG}_v1; fi
STUDY=${STUDY:-$DEFAULT_STUDY}
OUT=paper_outputs_${TAG}
mkdir -p "$OUT"
run() { if [ "${DRY_RUN:-0}" = "1" ]; then echo "DRY_RUN: $*"; else "$@"; fi; }
say() { echo; echo "=== $(date '+%F %T')  $* ==="; }

say "0 record of code and environment -> $OUT/provenance.txt"
{
  echo "host $(hostname)   date $(date '+%F %T')   scale $SCALE   study $STUDY"
  echo "trials $N_TRIALS   selection seeds $SELECT_SEEDS   reporting seeds 11-20 (baseline), 11-15 (tests)"
  python3 -c "import sys, optuna, numpy, scipy; print('python', sys.version.split()[0], ' optuna', optuna.__version__, ' numpy', numpy.__version__, ' scipy', scipy.__version__)"
  (nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null || echo "no nvidia-smi") | sed 's/^/gpu /'
  echo "--- md5 of code (compare between machines; the binary may differ, the sources must not)"
  md5sum src/*.py src/*.cpp ca3_reference_params.json paper_pipeline.sh run_B_joint_scale.sh top_trials.py \
         validate_seeds.py paper_experiments.py "$EXE" 2>/dev/null || true
} > "$OUT/provenance.txt"
SNAP=$(strings "$EXE" | grep -c CA3_SAVE_FIG2_WEIGHTS || true)
if [ "${SNAP:-0}" -eq 0 ]; then
  echo "STOP: $EXE was built before the weight-snapshot code was added. Rebuild it, then run this again."; exit 1
fi

say "1 search: $STUDY to $N_TRIALS trials"
if pgrep -af "study-name $STUDY " | grep -v pgrep >/dev/null; then
  echo "STOP: a search for $STUDY is still running on this machine. Wait for it, or stop it with: pkill -f 'study-name $STUDY '"; exit 1
fi
HAVE=$(python3 -c "
import sys, optuna
n = sys.argv[1]
try:
    print(len(optuna.load_study(study_name=n, storage=f'sqlite:///study_dbs/{n}.db').trials))
except Exception:
    print(0)" "$STUDY")
LEFT=$(( N_TRIALS - HAVE )); [ "$LEFT" -lt 0 ] && LEFT=0
echo "$STUDY has $HAVE trials; $LEFT to run"
if [ "$LEFT" -gt 0 ]; then
  run env SCALE="$SCALE" TRIALS="$LEFT" STUDY_NAME="$STUDY" bash run_B_joint_scale.sh "$EXE"
fi

say "2 ranking: top 3 by objective among trials 0..$((N_TRIALS - 1)) -> $OUT/top.txt"
FIRST_TRIALS=$N_TRIALS python3 top_trials.py "$STUDY" > "$OUT/top.txt"
cat "$OUT/top.txt"
TOP=$(tail -1 "$OUT/top.txt" | awk '$2 == "validate_seeds.py" {for (i = 4; i <= NF; i++) printf "%s ", $i}')
[ -n "$TOP" ] || { echo "STOP: no simulated trials in $STUDY"; exit 1; }

say "3 selection: trials $TOP on seeds $SELECT_SEEDS -> $OUT/validate.txt"
if grep -q "^SELECTED trial" "$OUT/validate.txt" 2>/dev/null; then
  echo "already done"
else
  if [ "${DRY_RUN:-0}" = "1" ]; then echo "DRY_RUN: VALIDATE_SEEDS=$SELECT_SEEDS python3 validate_seeds.py $STUDY $TOP"
  else VALIDATE_SEEDS=$SELECT_SEEDS python3 validate_seeds.py "$STUDY" $TOP > "$OUT/validate.txt"; fi
fi
if [ "${DRY_RUN:-0}" = "1" ]; then echo "DRY_RUN: stopping before the paper runs"; exit 0; fi
grep "^SELECTED" "$OUT/validate.txt"
TRIAL=$(sed -n 's/^SELECTED trial \([0-9]*\):.*/\1/p' "$OUT/validate.txt")
[ -n "$TRIAL" ] || { echo "STOP: no trial passed on every seed; see $OUT/validate.txt"; exit 1; }
echo "$TRIAL" > "$OUT/selected_trial.txt"

say "4 paper runs: $STUDY trial $TRIAL"
CA3_SAVE_FIG2_WEIGHTS=1 python3 paper_experiments.py "$STUDY" "$TRIAL" final > "$OUT/paper_experiments_baseline.txt"
python3 paper_experiments.py "$STUDY" "$TRIAL" | tee "$OUT/paper_experiments.txt"

say "5 archive -> $OUT.tar.gz"
PAPER=results/$STUDY/paper/$(printf 'trial_%05d' "$TRIAL")
cp "$PAPER"/paper_results.csv "$PAPER"/paper_summary.csv "$PAPER"/network_parameters.csv "$OUT"/ 2>/dev/null || true
tar -czf "$OUT.tar.gz" --exclude='neuron_*.dat' --exclude='weights_*.dat' --exclude='*.pkl' \
    --exclude='simulation_std*.log' "$OUT" "$PAPER"
ls -lh "$OUT.tar.gz"
echo "DONE: scale $SCALE, study $STUDY, selected trial $TRIAL"
