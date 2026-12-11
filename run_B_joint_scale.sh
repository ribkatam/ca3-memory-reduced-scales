#!/usr/bin/env bash
# Joint search at another scale, with the same settings as run_B_joint_mfa.sh.
# Usage: SCALE=0.001 bash run_B_joint_scale.sh /absolute/path/to/build/ca3_main
# Overrides: MAX_SYNAPSES, ASSEMBLY, STUDY_NAME, TRIALS, SEEDS_FILE.
# Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
set -euo pipefail
SCALE=${SCALE:?Set the scale, for example: SCALE=0.0003 bash run_B_joint_scale.sh ./build/ca3_main}
TAG=$(python3 -c "import sys; print('s' + f'{float(sys.argv[1]):.10f}'.rstrip('0').split('.')[1])" "$SCALE")
STUDY_NAME=${STUDY_NAME:-ca3_joint_mfa_${TAG}_v1}
MAX_SYNAPSES=${MAX_SYNAPSES:-$(python3 -c "import sys; print(round(20000 * float(sys.argv[1]) / 0.0001))" "$SCALE")}
ASSEMBLY=${ASSEMBLY:-$(python3 -c "import sys, math; print(2 * round(10 * (float(sys.argv[1]) / 0.0001) ** (math.log(275 / 20) / math.log(10000))))" "$SCALE")}
TRIALS=${TRIALS:-200}
SEEDS_FILE=${SEEDS_FILE:-seeds_scale_${TAG}.json}
ENQUEUE=()
if [ -f "$SEEDS_FILE" ]; then ENQUEUE=(--enqueue-json "$SEEDS_FILE"); fi
echo "study $STUDY_NAME: scale $SCALE, budget $MAX_SYNAPSES synapses, assemblies of $ASSEMBLY cells, $TRIALS trials, starting points: ${ENQUEUE[1]:-none}"
python src/ca3_experiments.py optimize --approach joint --exe "${1:-./build/ca3_main}" \
  --study-name "$STUDY_NAME" --memory-metric "${MEMORY_METRIC:-kopsick_pcc_strict}" --scale "$SCALE" --assembly-sizes "$ASSEMBLY" \
  --biology-weight 0.5 --memory-weight 0.5 --rate-weight "${RATE_WEIGHT:-0.25}" \
  --noisy-drive --tune-stimulation-current \
  --control-conductance 0 5 --control-group-size 1 2 --mfa-pop-max "${MFA_POP_MAX:-30}" \
  --mfa-min-gain "${MFA_MIN_GAIN:-1.0}" --mfa-min-prob-factor "${MFA_MIN_PROB_FACTOR:-1.0}" \
  --max-synapses "$MAX_SYNAPSES" \
  --connectivity-policy legacy --trials "$TRIALS" --n-seeds "${N_SEEDS:-1}" --seed "${SIM_SEED:-10}" \
  --sampler "${SAMPLER:-TPESampler}" "${ENQUEUE[@]}" \
  --db-dir ./study_dbs --data-dir ./results
