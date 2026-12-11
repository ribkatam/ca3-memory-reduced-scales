#!/usr/bin/env bash
# Joint search at scale 0.0001 (study ca3_joint_mfa_v1).
# Usage: bash run_B_joint_mfa.sh /absolute/path/to/build/ca3_main
# Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
set -euo pipefail
STUDY_NAME=${STUDY_NAME:-ca3_joint_mfa_v1}
TRIALS=${TRIALS:-300}
SAMPLER=${SAMPLER:-TPESampler}
MEMORY_METRIC=${MEMORY_METRIC:-kopsick_pcc_strict}
python src/ca3_experiments.py optimize --approach joint --exe "${1:-./build/ca3_main}" \
  --study-name "$STUDY_NAME" --memory-metric "$MEMORY_METRIC" --scale 0.0001 --assembly-sizes 20 \
  --biology-weight 0.5 --memory-weight 0.5 --rate-weight "${RATE_WEIGHT:-0.25}" \
  --noisy-drive --tune-stimulation-current \
  --control-conductance 0 5 --control-group-size 1 2 --mfa-pop-max "${MFA_POP_MAX:-30}" \
  --mfa-min-gain "${MFA_MIN_GAIN:-1.0}" --mfa-min-prob-factor "${MFA_MIN_PROB_FACTOR:-1.0}" \
  --max-synapses "${MAX_SYNAPSES:-20000}" \
  --connectivity-policy legacy --trials "$TRIALS" --n-seeds "${N_SEEDS:-1}" --seed "${SIM_SEED:-10}" \
  --sampler "$SAMPLER" --enqueue-json seeds_mfa.json \
  --db-dir ./study_dbs --data-dir ./results
