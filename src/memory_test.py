"""Memory protocol and STDP settings from a JSON file, applied to a network from an Optuna trial.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from ca3_optimizer_original import build_config
from manual_memory import manual_experiment_settings
from memory_metrics import METRICS
from stdp_search import PC_PC_WMAX


def read_memory_test_spec(path):
    """Validate and normalize an editable memory-only JSON file."""
    with Path(path).open(encoding='utf-8') as f:
        spec = json.load(f)
    if not isinstance(spec, dict):
        raise ValueError('Memory config must be a JSON object')
    valid = {'_description', 'memory', 'stdp', 'memory_metric'}
    missing = {'memory', 'stdp', 'memory_metric'} - set(spec)
    extra = set(spec) - valid
    if missing or extra:
        raise ValueError(f'Memory config keys: missing={sorted(missing)}, unexpected={sorted(extra)}')
    if spec['memory_metric'] not in METRICS:
        raise ValueError(f'memory_metric must be one of {METRICS}')
    settings = manual_experiment_settings(spec)
    stdp = spec['stdp']
    if not isinstance(stdp, dict) or set(stdp) != {'stdp_alpha', 'stdp_tau'}:
        raise ValueError('Memory config STDP must have exactly stdp_alpha and stdp_tau')
    numeric = {}
    for key in ('stdp_alpha', 'stdp_tau'):
        value = stdp[key]
        if isinstance(value, bool):
            raise ValueError(f'{key} must be a real number')
        numeric[key] = float(value)
        if not math.isfinite(numeric[key]):
            raise ValueError(f'{key} must be finite')
    if numeric['stdp_alpha'] < 0 or numeric['stdp_tau'] <= 0:
        raise ValueError('Memory STDP requires alpha >= 0 and tau > 0')
    if settings['injected_current'] < 0:
        raise ValueError('Memory injected current cannot be negative')
    return {'memory': settings, 'stdp': numeric, 'memory_metric': spec['memory_metric']}


def build_trial_memory_config(params, memory_spec, folder, seed):
    """Keep trial biology intact; overlay only the manual memory protocol."""
    settings = memory_spec['memory']
    assembly_size = int(settings['assembly_size'])
    if int(params.groupInfo[0]['pop']) < settings['num_patterns'] * assembly_size:
        raise ValueError('Too few Pyramidal neurons for requested memory patterns')
    cfg = build_config(params, None, int(seed), Path(folder), assembly_size, 'RESTING')
    cfg.update(settings)
    cfg.update(rand_seed=int(seed), trial_folder=str(Path(folder).resolve()),
               assembly_size=assembly_size, optimization_stage='PATTERN')
    cfg['stdp_alpha'] = memory_spec['stdp']['stdp_alpha']
    cfg['stdp_tau'] = memory_spec['stdp']['stdp_tau']
    cfg['wmax_00'] = PC_PC_WMAX
    if cfg['wmax_00'] <= float(cfg['winit_00']):
        raise ValueError('Fixed P->P STDP max weight must exceed selected trial initial weight')
    return cfg
