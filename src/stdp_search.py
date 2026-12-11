"""Search ranges for the pyramidal-to-pyramidal STDP amplitude and time constant.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from __future__ import annotations

STDP_BOUNDS = {
    'stdp_alpha': (0.005, 0.06),
    'stdp_tau': (1.0, 20.0),
}
PC_PC_WMAX = 21.8181818181818
STDP_POLICY = 'optimized_alpha_tau_reference_pc_max_v4_few_ms'


def suggest_stdp(trial):
    """Optimize only two STDP parameters, never the maximum weight."""
    return {
        key: float(trial.suggest_float(key, low, high))
        for key, (low, high) in STDP_BOUNDS.items()
    }


def apply_stdp_override(cfg, search):
    """Set Optuna-chosen alpha/tau and fixed original PC->PC maximum weight."""
    if search is None:
        raise ValueError('Optimized STDP settings are required for training')
    missing = set(STDP_BOUNDS) - set(search)
    if missing:
        raise ValueError(f'Missing STDP search parameters: {sorted(missing)}')
    unexpected = set(search) - set(STDP_BOUNDS)
    if unexpected:
        raise ValueError(f'Unexpected STDP parameters (ceiling must not be optimized): {sorted(unexpected)}')
    for key, (low, high) in STDP_BOUNDS.items():
        val = float(search[key])
        if not low <= val <= high:
            raise ValueError(f'{key} outside [{low}, {high}]: {val}')

    assembly_size = int(cfg['assembly_size'])
    if assembly_size <= 0:
        raise ValueError('assembly_size must be positive')
    cfg['stdp_alpha'] = float(search['stdp_alpha'])
    cfg['stdp_tau'] = float(search['stdp_tau'])
    cfg['wmax_00'] = PC_PC_WMAX
    if cfg['wmax_00'] <= float(cfg['winit_00']):
        raise ValueError('Fixed STDP ceiling is not above starting PC-PC weight')
    return cfg
