"""Memory tests of a network given by explicit parameter values instead of an Optuna trial.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path
from types import SimpleNamespace

from ca3_optimizer_original import (
    TEMPLATE, build_config, full_scale_three_group_network,
    published_firing_targets_for,
)
from networkParams import scaleNet
from original_params import Params
from stdp_search import PC_PC_WMAX

IDS = (0, 1, 2)
PAIRS = tuple(f'{p}{q}' for p in IDS for q in IDS)
IZH_KEYS = ('C', 'k', 'Vr', 'Vt', 'a', 'b', 'Vmin', 'Vpeak', 'd')
MEMORY_KEYS = (
    'num_patterns', 'assembly_size', 'test_size_fraction',
    'max_presentation_train', 'max_presentation_test',
    'injected_current', 'stim_duration', 'num_spikes',
    'inter_stim_interval', 'step_duration',
    'score_window_ms', 'test_time_offset_ms', 'rand_seed',
)
STP_KEYS = ('u', 'tauu', 'taux', 'tdampa', 'tdgabaa')


def _finite(value, name):
    if isinstance(value, bool):
        raise ValueError(f'{name}: bool is not a numeric value')
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f'{name}: nonfinite value')
    return result


def _integer(value, name, minimum=0):
    if isinstance(value, bool) or int(value) != value or int(value) < minimum:
        raise ValueError(f'{name}: integer >= {minimum} required')
    return int(value)


def generate_manual_template(scale=None):
    """Make an editable template from the same source neuron model."""
    groups, connections = full_scale_three_group_network()
    if scale is not None:
        groups, connections = scaleNet(groups, connections, float(scale))
    for gid, count, current in ((0, 162, 500), (1, 7, 350), (2, 8, 350)):
        groups[gid]['pop'] = count
        groups[gid]['backI'] = float(current)
    manual = {
        '_description': (
            'EDIT THESE VALUES before your manual test. The population counts and '
            'connection parameters are source C++ starting values by default (no scaleNet), not an Optuna trial. '
            'Only probability, initial weight and conductance enter CARLsim for each connection; '
            'source g, delays and other unused connection fields are intentionally omitted. '
            'Network intrinsics are taken from the current source model.'
        ),
        'populations': {str(g): groups[g] for g in IDS},
        'connections': {f'{p}{q}': {key: connections[(p, q)][key] for key in ('prob', 'range_med', 'cond')}
                        for p in IDS for q in IDS},
        'stp': copy.deepcopy(TEMPLATE['stp']),
        'stdp': {'stdp_alpha': 0.0529829545454545, 'stdp_tau': 20.0},
        'startup_stim_current': 12000.0,
        'memory': {
            'num_patterns': 3, 'assembly_size': 20, 'test_size_fraction': 0.5,
            'max_presentation_train': 50, 'max_presentation_test': 1,
            'injected_current': 10000.0, 'stim_duration': 20,
            'num_spikes': 20, 'inter_stim_interval': 210,
            'step_duration': 1, 'score_window_ms': 5,
            'test_time_offset_ms': 0, 'rand_seed': 10,
        },
    }
    return manual


def read_manual_spec(path):
    with Path(path).open() as handle:
        manual = json.load(handle)
    if not isinstance(manual, dict):
        raise ValueError('Manual memory file must be a JSON object')
    expected = {'_description', 'populations', 'connections', 'stp', 'stdp',
                'startup_stim_current', 'memory'}
    unknown = set(manual) - expected
    unknown -= {'noise'}
    missing = expected - set(manual) - {'_description'}
    if unknown or missing:
        raise ValueError(f'Manual keys: missing={sorted(missing)}, unexpected={sorted(unknown)}')
    return manual


def build_manual_network(spec):
    """Construct Params directly; no optuna trial and no probability scaling."""
    if set(spec['populations']) != {'0', '1', '2'}:
        raise ValueError('Manual populations must explicitly include 0, 1, and 2')
    if set(spec['connections']) != set(PAIRS):
        raise ValueError('Manual connections must explicitly include all nine pathways')
    groups, conns = {}, {}
    _, source_conn = full_scale_three_group_network()
    for gid in IDS:
        src = copy.deepcopy(spec['populations'][str(gid)])
        required = {'nType', 'ei', 'pop', 'backI', 'refractory', *IZH_KEYS}
        if set(src) != required:
            raise ValueError(f'population {gid}: expected {sorted(required)}, found {sorted(src)}')
        groups[gid] = src
        src['pop'] = _integer(src['pop'], f'population {gid} size', 1)
        src['refractory'] = _integer(src['refractory'], f'population {gid} refractory', 0)
        src['backI'] = _finite(src['backI'], f'population {gid} backI')
        for key in IZH_KEYS:
            src[key] = _finite(src[key], f'population {gid} {key}')
        if gid == 0 and src['ei'] != 'e':
            raise ValueError('Pyramidal population must be excitatory')
        if gid in (1, 2) and src['ei'] != 'i':
            raise ValueError('Basket and MFA_ORDEN populations must be inhibitory')
    for pair in PAIRS:
        values = copy.deepcopy(spec['connections'][pair])
        required = {'prob', 'range_med', 'cond'}
        if set(values) != required:
            raise ValueError(f'connection {pair}: editable keys are exactly {sorted(required)}')
        for key in required:
            values[key] = _finite(values[key], f'connection {pair} {key}')
        if not 0 <= values['prob'] <= 1:
            raise ValueError(f'connection {pair}: probability must be in [0, 1]')
        if values['cond'] <= 0 or values['range_med'] < 0:
            raise ValueError(f'connection {pair}: positive conductance and nonnegative weight required')
        p, q = int(pair[0]), int(pair[1])
        src = copy.deepcopy(source_conn[(p, q)])
        src.update(values)
        conns[(p, q)] = src
    if groups[0]['pop'] < int(spec['memory']['num_patterns']) * int(spec['memory']['assembly_size']):
        raise ValueError('Too few pyramidal neurons for nonoverlapping assemblies')
    params = Params(groups, conns, 5000)
    params.setFiringRates(published_firing_targets_for(groups))
    params.setWeighting(False)
    base = Params(copy.deepcopy(groups), copy.deepcopy(conns), 5000)
    base.setFiringRates(copy.deepcopy(params.firing_rate))
    return params, base


def manual_experiment_settings(spec):
    settings = dict(spec['memory'])
    if set(settings) != set(MEMORY_KEYS):
        raise ValueError(f'Manual memory settings must contain exactly {sorted(MEMORY_KEYS)}')
    for key in ('num_patterns', 'assembly_size', 'max_presentation_train',
                'max_presentation_test', 'stim_duration', 'num_spikes',
                'step_duration', 'rand_seed'):
        settings[key] = _integer(settings[key], key, 1)
    for key in ('inter_stim_interval', 'score_window_ms', 'test_time_offset_ms'):
        settings[key] = _integer(settings[key], key, 0)
    for key in ('injected_current', 'test_size_fraction'):
        settings[key] = _finite(settings[key], key)
    if settings['max_presentation_test'] != 1:
        raise ValueError('Exactly one test presentation per pattern is required')
    if settings['assembly_size'] < 2 or not 0 < settings['test_size_fraction'] < 1:
        raise ValueError('Invalid assembly size or cue fraction')
    if not 0 < int(settings['assembly_size'] * settings['test_size_fraction']) < settings['assembly_size']:
        raise ValueError('Cue must be a nonempty proper subset of assembly')
    if settings['stim_duration'] // settings['num_spikes'] // settings['step_duration'] < 1:
        raise ValueError('Stimulus duration too short for num_spikes and step_duration')
    if settings['score_window_ms'] > 210 or settings['test_time_offset_ms'] < 0:
        raise ValueError('Invalid memory scoring parameters')
    return settings


def build_manual_config(spec, params, folder, seed, assembly_size):
    """Build a valid PATTERN config without invoking the optimized-STDP rule."""
    memory = manual_experiment_settings(spec)
    cfg = build_config(params, SimpleNamespace(), seed, Path(folder), assembly_size, 'RESTING')
    cfg.update(memory)
    cfg.update(rand_seed=int(seed), trial_folder=str(Path(folder).resolve()),
               assembly_size=int(assembly_size), optimization_stage='PATTERN')
    cfg['startup_stim_current_0'] = _finite(spec['startup_stim_current'], 'startup_stim_current')
    if cfg['startup_stim_current_0'] < 0:
        raise ValueError('Startup current must not be negative')
    stdp = spec['stdp']
    if set(stdp) != {'stdp_alpha', 'stdp_tau'}:
        raise ValueError('Manual STDP requires stdp_alpha and stdp_tau')
    cfg['stdp_alpha'] = _finite(stdp['stdp_alpha'], 'stdp_alpha')
    cfg['stdp_tau'] = _finite(stdp['stdp_tau'], 'stdp_tau')
    if cfg['stdp_alpha'] < 0 or cfg['stdp_tau'] <= 0:
        raise ValueError('Manual STDP alpha must be >= 0 and tau > 0')
    cfg['wmax_00'] = PC_PC_WMAX
    for path in PAIRS:
        if path != '00':
            cfg[f'wmax_{path}'] = cfg[f'winit_{path}']
    if float(cfg['winit_00']) >= PC_PC_WMAX:
        raise ValueError('P->P initial weight must be less than fixed maximum')
    if set(spec['stp']) != set(PAIRS):
        raise ValueError('Manual STP must explicitly include all nine pathways')
    for path, entry in spec['stp'].items():
        if set(entry) != set(STP_KEYS):
            raise ValueError(f'STP pathway {path} has missing/extra fields')
        for key, value in entry.items():
            val = _finite(value, f'STP {path} {key}')
            if val < 0 or (key == 'u' and val > 1):
                raise ValueError(f'Invalid STP parameter {key} for pathway {path}')
            cfg[f'stp_{key}_{path}'] = val
    noise = spec.get('noise')
    if noise is not None:
        if set(noise) - {'mu', 'sigma', 'sigma_pattern_0'} or len(noise.get('mu', [])) != 3 or len(noise.get('sigma', [])) != 3:
            raise ValueError('noise needs mu and sigma lists of three values, and optionally sigma_pattern_0')
        for gid in IDS:
            sigma = _finite(noise['sigma'][gid], f'noise sigma {gid}')
            if sigma < 0:
                raise ValueError('noise sigma must not be negative')
            cfg[f'bg_noise_mu_{gid}'] = _finite(noise['mu'][gid], f'noise mu {gid}')
            cfg[f'bg_noise_sigma_{gid}'] = sigma
        if 'sigma_pattern_0' in noise:
            cfg['bg_noise_sigma_pattern_0'] = _finite(noise['sigma_pattern_0'], 'noise sigma_pattern_0')
    return cfg
