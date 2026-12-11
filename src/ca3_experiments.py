#!/usr/bin/env python3
"""Search, selection and evaluation of reduced CA3 networks.

Approach A optimizes the resting-state score and then tunes STDP; approach B,
used in the paper, optimizes resting state, firing rates and memory together.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pickle
import subprocess
import sys
from pathlib import Path
from statistics import mean

import optuna

from ca3_optimizer_original import (
    PAPER_REFERENCE_ID, CONNECTIVITY_POLICIES, TEMPLATE, build_original_network, build_config,
    expected_synapses, write_config
)
from memory_metrics import evaluate_memory, estimate_activity_cost, METRICS
from score_original_resting_adapter import score_trial as score_original_trial
from stdp_search import STDP_BOUNDS, STDP_POLICY, PC_PC_WMAX, suggest_stdp

COMPONENTS = ('silence', 'periodicity', 'firing', 'change')
MEMORY_PCC_OPTIMIZATION_POLICY = 'undefined_pcc_strict_below_valid_v22'
LEGACY_PROTOCOL_ID = 'source_gaussian_biology_paper_pcc_secondhalf_signed_legacy_v20'
REBALANCED_PROTOCOL_ID = 'source_gaussian_biology_paper_pcc_secondhalf_signed_rebalanced_v20'
INDEGREE_PROTOCOL_ID = 'source_gaussian_biology_paper_pcc_secondhalf_signed_indegree_v20'


def protocol_id_for(policy):
    return {
        'legacy': LEGACY_PROTOCOL_ID,
        'rebalanced': REBALANCED_PROTOCOL_ID,
        'indegree': INDEGREE_PROTOCOL_ID,
    }[policy]


def rate_match_score(rates_hz, targets_hz):
    """Smooth 0..1 measure of how close REST firing rates are to their targets."""
    parts = []
    for group, target in targets_hz.items():
        rate = float(rates_hz[group])
        parts.append(0.0 if rate <= 0 else 1.0 / (1.0 + math.log2(rate / float(target)) ** 2))
    return sum(parts) / len(parts)


def _storage(args, name):
    args.db_dir.mkdir(parents=True, exist_ok=True)
    return f'sqlite:///{(args.db_dir / (name + ".db")).resolve()}'


def make_sampler(name, seed, nsga2_population=50):
    """Use the same sampler names as the original optuna_scaled_nets_R.py."""
    if name == 'NSGAIISampler':
        if nsga2_population < 2:
            raise ValueError('NSGAII population must be at least 2')
        return optuna.samplers.NSGAIISampler(
            population_size=nsga2_population, seed=seed)
    if name == 'TPESampler':
        return optuna.samplers.TPESampler(seed=seed)
    raise ValueError(f'Unsupported sampler: {name}')


def _mfa_coupling_min(args):
    """Lower bounds for the two pathways that tie MFA_ORDEN cells to Pyramidal cells (None = off)."""
    gain = getattr(args, 'mfa_min_gain', None)
    prob = getattr(args, 'mfa_min_prob_factor', None)
    if gain is None and prob is None:
        return None
    return {'pairs': ((0, 2), (2, 0)), 'gain': gain, 'prob_factor': prob}


def _candidate(trial, args, for_memory=False):
    """Build a candidate; check assembly capacity only for memory experiments."""
    params, base = build_original_network(
        trial, args.scale, args.control_group_size, args.tune_background_currents,
        args.weighted_score, args.control_conductance,
        connectivity_policy=args.connectivity_policy,
        tune_stimulation_current=args.tune_stimulation_current,
        noisy_drive=getattr(args, 'noisy_drive', False),
        population_max={2: getattr(args, 'mfa_pop_max', None)},
        rate_targets=getattr(args, 'rate_targets', None),
        coupling_min=_mfa_coupling_min(args))
    if any(not 0 <= c['prob'] <= 1 for c in params.connInfo.values()):
        raise optuna.TrialPruned('Invalid connection probability')
    if any(g['pop'] < 1 for g in params.groupInfo.values()):
        raise optuna.TrialPruned('Empty cell population')
    if for_memory and params.groupInfo[0]['pop'] < args.num_patterns * max(args.assembly_sizes):
        raise optuna.TrialPruned('Insufficient pyramidal neurons for memory assemblies')
    return params, base


def run_one(params, base, args, folder, seed, assembly_size, stage, stdp=None,
            resolved_config=None):
    """Create config -> run C++ -> score biology -> optionally score memory."""
    folder.mkdir(parents=True, exist_ok=True)
    if resolved_config is None:
        cfg = build_config(params, args, seed, folder.resolve(), assembly_size,
                           stage, stdp_settings=stdp)
        cfg.update(num_patterns=args.num_patterns, test_size_fraction=args.cue_fraction,
                   score_window_ms=args.response_window_ms)
    else:
        if stage != 'PATTERN' or stdp is not None:
            raise ValueError('Resolved manual configurations are only for PATTERN without an STDP trial')
        cfg = dict(resolved_config)
        cfg.update(trial_folder=str(folder.resolve()), rand_seed=int(seed),
                   assembly_size=int(assembly_size), optimization_stage='PATTERN')
    if int(cfg['max_presentation_test']) != 1:
        raise ValueError('Exactly one test presentation per pattern is required')
    write_config(cfg, folder / 'config.txt')
    proc = subprocess.run([str(args.exe.resolve()), str((folder / 'config.txt').resolve())],
                          capture_output=True, text=True)
    (folder / 'simulation_stdout.log').write_text(proc.stdout)
    (folder / 'simulation_stderr.log').write_text(proc.stderr)
    if proc.returncode:
        raise RuntimeError(f'C++ simulation exited {proc.returncode}: {proc.stderr[-300:]}')
    if stage == 'PATTERN' and not (folder / 'simulation_done.txt').is_file():
        raise RuntimeError('Pattern-learning phases were not completed')

    bio = float(score_original_trial(cfg, folder, params, base))
    with (folder / f'{folder.name}_score.pkl').open('rb') as f:
        weighted = pickle.load(f)
    rest_rates_hz = {int(g): float(hz) for g, hz in json.loads(
        (folder / 'original_score_summary.json').read_text())['firing_rates_hz'].items()}
    metrics = {
        'biology_score': bio,
        'firing_rates_hz': rest_rates_hz,
        'rate_match_score': rate_match_score(rest_rates_hz, params.firing_rate),
        'biology_weighted_components': {k: float(weighted[k]) for k in COMPONENTS},
        'memory_score': None,
        'memory_metric': args.memory_metric,
        'total_neurons': sum(int(g['pop']) for g in params.groupInfo.values()),
        'expected_synapses': float(expected_synapses(params)),
        'connectivity_policy': args.connectivity_policy,
        'connection_probabilities': {
            f'{pre}{post}': float(conn['prob'])
            for (pre, post), conn in params.connInfo.items()},
        'expected_indegrees': {
            f'{pre}{post}': float(params.groupInfo[pre]['pop']) * float(conn['prob'])
            for (pre, post), conn in params.connInfo.items()},
        'seed': int(seed), 'assembly_size': assembly_size if stage == 'PATTERN' else None,
        'optimization_stage': stage,
        'biological_reference_id': PAPER_REFERENCE_ID,
        'reference_firing_rates_hz': dict(params.firing_rate),
        'stdp_alpha': float(cfg['stdp_alpha']),
        'stdp_tau': float(cfg['stdp_tau']),
        'stdp_wmax_00': float(cfg['wmax_00']),
        'startup_stim_neurons_0': int(cfg['startup_stim_neurons_0']),
        'startup_stim_duration_ms_0': int(cfg['startup_stim_duration_ms_0']),
        'startup_stim_current_0': float(cfg['startup_stim_current_0']),
        'biological_background_currents_used': [float(cfg[f'i_g{gid}_base']) for gid in range(3)],
        'memory_background_currents_used': [float(cfg[f'i_g{gid}_base']) for gid in range(3)],
        'memory_startup_current_used': (float(cfg['startup_stim_current_0'])
                                        if stage == 'PATTERN' else None),
    }
    if stage == 'PATTERN':
        memory = evaluate_memory(cfg, folder, response_window_ms=args.response_window_ms,
                                 test_time_offset_ms=args.test_time_offset_ms,
                                 metric=args.memory_metric)
        metrics.update(memory_score=float(memory['memory_score']),
                       memory_kopsick_pcc=float(memory['memory_kopsick_pcc']),
                       memory_f1=float(memory['memory_f1']),
                       reconstruction_pct=memory['mean_reconstruction_pct'],
                       target_reconstruction_pct=memory['mean_target_reconstruction_pct'],
                       pcc_optimization_penalty_applied=memory['pcc_optimization_penalty_applied'],
                       n_undefined_output_pcc=int(memory['n_undefined_output_pcc']),
                       omitted_recall=float(memory['mean_omitted_recall']),
                       off_target_specificity=float(memory['mean_off_target_specificity']),
                       full_cue_score_window_f1=float(memory['mean_full_cue_score_window_f1']),
                       full_cue_post_stim_f1=float(memory['mean_full_cue_post_stim_f1']))
    estimate_activity_cost(cfg, folder)
    (folder / 'experiment_metrics.json').write_text(json.dumps(metrics, indent=2))
    if stage == 'RESTING' and getattr(args, 'reduce_space', False):
        (folder / 'voltages.csv').unlink(missing_ok=True)
        (folder / 'rest_firing_rates_rest.csv').unlink(missing_ok=True)
        for gid in range(3):
            name = ''.join(c if (c.isalnum() or c in '_-') else '_'
                           for c in str(cfg[f'group_name_{gid}'])) or 'group'
            (folder / f'spikes_{name}_rest.txt').unlink(missing_ok=True)
    return metrics


def run_many(params, base, args, folder, seeds, stage, stdp=None,
             resolved_config=None):
    """RESTING runs per seed only; PATTERN runs per assembly size and seed."""
    if stage == 'RESTING':
        runs = [run_one(params, base, args, folder / f'seed_{seed}',
                        seed, 0, stage, stdp, resolved_config) for seed in seeds]
    elif stage == 'PATTERN':
        if params.groupInfo[0]['pop'] < args.num_patterns * max(args.assembly_sizes):
            raise ValueError('Insufficient pyramidal neurons for nonoverlapping assemblies')
        runs = [run_one(params, base, args, folder / f'assembly_{size}' / f'seed_{seed}',
                        seed, size, stage, stdp, resolved_config)
                for size in args.assembly_sizes for seed in seeds]
    else:
        raise ValueError(f'Unexpected optimization stage: {stage}')
    mean_optional = lambda key: (None if any(run[key] is None for run in runs)
                                 else mean(run[key] for run in runs))
    summary = {
        'biology_score': mean(r['biology_score'] for r in runs),
        'rate_match_score': mean(r['rate_match_score'] for r in runs),
        'firing_rates_hz': {g: mean(r['firing_rates_hz'][g] for r in runs) for g in runs[0]['firing_rates_hz']},
        'memory_score': mean(r['memory_score'] for r in runs) if stage == 'PATTERN' else None,
        'memory_metric': args.memory_metric,
        'pcc_optimization_penalty_applied': any(r.get('pcc_optimization_penalty_applied', False) for r in runs) if stage == 'PATTERN' else False,
        'memory_kopsick_pcc': mean(r['memory_kopsick_pcc'] for r in runs) if stage == 'PATTERN' else None,
        'memory_f1': mean(r['memory_f1'] for r in runs) if stage == 'PATTERN' else None,
        'reconstruction_pct': mean_optional('reconstruction_pct') if stage == 'PATTERN' else None,
        'biology_weighted_components': {
            k: mean(r['biology_weighted_components'][k] for r in runs) for k in COMPONENTS},
        'total_neurons': runs[0]['total_neurons'],
        'expected_synapses': runs[0]['expected_synapses'],
        'connectivity_policy': args.connectivity_policy,
        'connection_probabilities': runs[0]['connection_probabilities'],
        'expected_indegrees': runs[0]['expected_indegrees'],
        'startup_stim_current_0': runs[0]['startup_stim_current_0'],
        'memory_startup_current_used': runs[0]['memory_startup_current_used'],
        'biological_background_currents_used': runs[0]['biological_background_currents_used'],
        'memory_background_currents_used': runs[0]['memory_background_currents_used'],
        'n_runs': len(runs), 'seeds': list(seeds),
        'assembly_sizes': list(args.assembly_sizes) if stage == 'PATTERN' else [],
        'optimization_stage': stage,
        'individual_runs': runs, 'stdp_search_parameters': stdp,
    }
    if stage == 'PATTERN':
        for k in ('omitted_recall', 'off_target_specificity', 'full_cue_post_stim_f1',
                  'target_reconstruction_pct'):
            summary[k] = mean_optional(k)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'summary.json').write_text(json.dumps(summary, indent=2))
    return summary


def check_args(args):
    if args.NSGAII_population is not None and args.NSGAII_population < 2:
        raise ValueError('NSGAII population must be at least 2')
    if args.connectivity_policy not in CONNECTIVITY_POLICIES:
        raise ValueError(f'Unsupported connectivity policy: {args.connectivity_policy}')
    if args.scale <= 0 or args.n_seeds < 1 or args.trials < 1:
        raise ValueError('scale, n-seeds, trials must be positive')
    requires_patterns = args.command != 'optimize' or args.approach == 'joint'
    if requires_patterns:
        if not args.assembly_sizes or min(args.assembly_sizes) < 2 or args.num_patterns < 1:
            raise ValueError('Invalid assembly sizes or pattern count')
        if not 0 < args.cue_fraction < 1 or any(
                not 0 < int(size * args.cue_fraction) < size for size in args.assembly_sizes):
            raise ValueError('Cue must be a nonempty proper subset of each assembly')
    if not args.exe.is_file():
        raise FileNotFoundError(args.exe)
    if min(args.biology_weight, args.memory_weight) < 0 or args.biology_weight + args.memory_weight == 0:
        raise ValueError('At least one objective weight must be positive')
    if any(g not in (0, 1, 2) for g in args.control_group_size):
        raise ValueError('Only CA3 group IDs 0, 1, 2 are supported')
    if args.control_conductance and (args.control_conductance[0] < 0 or
                                     args.control_conductance[1] < args.control_conductance[0]):
        raise ValueError('Invalid conductance range')
    if getattr(args, 'rate_weight', 0.0) < 0:
        raise ValueError('rate-weight must not be negative')
    if getattr(args, 'mfa_pop_max', None) is not None and args.mfa_pop_max < 1:
        raise ValueError('mfa-pop-max must be at least 1')
    if getattr(args, 'mfa_min_gain', None) is not None:
        if args.control_conductance is None:
            raise ValueError('mfa-min-gain needs --control-conductance')
        if not float(args.control_conductance[0]) <= args.mfa_min_gain < float(args.control_conductance[1]):
            raise ValueError('mfa-min-gain must lie inside the --control-conductance range')
    if getattr(args, 'mfa_min_prob_factor', None) is not None and not 0.5 <= args.mfa_min_prob_factor <= 1.0:
        raise ValueError('mfa-min-prob-factor must be between 0.5 and 1')
    if getattr(args, 'rate_targets', None) is not None and any(hz <= 0 for hz in args.rate_targets):
        raise ValueError('rate-targets must be positive')
    if getattr(args, 'max_synapses', None) is not None and args.max_synapses <= 0:
        raise ValueError('max-synapses must be positive')
    if args.memory_metric not in METRICS:
        raise ValueError(f'Invalid memory metric: {args.memory_metric}')
    if args.test_time_offset_ms < 0 or not 0 < args.response_window_ms <= 210:
        raise ValueError('Invalid memory response window')


def _load_settings(args, require_stdp_policy=True, allow_historical_memory_protocol=False):
    """Reconstruct an optimized network using the exact settings of its study."""
    path = args.data_dir / args.study_name / 'study_settings.json'
    saved = json.loads(path.read_text())
    saved_policy = saved.get('connectivity_policy', 'legacy')
    args.connectivity_policy = saved_policy
    known_previous = {
        'legacy': 'source_gaussian_scoring_original_memory_1010ms_6samples_legacy_v16',
        'rebalanced': 'source_gaussian_scoring_original_memory_1010ms_6samples_rebalanced_v16',
        'indegree': 'source_gaussian_scoring_original_memory_1010ms_6samples_indegree_v16',
    }
    allowed = {protocol_id_for(saved_policy)}
    if allow_historical_memory_protocol:
        allowed.add(known_previous[saved_policy])
    if (saved.get('optimization_protocol_id') not in allowed or
            saved.get('biological_reference_id') != PAPER_REFERENCE_ID):
        raise ValueError('Incompatible biological source/protocol; use a compatible study')
    if require_stdp_policy and saved['approach'] == 'joint' and saved.get('stdp_policy') != STDP_POLICY:
        raise ValueError('Incompatible STDP search protocol')
    if saved.get('memory_metric') is not None:
        args.memory_metric = saved['memory_metric']
    elif saved.get('approach') == 'joint':
        args.memory_metric = 'f1'
    for k in ('approach', 'scale', 'control_group_size', 'tune_background_currents',
              'tune_stimulation_current',
              'weighted_score', 'control_conductance', 'assembly_sizes', 'num_patterns',
              'cue_fraction', 'response_window_ms', 'test_time_offset_ms', 'biology_weight',
              'memory_weight', 'seed', 'n_seeds', 'trials', 'connectivity_policy',
              'noisy_drive', 'rate_weight', 'mfa_pop_max', 'max_synapses', 'rate_targets',
              'mfa_min_gain', 'mfa_min_prob_factor'):
        if k in saved:
            setattr(args, k, saved[k])
    return saved


def _select_trials(trials, k):
    """Return the k highest-scoring completed Optuna trials."""
    ranked = sorted(
        (t for t in trials if t.state == optuna.trial.TrialState.COMPLETE),
        key=lambda t: (-t.value, t.number),
    )
    if not ranked:
        raise ValueError('No completed network trials')
    return ranked[:k]


def run_optimize(args):
    """Approach A: biology only. Approach B: biology + STDP in one Optuna trial."""
    check_args(args)
    if args.sampler is None:
        args.sampler = 'TPESampler'
    if args.NSGAII_population is None:
        args.NSGAII_population = 50
    study = optuna.create_study(study_name=args.study_name, storage=_storage(args, args.study_name),
                                direction='maximize', load_if_exists=True,
                                sampler=make_sampler(args.sampler, args.sampler_seed,
                                                     args.NSGAII_population))
    settings = {k: str(v.resolve()) if isinstance(v, Path) else v for k, v in vars(args).items()}
    settings.update(biological_reference_id=PAPER_REFERENCE_ID,
                    optimization_protocol_id=protocol_id_for(args.connectivity_policy),
                    stdp_policy=STDP_POLICY if args.approach == 'joint' else 'optimized_only_no_reference_or_fallback',
                    memory_pcc_optimization_policy=(MEMORY_PCC_OPTIMIZATION_POLICY if args.approach == 'joint' else None))
    filepath = args.data_dir / args.study_name / 'study_settings.json'
    filepath.parent.mkdir(parents=True, exist_ok=True)
    if study.trials and (study.user_attrs.get('optimization_protocol_id') != protocol_id_for(args.connectivity_policy) or
                         study.user_attrs.get('biological_reference_id') != PAPER_REFERENCE_ID or
                         (args.approach == 'joint' and study.user_attrs.get('memory_pcc_optimization_policy') != MEMORY_PCC_OPTIMIZATION_POLICY)):
        raise ValueError('Existing Optuna study uses a different protocol; use a new name')
    if filepath.exists():
        old = json.loads(filepath.read_text())
        permanent = ('approach', 'scale', 'assembly_sizes', 'num_patterns', 'cue_fraction', 'memory_metric',
                     'seed', 'n_seeds', 'weighted_score', 'control_group_size',
                     'control_conductance', 'tune_background_currents', 'tune_stimulation_current',
                     'connectivity_policy', 'response_window_ms',
                     'test_time_offset_ms', 'biology_weight', 'memory_weight',
                     'biological_reference_id', 'optimization_protocol_id', 'stdp_policy',
                     'memory_pcc_optimization_policy',
                     'sampler', 'sampler_seed', 'NSGAII_population', 'noisy_drive',
                     'rate_weight', 'mfa_pop_max', 'max_synapses', 'rate_targets',
                     'mfa_min_gain', 'mfa_min_prob_factor')
        defaults = {'connectivity_policy': 'legacy', 'noisy_drive': False,
                    'rate_weight': 0.0, 'mfa_pop_max': None, 'max_synapses': None,
                    'rate_targets': None, 'mfa_min_gain': None, 'mfa_min_prob_factor': None}
        if any(old.get(k, defaults.get(k)) != settings[k]
               for k in permanent):
            raise ValueError('Study settings changed; use a new study name')
    else:
        filepath.write_text(json.dumps(settings, indent=2))
    study.set_user_attr('biological_reference_id', PAPER_REFERENCE_ID)
    study.set_user_attr('optimization_protocol_id', protocol_id_for(args.connectivity_policy))
    study.set_user_attr('memory_metric', args.memory_metric)
    if args.approach == 'joint':
        study.set_user_attr('memory_pcc_optimization_policy', MEMORY_PCC_OPTIMIZATION_POLICY)
    study.set_user_attr('sampler', args.sampler)
    study.set_user_attr('sampler_seed', args.sampler_seed)
    study.set_user_attr('NSGAII_population', args.NSGAII_population)

    def objective(trial):
        stage = 'RESTING' if args.approach == 'biology' else 'PATTERN'
        params, base = _candidate(trial, args, for_memory=(stage == 'PATTERN'))
        stdp = suggest_stdp(trial) if stage == 'PATTERN' else None
        budget = getattr(args, 'max_synapses', None)
        if budget is not None:
            count = float(expected_synapses(params))
            if count > budget:
                trial.set_user_attr('expected_synapses', count)
                trial.set_user_attr('total_neurons', sum(int(g['pop']) for g in params.groupInfo.values()))
                trial.set_user_attr('synapse_budget_exceeded', True)
                penalty = -10.0 - (count - budget) / budget
                print(f'{args.approach} trial {trial.number}: {count:.0f} expected synapses exceeds '
                      f'{budget:.0f}; not simulated, objective={penalty:.4f}', flush=True)
                return penalty
        folder = args.data_dir / args.study_name / f'trial_{trial.number:05d}' / 'optimization'
        try:
            result = run_many(params, base, args, folder,
                              range(args.seed, args.seed + args.n_seeds), stage, stdp)
        except (OSError, ValueError, RuntimeError) as e:
            raise optuna.TrialPruned(f'Simulation failed: {e}') from e
        trial.set_user_attr('biology_score', result['biology_score'])
        trial.set_user_attr('biology_weighted_components', result['biology_weighted_components'])
        trial.set_user_attr('memory_score', result['memory_score'])
        if stage == 'PATTERN':
            trial.set_user_attr('pcc_optimization_penalty_applied', result['pcc_optimization_penalty_applied'])
        trial.set_user_attr('total_neurons', result['total_neurons'])
        trial.set_user_attr('expected_synapses', result['expected_synapses'])
        trial.set_user_attr('connectivity_policy', args.connectivity_policy)
        trial.set_user_attr('startup_stim_current_0', result['startup_stim_current_0'])
        trial.set_user_attr('connection_probabilities', result['connection_probabilities'])
        trial.set_user_attr('expected_indegrees', result['expected_indegrees'])
        score = (result['biology_score'] if stage == 'RESTING' else
                 args.biology_weight * result['biology_score'] +
                 args.memory_weight * result['memory_score'])
        score += getattr(args, 'rate_weight', 0.0) * result['rate_match_score']
        trial.set_user_attr('rate_match_score', result['rate_match_score'])
        trial.set_user_attr('firing_rates_hz', {str(g): hz for g, hz in result['firing_rates_hz'].items()})
        print(f'{args.approach} trial {trial.number}: bio={result["biology_score"]:.4f} '
              f'memory={result["memory_score"]}, rates={result["rate_match_score"]:.3f}, '
              f'objective={score:.4f}', flush=True)
        return score

    if getattr(args, 'enqueue_json', None) and not study.trials:
        seeds = json.loads(Path(args.enqueue_json).read_text())
        for seed_params in (seeds if isinstance(seeds, list) else [seeds]):
            study.enqueue_trial(seed_params)
    study.optimize(objective, n_trials=args.trials)
    complete = [t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]
    print(f'Completed {len(complete)} trials; best={study.best_value:.4f}' if complete else 'No valid trials')


def run_tune_stdp(args):
    """Approach A stage 2: separate A/tau Optuna search for each frozen network."""
    saved_biology_settings = _load_settings(args)
    check_args(args)
    if args.sampler is None:
        args.sampler = saved_biology_settings.get('sampler') or 'TPESampler'
    if args.NSGAII_population is None:
        args.NSGAII_population = saved_biology_settings.get('NSGAII_population') or 50
    if args.approach != 'biology' or args.stdp_study_name == args.study_name:
        raise ValueError('tune-stdp requires Approach A and a distinct STDP study name')
    if min(args.stdp_trials, args.stdp_seeds, args.validation_seeds) < 1 or args.select_k < 0:
        raise ValueError('Invalid STDP trial/seed/selection counts')
    bio_seeds = set(range(args.seed, args.seed + args.n_seeds))
    stdp_seed = args.seed if args.stdp_seed is None else args.stdp_seed
    validation_seed = args.seed if args.validation_seed is None else args.validation_seed
    search_seeds = list(range(stdp_seed, stdp_seed + args.stdp_seeds))
    validation_seeds = list(range(validation_seed, validation_seed + args.validation_seeds))

    biology = optuna.load_study(study_name=args.study_name, storage=_storage(args, args.study_name))
    completed = [t for t in biology.trials if t.state == optuna.trial.TrialState.COMPLETE]
    if args.network_trial is not None:
        selected = [t for t in completed if t.number == args.network_trial]
        if not selected:
            raise ValueError('Requested biology trial is not complete')
    elif args.select_k == 0:
        selected = sorted(completed, key=lambda t: t.number)
    else:
        selected = _select_trials(completed, args.select_k)
    if not selected:
        raise ValueError('No completed biological networks')

    root = args.data_dir / args.study_name / 'stdp_tuning' / args.stdp_study_name
    root.mkdir(parents=True, exist_ok=True)
    manifest_path = root / 'manifest.json'
    metadata = {
        'protocol_version': 'multi_network_stdp_v1',
        'optimization_protocol_id': protocol_id_for(args.connectivity_policy), 'biological_reference_id': PAPER_REFERENCE_ID,
        'biology_study_name': args.study_name, 'stdp_stage_prefix': args.stdp_study_name,
        'network_trials_requested': [t.number for t in selected],
        'candidate_selection': ('explicit' if args.network_trial is not None else
                                'all_completed' if args.select_k == 0 else 'top'),
        'optimization_objective': f'memory_{args.memory_metric}_for_each_fixed_network',
        'selection_metric': f'memory_{args.memory_metric}_on_validation_runs',
        'memory_metric': args.memory_metric,
        'memory_pcc_optimization_policy': MEMORY_PCC_OPTIMIZATION_POLICY,
        'biology_seeds': sorted(bio_seeds), 'stdp_search_seeds': search_seeds,
        'stdp_selection_seeds': validation_seeds,
        'stdp_trials_per_network': args.stdp_trials,
        'stdp_bounds': STDP_BOUNDS, 'stdp_policy': STDP_POLICY,
        'fixed_wmax_00': PC_PC_WMAX,
        'sampler': args.sampler, 'sampler_seed': args.sampler_seed,
        'NSGAII_population': args.NSGAII_population,
    }
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text())
        if any(old.get(k) != json.loads(json.dumps(v)) for k, v in metadata.items()):
            raise ValueError('STDP study settings changed; choose a new STDP study name')
    records = []
    for frozen in selected:
        child_name = f'{args.stdp_study_name}__network_{frozen.number:05d}'
        folder = root / f'network_{frozen.number:05d}'
        record = {'network_trial': frozen.number, 'status': 'failed',
                  'biology_score': float(frozen.value), 'stdp_study_name': child_name,
                  'total_neurons': frozen.user_attrs.get('total_neurons', ''),
                  'expected_synapses': frozen.user_attrs.get('expected_synapses', ''), 'error': ''}
        try:
            params, base = _candidate(optuna.trial.FixedTrial(frozen.params), args, for_memory=True)
            study = optuna.create_study(study_name=child_name, storage=_storage(args, child_name),
                                        direction='maximize', load_if_exists=True,
                                        sampler=make_sampler(args.sampler, args.sampler_seed + frozen.number,
                                                             args.NSGAII_population))

            def objective(trial):
                stdp = suggest_stdp(trial)
                try:
                    result = run_many(params, base, args, folder / f'trial_{trial.number:05d}',
                                      search_seeds, 'PATTERN', stdp)
                except (OSError, ValueError, RuntimeError) as e:
                    raise optuna.TrialPruned(f'STDP simulation failed: {e}') from e
                trial.set_user_attr('fixed_biology_trial', frozen.number)
                trial.set_user_attr('memory_score', result['memory_score'])
                trial.set_user_attr('pcc_optimization_penalty_applied', result['pcc_optimization_penalty_applied'])
                return float(result['memory_score'])

            study.optimize(objective, n_trials=max(0, args.stdp_trials - len(study.trials)))
            chosen = dict(study.best_trial.params)
            if set(chosen) != set(STDP_BOUNDS):
                raise ValueError('STDP study must contain alpha and tau only')
            valid = run_many(params, base, args, folder / 'selection_validation',
                             validation_seeds, 'PATTERN', chosen)
            record.update(status='complete', stdp_training_memory_score=float(study.best_value),
                          selection_memory_score=float(valid['memory_score']),
                          selection_reconstruction_pct=valid['reconstruction_pct'],
                          selection_memory_f1=float(valid['memory_f1']),
                          stdp_alpha=float(chosen['stdp_alpha']), stdp_tau=float(chosen['stdp_tau']))
        except (OSError, ValueError, RuntimeError) as e:
            record['error'] = str(e)
            print(f'Network {frozen.number}: {e}', file=sys.stderr)
        records.append(record)
        success = [r for r in records if r['status'] == 'complete']
        winner = max(success, key=lambda r: (r['selection_memory_score'], r['biology_score'])) if success else None
        manifest = {**metadata, 'results': records,
                    'best_network_trial_by_validation': winner['network_trial'] if winner else None}
        manifest_path.write_text(json.dumps(manifest, indent=2))
        fields = ('network_trial', 'status', 'biology_score', 'stdp_study_name',
                  'stdp_training_memory_score', 'selection_memory_score', 'selection_reconstruction_pct',
                  'selection_memory_f1', 'stdp_alpha', 'stdp_tau',
                  'total_neurons', 'expected_synapses', 'error')
        with (root / 'network_stdp_results.csv').open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
            writer.writeheader()
            writer.writerows(records)
    if not success:
        raise RuntimeError('No network completed STDP optimization and validation')
    print(f'STDP tuned for {len(success)}/{len(selected)} networks; validation-selected: '
          f'{manifest["best_network_trial_by_validation"]}')


def _completed_trial_exact(study, trial_number):
    """Require an exact completed trial ID; never silently use best/latest."""
    match = [trial for trial in study.trials if trial.number == trial_number]
    if not match:
        raise ValueError(f'Optuna network trial {trial_number} does not exist')
    selected = match[0]
    if selected.state != optuna.trial.TrialState.COMPLETE or not selected.params:
        raise ValueError(f'Optuna network trial {trial_number} is not complete')
    return selected


def _optimized_memory_stdp(args, network_trial):
    """Read existing optimized STDP; never run an Optuna search here."""
    if args.approach == 'joint':
        if args.stdp_study_name:
            raise ValueError('Joint trials include STDP; omit --stdp-study-name')
        selected = network_trial
        description = f'joint trial {network_trial.number}'
    else:
        if not args.stdp_study_name:
            raise ValueError('Optimized STDP for a biology-only trial requires --stdp-study-name from tune-stdp')
        child_name = f'{args.stdp_study_name}__network_{network_trial.number:05d}'
        try:
            study = optuna.load_study(study_name=child_name,
                                      storage=_storage(args, child_name))
        except (KeyError, optuna.exceptions.OptunaError) as exc:
            raise ValueError(f'No optimized STDP study {child_name}; run tune-stdp for this network') from exc
        complete = [t for t in study.trials
                    if t.state == optuna.trial.TrialState.COMPLETE and t.value is not None]
        if not complete:
            raise ValueError(f'No completed optimized STDP trials in {child_name}')
        selected = max(complete, key=lambda t: t.value)
        if selected.user_attrs.get('fixed_biology_trial') != network_trial.number:
            raise ValueError('STDP study is not linked to the selected biology trial')
        description = f'{child_name} trial {selected.number}'
    missing = set(STDP_BOUNDS) - set(selected.params)
    if missing:
        raise ValueError(f'Optimized memory parameters missing: {sorted(missing)}')
    return {k: float(selected.params[k]) for k in STDP_BOUNDS}, description


def run_test_memory(args):
    """One network memory test: full manual, or trial biology + chosen memory source."""
    if not args.exe.is_file():
        raise FileNotFoundError(f'C++ executable does not exist: {args.exe}')
    chosen_stdp = None
    if args.source == 'manual':
        if args.trial_number is not None or args.memory_config is not None or args.stdp_study_name:
            raise ValueError('Fully manual network mode uses --manual-config only')
        if args.memory_params != 'manual':
            raise ValueError('--memory-params optimized requires --source trial')
        from manual_memory import (
            read_manual_spec, build_manual_network, build_manual_config,
            manual_experiment_settings,
        )
        spec = read_manual_spec(args.manual_config)
        memory = manual_experiment_settings(spec)
        params, base = build_manual_network(spec)
        args.approach = 'manual'
        args.connectivity_policy = 'manual_explicit'
        args.num_patterns = memory['num_patterns']
        args.assembly_sizes = [memory['assembly_size']]
        args.cue_fraction = memory['test_size_fraction']
        args.response_window_ms = memory['score_window_ms']
        args.test_time_offset_ms = memory['test_time_offset_ms']
        args.seed = memory['rand_seed'] if args.test_seed is None else args.test_seed
        args.memory_metric = spec.get('memory_metric', args.memory_metric)
        args.n_seeds = 1
        target = args.output_dir or (args.data_dir / 'manual_memory_tests' / (args.study_name or 'manual_default'))
        cfg = build_manual_config(spec, params, target, args.seed, memory['assembly_size'])
        provenance = {'source': 'manual', 'manual_config': str(args.manual_config.resolve()),
                      'manual_parameters': spec, 'seed': args.seed}
    else:
        if args.trial_number is None or args.trial_number < 0:
            raise ValueError('Trial source requires --trial-number N (N >= 0)')
        if not args.study_name:
            raise ValueError('Trial source requires --study-name')
        if args.manual_config != Path('manual_memory_defaults.json'):
            raise ValueError('Trial source uses --memory-config, not --manual-config')
        study_settings = _load_settings(args, require_stdp_policy=False,
                                        allow_historical_memory_protocol=True)
        if args.memory_params == 'optimized':
            args.memory_metric = 'kopsick_pcc' 
        if args.approach not in ('biology', 'joint'):
            raise ValueError('Selected Optuna study must have approach biology or joint')
        if args.memory_params == 'manual':
            if args.stdp_study_name:
                raise ValueError('--stdp-study-name only applies to --memory-params optimized')
            from memory_test import read_memory_test_spec, build_trial_memory_config
            memory_path = args.memory_config or Path('memory_test_defaults.json')
            memory_spec = read_memory_test_spec(memory_path)
            memory = memory_spec['memory']
            args.num_patterns = memory['num_patterns']
            args.assembly_sizes = [memory['assembly_size']]
            args.cue_fraction = memory['test_size_fraction']
            args.response_window_ms = memory['score_window_ms']
            args.test_time_offset_ms = memory['test_time_offset_ms']
            args.memory_metric = memory_spec['memory_metric']
            args.seed = memory['rand_seed'] if args.test_seed is None else args.test_seed
        else:
            if args.memory_config is not None:
                raise ValueError('--memory-config applies only to --memory-params manual')
            args.seed = args.seed if args.test_seed is None else args.test_seed
        args.n_seeds = 1
        check_args(args)
        study = optuna.load_study(study_name=args.study_name,
                                  storage=_storage(args, args.study_name))
        frozen = _completed_trial_exact(study, args.trial_number)
        params, base = _candidate(optuna.trial.FixedTrial(frozen.params), args,
                                  for_memory=True)
        target = args.output_dir or (args.data_dir / args.study_name /
                                     'memory_tests' / f'trial_{frozen.number:05d}' /
                                     args.memory_params)
        if args.memory_params == 'manual':
            cfg = build_trial_memory_config(params, memory_spec, target, args.seed)
            stdp_description = str(memory_path.resolve())
        else:
            cfg = None
            chosen_stdp, stdp_description = _optimized_memory_stdp(args, frozen)
        provenance = {
            'source': ('trial_biology_manual_memory' if args.memory_params == 'manual'
                       else 'trial_biology_optimized_memory'),
            'stdp_source': ('memory_config_not_optuna' if args.memory_params == 'manual'
                            else stdp_description),
            'study': args.study_name,
            'approach': args.approach,
            'network_trial_number': frozen.number,
            'biological_optuna_parameters': {k: v for k, v in frozen.params.items()
                                             if k not in STDP_BOUNDS},
            'saved_study_settings': str(args.data_dir / args.study_name / 'study_settings.json'),
            'original_study_memory_metric': study_settings.get('memory_metric'),
            'test_memory_metric': args.memory_metric,
            'memory_params': args.memory_params,
            'memory_parameters_from': stdp_description,
            'stdp_parameters': chosen_stdp if chosen_stdp is not None else memory_spec['stdp'],
            'seed': args.seed,
        }
        if args.memory_params == 'manual':
            provenance['memory_config'] = str(memory_path.resolve())
            provenance['memory_parameters'] = memory_spec
    result = run_many(params, base, args, target, [args.seed], 'PATTERN',
                      stdp=chosen_stdp, resolved_config=cfg)
    target.mkdir(parents=True, exist_ok=True)
    (target / 'test_memory_source.json').write_text(json.dumps(provenance, indent=2))
    print(f'Memory test complete, source={args.source}, memory_params={args.memory_params}, '
          f'metric={args.memory_metric}, score={result["memory_score"]:.6f}, '
          f'results={target}', flush=True)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(dest='command', required=True)

    def common(p, study_required=True):
        p.add_argument('--exe', type=Path, required=True)
        p.add_argument('--study-name', required=study_required,
                       default=None)
        p.add_argument('--db-dir', type=Path, default=Path('./study_dbs'))
        p.add_argument('--data-dir', type=Path, default=Path('./results'))
        p.add_argument('--scale', type=float, default=0.0001)
        p.add_argument('--assembly-sizes', type=int, nargs='+', default=[20])
        p.add_argument('--num-patterns', type=int, default=3)
        p.add_argument('--cue-fraction', type=float, default=0.5)
        p.add_argument('--control-group-size', type=int, nargs='*', default=[])
        p.add_argument('--connectivity-policy', choices=CONNECTIVITY_POLICIES, default='legacy',
                       help='legacy=old absolute p search; rebalanced=preserve expected pathway totals; indegree=preserve incoming contacts per postsynaptic neuron')
        p.add_argument('--tune-background-currents', action='store_true')
        p.add_argument('--noisy-drive', action='store_true',
                       help='Paper-style per-ms lognormal background current; Optuna searches mu per population. '
                            'Replaces the constant background currents (needs the noisy-drive C++ build)')
        p.add_argument('--rate-weight', type=float, default=0.0,
                       help='Adds rate_weight * rate_match_score (0..1, smooth closeness of REST rates to '
                            'their targets) to the optimization objective. Default 0 = original objective')
        p.add_argument('--mfa-pop-max', type=float, default=None,
                       help='Upper limit of the MFA_ORDEN population multiplier (default: the original 10)')
        p.add_argument('--mfa-min-gain', type=float, default=None,
                       help='Lower bound of the gain multiplier on Pyramidal->MFA_ORDEN and '
                            'MFA_ORDEN->Pyramidal (default: the general lower bound)')
        p.add_argument('--mfa-min-prob-factor', type=float, default=None,
                       help='Lower bound of the connection probability on those two pathways, as a '
                            'multiple of the scaled probability (default 0.5)')
        p.add_argument('--rate-targets', type=float, nargs=3, default=None,
                       metavar=('PYRAMIDAL_HZ', 'BASKET_HZ', 'MFA_HZ'),
                       help='Resting firing-rate targets for this study, replacing the values in '
                            'ca3_reference_params.json (default: those values, Kopsick 2024 Table 3)')
        p.add_argument('--max-synapses', type=float, default=None,
                       help='Synapse budget: a candidate whose expected synapse count exceeds this is not '
                            'simulated and receives a penalty objective (default: no limit)')
        p.add_argument('--tune-stimulation-current', '--control-stimulation-current',
                       '--control_stimulation_current',
                       action='store_true', dest='tune_stimulation_current', default=True,
                       help='Optuna searches pyramidal startup current 5000..30000 pA (default on); the chosen value drives REST and all memory phases')
        p.add_argument('--no-tune-stimulation-current', action='store_false',
                       dest='tune_stimulation_current',
                       help='Opt out of startup-current search; use fixed 4500 pA for all phases')
        p.add_argument('--weighted-score', action='store_true')
        p.add_argument('--control-conductance', type=float, nargs=2)
        p.add_argument('--response-window-ms', type=int, default=int(TEMPLATE['base_simulation']['score_window_ms']),
                       help='Deprecated compatibility setting, ignored by PCC and F1; both use the second half of gamma')
        p.add_argument('--memory-metric', choices=METRICS, default='kopsick_pcc',
                       help='Optuna objective: signed Kopsick (2024) PCC reconstruction (default) or cue-excluded F1, both scored over the second half of gamma')
        p.add_argument('--test-time-offset-ms', type=int, default=0)
        p.add_argument('--trials', type=int, default=30)
        p.add_argument('--n-seeds', type=int, default=1)
        p.add_argument('--seed', type=int, default=10,
                       help='Simulation seed shared by both approaches and all stages by default')
        p.add_argument('--biology-weight', type=float, default=0.5)
        p.add_argument('--memory-weight', type=float, default=0.5)
        p.add_argument('--sampler-seed', type=int, default=42)
        p.add_argument('--sampler', choices=('TPESampler', 'NSGAIISampler'),
                       default=None, help='Optuna sampler (default for optimization: TPE; A2 inherits A1 sampler)')
        p.add_argument('--NSGAII_population', '--nsga2-population', type=int, default=None,
                       help='NSGA-II population size (default: 50)')

    opt = cmds.add_parser('optimize', help='Optimize biological-only or joint network')
    common(opt)
    opt.add_argument('--approach', required=True, choices=('biology', 'joint'))
    opt.add_argument('--enqueue-json', type=Path, default=None,
                     help='JSON of Optuna parameter values to run as the first trial of a new study')
    opt.add_argument('--reduce-space', action='store_true',
                     help='After biological scoring, remove raw REST monitor data; plots are already disabled')
    tune = cmds.add_parser('tune-stdp', help='A: optimize STDP for every frozen biological network')
    common(tune)
    tune.add_argument('--stdp-study-name', required=True)
    tune.add_argument('--network-trial', type=int)
    tune.add_argument('--select-k', type=int, default=0)
    tune.add_argument('--stdp-trials', type=int, default=200)
    tune.add_argument('--stdp-seed', type=int, default=None,
                      help='Defaults to the biology study simulation --seed')
    tune.add_argument('--stdp-seeds', type=int, default=1)
    tune.add_argument('--validation-seed', type=int, default=None,
                      help='Defaults to the biology study simulation --seed')
    tune.add_argument('--validation-seeds', type=int, default=1)
    single = cmds.add_parser('test-memory',
                             help='Run memory using an entire manual network, or trial biology plus a manual memory JSON')
    common(single, study_required=False)
    single.add_argument('--source', choices=('manual', 'trial'), required=True,
                        help='manual=complete manual network; trial=selected Optuna biology with manual or optimized memory settings')
    single.add_argument('--manual-config', type=Path, default=Path('manual_memory_defaults.json'),
                        help='Full network + memory configuration for --source manual')
    single.add_argument('--memory-config', type=Path,
                        help='Memory-only JSON for --source trial and --memory-params manual (default: memory_test_defaults.json)')
    single.add_argument('--memory-params', choices=('manual', 'optimized'), default='manual',
                        help='Trial biology always inherited; manual reads memory JSON, optimized uses saved Optuna STDP')
    single.add_argument('--stdp-study-name',
                        help='For optimized memory with a biology-only trial: prefix from tune-stdp')
    single.add_argument('--trial-number', '--network-trial', type=int, dest='trial_number',
                        help='Exact completed biological or joint Optuna trial')
    single.add_argument('--test-seed', type=int,
                        help='Optional override of memory JSON rand_seed')
    single.add_argument('--output-dir', type=Path,
                        help='Destination directory for this one network test')

    args = parser.parse_args(argv)
    try:
        args.data_dir = args.data_dir.resolve()
        {'optimize': run_optimize, 'tune-stdp': run_tune_stdp,
         'test-memory': run_test_memory}[args.command](args)
    except (ValueError, OSError, RuntimeError, optuna.exceptions.OptunaError) as e:
        parser.exit(2, f'Error: {e}\n')


if __name__ == '__main__':
    main()
