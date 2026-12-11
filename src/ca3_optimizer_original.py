#!/usr/bin/env python3
"""Network reduction, candidate parameter ranges and resting-state scoring for the CA3 search.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
Uses the network scaling (scaleNet) and resting-state score (objective.py) of Kilgore et al. (2026).
"""
import argparse
import copy
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import optuna

from networkParams import getCA3FullScaleNew, scaleNet
from original_params import Params
from score_original_resting_adapter import score_trial

ROOT = Path(__file__).resolve().parent.parent
FULL_SCALE_GROUP_IDS = (0, 2, 6)
TEMPLATE = json.loads((ROOT / 'ca3_reference_params.json').read_text())
REFERENCE = TEMPLATE['biological_reference']
PAPER_REFERENCE_ID = REFERENCE['reference_id']


def published_firing_targets_for(group_info):
    """Read the retained CA3 reference rates from ca3_reference_params.json."""
    names = REFERENCE['active_group_indices_after_limitGroups_0_2_6']
    rates = REFERENCE['model_resting_rate_mean_hz']
    if set(group_info) != {int(k) for k in names}:
        raise ValueError(f'Reference populations must have IDs {sorted(names)}')
    for key, expected_name in names.items():
        actual_name = str(group_info[int(key)]['nType'])
        if actual_name.strip().lower() != expected_name.strip().lower():
            raise ValueError(f'Unexpected cell type for group {key}: '
                             f'{actual_name} != {expected_name}')
    return {int(key): float(rates[key]) for key in names}


def full_scale_three_group_network():
    """The first optimizer's `limitGroups=[0,2,6]` filtering, in source order."""
    groupInfo, connInfo = getCA3FullScaleNew()
    limitGroups = [0, 2, 6]

    groupNum = {}
    i=0
    for g in limitGroups:
        groupNum[g] = i
        i+=1

    groupTmp = {}
    connTmp = {}
    for k in groupInfo.keys():
        if k in limitGroups:
            groupTmp[groupNum[k]] = groupInfo[k]

    for (pre,post) in connInfo.keys():
        if pre in limitGroups and post in limitGroups:
            connTmp[(groupNum[pre],groupNum[post])] = connInfo[(pre,post)]

    groupInfo = groupTmp
    connInfo = connTmp
    return groupInfo, connInfo


BACKGROUND_CURRENT_BOUNDS = {0: (90.0, 300.0), 1: (350.0, 500.0), 2: (200.0, 400.0)}
PROBABILITY_MULTIPLIER_BOUNDS_BY_PATH = {}
CONDUCTANCE_MULTIPLIER_BOUNDS_BY_PATH = {}
POPULATION_MULTIPLIER_BOUNDS = (0.9, 10.0)
NOISE_SIGMA = {0: 1.5, 1: 1.0, 2: 1.25}
NOISE_SIGMA_PATTERN_PYRAMIDAL = 1.0
NOISE_MU_PAPER = {0: 4.0, 1: 5.5, 2: 4.0}
NOISE_MU_BOUNDS = {0: (3.0, 5.5), 1: (4.5, 6.0), 2: (3.0, 5.5)}


def _conductance_bounds(pair, default):
    return CONDUCTANCE_MULTIPLIER_BOUNDS_BY_PATH.get(pair, default)


def _probability_bounds(pair, default):
    return PROBABILITY_MULTIPLIER_BOUNDS_BY_PATH.get(pair, default)


def original_probability_search(trial, group_info, conn_info, control_conductance=None,
                                coupling_min=None):
    """Reproduce the supplied original optimizer's ABSOLUTE probability search."""
    for (pre, post), conn in conn_info.items():
        name = f"{group_info[pre]['nType']}->{group_info[post]['nType']}"
        if control_conductance is not None:
            low_g, high_g = map(float, control_conductance)
            if coupling_min and (pre, post) in coupling_min['pairs'] and coupling_min.get('gain') is not None:
                low_g = max(low_g, float(coupling_min['gain']))
            conn['cond'] *= trial.suggest_float(
                f'{name} cond multiplier', low_g, high_g)
        p_scaled = float(conn['prob'])
        low_p = 0.5 * p_scaled
        if coupling_min and (pre, post) in coupling_min['pairs'] and coupling_min.get('prob_factor') is not None:
            low_p = max(low_p, float(coupling_min['prob_factor']) * p_scaled)
        if group_info[pre]['ei'] == 'i':
            high_p = 1.0
        else:
            high_p = 1.0 if p_scaled >= 0.5 else 2.0 * p_scaled
        low_p = min(low_p, high_p)
        if not (0.0 <= low_p <= high_p <= 1.0):
            raise ValueError(f'Invalid original probability range for {name}: {low_p}, {high_p}')
        conn['prob'] = trial.suggest_float(f'{name} p', low_p, high_p)


CONNECTIVITY_POLICIES = ('legacy', 'rebalanced', 'indegree')
DEFAULT_PROBABILITY_MULTIPLIER_BOUNDS = (0.5, 2.0)


def expected_connections_by_pair(group_info, conn_info):
    """Expected directed connection counts, using the original scaleNet convention."""
    return {
        pair: conn['prob'] * group_info[pair[0]]['pop'] * group_info[pair[1]]['pop']
        for pair, conn in conn_info.items()
    }


def expected_indegrees_by_pair(group_info, conn_info):
    """Expected incoming contacts PER postsynaptic neuron in the scaled network."""
    return {
        pair: float(conn['prob']) * int(group_info[pair[0]]['pop'])
        for pair, conn in conn_info.items()
    }


def rebase_probabilities_preserving_indegree(group_info, conn_info, scaled_indegrees):
    """Preserve expected incoming contacts PER postsynaptic neuron after resizing."""
    for (pre, post), conn in conn_info.items():
        n_pre = int(group_info[pre]['pop'])
        n_post = int(group_info[post]['pop'])
        if n_pre <= 0 or n_post <= 0:
            raise ValueError(f'Non-positive population for {(pre, post)}')
        target = float(scaled_indegrees[(pre, post)])
        if not math.isfinite(target) or target < 0:
            raise ValueError(f'Invalid scaled indegree for {(pre, post)}: {target}')
        conn['prob'] = min(1.0, target / n_pre)


def rebase_probabilities_after_population_change(group_info, conn_info, scaled_counts):
    """Preserve scaled pathway *total* expected connections after population changes."""
    for (pre, post), conn in conn_info.items():
        possible = int(group_info[pre]['pop']) * int(group_info[post]['pop'])
        if possible <= 0:
            raise ValueError(f'Non-positive possible connection count for {(pre, post)}')
        target = float(scaled_counts[(pre, post)])
        if not math.isfinite(target) or target < 0:
            raise ValueError(f'Invalid scaled connection target for {(pre, post)}: {target}')
        conn['prob'] = min(1.0, target / possible)


def rebalanced_probability_search(trial, group_info, conn_info,
                                  control_conductance=None,
                                  multiplier_bounds=DEFAULT_PROBABILITY_MULTIPLIER_BOUNDS):
    """Search fixed probability multipliers, keeping Optuna distributions stable."""
    low, high = map(float, multiplier_bounds)
    if not (0 < low <= 1 <= high):
        raise ValueError('Probability multiplier range must straddle 1 and be positive')
    for (pre, post), conn in conn_info.items():
        name = f"{group_info[pre]['nType']}->{group_info[post]['nType']}"
        pair = (pre, post)
        if control_conductance is not None:
            low_g, high_g = _conductance_bounds(pair, control_conductance)
            conn['cond'] *= trial.suggest_float(
                f'{name} cond multiplier', low_g, high_g
            )
        low_p, high_p = _probability_bounds(pair, (low, high))
        m = trial.suggest_float(f'{name} p multiplier', low_p, high_p)
        conn['prob'] = min(1.0, conn['prob'] * m)


def build_original_network(trial, scale_factor, control_group_size,
                           tune_background_currents, weighted_score,
                           control_conductance=None, connectivity_policy='rebalanced',
                           probability_multiplier_bounds=DEFAULT_PROBABILITY_MULTIPLIER_BOUNDS,
                           tune_stimulation_current=False, noisy_drive=False,
                           population_max=None, rate_targets=None, coupling_min=None):
    group_info, conn_info = full_scale_three_group_network()

    group_info, conn_info = scaleNet(group_info, conn_info, scale_factor)

    if connectivity_policy not in CONNECTIVITY_POLICIES:
        raise ValueError(f'Unknown connectivity policy: {connectivity_policy}')
    firing_rates = published_firing_targets_for(group_info)
    if rate_targets is not None:
        if len(rate_targets) != len(firing_rates):
            raise ValueError('rate-targets needs one value per population')
        firing_rates = {g: float(hz) for g, hz in zip(sorted(firing_rates), rate_targets)}

    scaled_counts = expected_connections_by_pair(group_info, conn_info)
    scaled_indegrees = expected_indegrees_by_pair(group_info, conn_info)
    if connectivity_policy == 'legacy':
        base_params = Params(copy.deepcopy(group_info), copy.deepcopy(conn_info), 5000)
        base_params.setFiringRates(firing_rates)

    if control_group_size is not None:
        for g in control_group_size:
            pop_low, pop_high = POPULATION_MULTIPLIER_BOUNDS
            if population_max and population_max.get(g) is not None:
                pop_high = float(population_max[g])
            group_info[g]['pop'] *= trial.suggest_float(
                f"{group_info[g]['nType']} pop multiplier", pop_low, pop_high
            )
            group_info[g]['pop'] = round(group_info[g]['pop'])

    if connectivity_policy in ('rebalanced', 'indegree'):
        if connectivity_policy == 'rebalanced':
            rebase_probabilities_after_population_change(group_info, conn_info, scaled_counts)
        else:
            rebase_probabilities_preserving_indegree(group_info, conn_info, scaled_indegrees)

        base_params = Params(copy.deepcopy(group_info), copy.deepcopy(conn_info), 5000)
        base_params.setFiringRates(firing_rates)
        rebalanced_probability_search(
            trial, group_info, conn_info, control_conductance,
            probability_multiplier_bounds
        )
    else:
        original_probability_search(trial, group_info, conn_info, control_conductance,
                                    coupling_min=coupling_min)

    if noisy_drive:
        for g in group_info:
            group_info[g]['backI'] = 0.0
            group_info[g]['noise_mu'] = trial.suggest_float(
                f"{group_info[g]['nType']} noise mu", *NOISE_MU_BOUNDS[g])
            group_info[g]['noise_sigma'] = NOISE_SIGMA[g]
        group_info[0]['noise_sigma_pattern'] = NOISE_SIGMA_PATTERN_PYRAMIDAL
    elif tune_background_currents:
        bounds = BACKGROUND_CURRENT_BOUNDS

        for g in group_info:
            low, high = bounds[g]
            group_info[g]['backI'] = trial.suggest_float(
                f"{group_info[g]['nType']} background current",
                low,
                high
            )

    else:
        fixed_currents = {
            0: 500.0,
            1: 350.0,
            2: 350.0,
        }
        for g in group_info:
            group_info[g]['backI'] = fixed_currents[g]
    if tune_stimulation_current:
        group_info[0]['startup_stim_current'] = trial.suggest_float(
            f"{group_info[0]['nType']} stimulation current", 5000.0, 30000.0)

    params = Params(group_info, conn_info, 5000)
    params.setFiringRates(firing_rates)
    params.setWeighting(weighted_score)
    return params, base_params


def build_config(params, args, seed, folder, assembly_size, stage, stdp_settings=None):
    """Map the original (range_med, cond) into the new CARLsim interface."""
    source = TEMPLATE['base_simulation']
    cfg = dict(source)
    cfg.update({
        'rand_seed': seed,
        'trial_folder': str(folder),
        'optimization_stage': stage,
        'init_settle_duration': 5000,
        'pattern_settle_duration': 1000,
        'memory_startup_neurons': int(source['memory_startup_neurons']),
        'memory_startup_stride': int(source['memory_startup_stride']),
        'memory_startup_duration_ms': int(source['memory_startup_duration_ms']),
        'rest_analysis_start_ms': 0,
        'rest_analysis_end_ms': 5000,
        'assembly_size': assembly_size,
        'biological_reference_id': PAPER_REFERENCE_ID,
    })
    frac = float(source['startup_stim_fraction_0'])
    if not 0.0 <= frac <= 1.0:
        raise ValueError('startup_stim_fraction_0 must be between 0 and 1')
    cfg.pop('startup_stim_fraction_0')
    n_pyramidal = int(params.groupInfo[0]['pop'])
    cfg['startup_stim_neurons_0'] = int(n_pyramidal * frac)
    cfg['startup_stim_current_0'] = float(
        params.groupInfo[0].get('startup_stim_current', source['startup_stim_current_0']))

    for gid, rate in published_firing_targets_for(params.groupInfo).items():
        cfg[f'target_rate_{gid}'] = rate

    original_to_runner_izh = {
        'C': 'C', 'k': 'k', 'Vr': 'vr', 'Vt': 'vt', 'a': 'a',
        'b': 'b', 'Vpeak': 'vpeak', 'Vmin': 'c', 'd': 'd',
    }
    for gid, group in params.groupInfo.items():
        cfg[f'group_name_{gid}'] = group['nType']
        cfg[f'group_type_{gid}'] = ('EXCITATORY_NEURON' if group['ei'] == 'e'
                                    else 'INHIBITORY_NEURON')
        cfg[f'n_{gid}'] = group['pop']
        cfg[f'i_g{gid}_base'] = float(group['backI'])
        for old_key, runner_key in original_to_runner_izh.items():
            cfg[f'izh_{runner_key}_{gid}'] = group[old_key]
        cfg[f'izh_refractory_{gid}'] = group['refractory']
        if 'noise_sigma' in group:
            cfg[f'bg_noise_mu_{gid}'] = float(group['noise_mu'])
            cfg[f'bg_noise_sigma_{gid}'] = float(group['noise_sigma'])
        if 'noise_sigma_pattern' in group:
            cfg[f'bg_noise_sigma_pattern_{gid}'] = float(group['noise_sigma_pattern'])

    for (pre, post), conn in params.connInfo.items():
        key = f'{pre}{post}'
        cfg[f'p_{key}'] = conn['prob']
        cfg[f'winit_{key}'] = conn['range_med']
        cfg[f'g_{key}'] = conn['cond']
        cfg[f'plastic_{key}'] = int(pre == 0 and post == 0)
        cfg[f'wmax_{key}'] = conn['range_med']

    if stage == 'PATTERN':
        if stdp_settings is None:
            raise ValueError('PATTERN phase requires optimized STDP parameters; run tune-stdp or joint optimization')
        from stdp_search import apply_stdp_override
        apply_stdp_override(cfg, stdp_settings)
    elif stage == 'RESTING':
        cfg['stdp_alpha'] = 0.0
        cfg['stdp_tau'] = 0.0
        from stdp_search import PC_PC_WMAX
        cfg['wmax_00'] = PC_PC_WMAX
    else:
        raise ValueError(f'Unknown optimization stage: {stage}')
    for conn, stp in TEMPLATE['stp'].items():
        for k, v in (('u','u'), ('tauu','tauu'), ('taux','taux'),
                     ('tdampa','tdampa'),('tdgabaa','tdgabaa')):
            cfg[f'stp_{k}_{conn}'] = stp[v]
    return cfg


def write_config(config, path):
    with open(path, 'w') as out:
        for key, value in config.items():
            out.write(f'{key} {value}\n')


def expected_synapses(params):
    return sum(conn['prob'] * params.groupInfo[pre]['pop'] * params.groupInfo[post]['pop']
               for (pre, post), conn in params.connInfo.items())


def evaluate_one_seed(params, base_params, args, folder, seed, assembly_size, stage):
    folder.mkdir(parents=True, exist_ok=True)
    cfg = build_config(params, args, seed, folder, assembly_size, stage)
    config_path = folder / 'config.txt'
    write_config(cfg, config_path)
    result = subprocess.run([str(args.exe), str(config_path)],
                            text=True, capture_output=True)
    (folder / 'simulation_stdout.log').write_text(result.stdout)
    (folder / 'simulation_stderr.log').write_text(result.stderr)
    if result.returncode:
        print(f'C++ failed for seed {seed}: {result.stderr[-600:]}')
        return 0.0
    try:
        return score_trial(cfg, folder, params, base_params)
    except Exception as ex:
        print(f'Original scoring failed for seed {seed}: {ex}')
        return 0.0


def objective(trial, args):
    params, base_params = build_original_network(
        trial, args.scale, args.control_group_size,
        args.tune_background_currents, args.weighted_score,
        args.control_conductance,
        connectivity_policy=args.connectivity_policy
    )
    for connection in params.connInfo.values():
        if not 0.0 <= connection['prob'] <= 1.0:
            raise optuna.TrialPruned('Original scaling generated a probability outside [0,1]')
    count = expected_synapses(params)

    trial.set_user_attr('total_neurons', sum(g['pop'] for g in params.groupInfo.values()))
    trial.set_user_attr('expected_synapses', count)
    folder = Path(args.data_dir) / args.study_name / f'trial_{trial.number:04d}'
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / 'reduction_summary.json', 'w') as f:
        json.dump({
            'source': 'VERBATIM networkParams.scaleNet',
            'connectivity_policy': args.connectivity_policy,
            'scale_factor': args.scale,
            'n_change_score_reference': [base_params.groupInfo[k]['pop'] for k in (0, 1, 2)],
            'n_after_pop_optimization': [params.groupInfo[k]['pop'] for k in (0, 1, 2)],
            'expected_synapses': count,
            'reference_firing_rates': params.firing_rate,
            'biological_reference_id': PAPER_REFERENCE_ID,
            'baseline_probabilities': {f'{a}{b}': c['prob'] for (a, b), c in base_params.connInfo.items()},
            'baseline_expected_indegrees': {f'{a}{b}': base_params.groupInfo[a]['pop'] * c['prob'] for (a, b), c in base_params.connInfo.items()},
            'optimized_expected_indegrees': {f'{a}{b}': params.groupInfo[a]['pop'] * c['prob'] for (a, b), c in params.connInfo.items()},
            'optimized_probabilities': {f'{a}{b}': c['prob'] for (a, b), c in params.connInfo.items()},
        }, f, indent=2)

    scores=[]
    for size in args.assembly_sizes:
        if size * 3 > params.groupInfo[0]['pop']:
            raise optuna.TrialPruned('Three non-overlapping patterns exceed pyramidal population')
        for n in range(args.n_seeds):
            run_folder=folder / f'assembly_{size}' / f'seed_{args.seed+n}'
            scores.append(evaluate_one_seed(params, base_params, args, run_folder,
                                            args.seed+n, size, args.stage))
    value=sum(scores)/len(scores)
    trial.set_user_attr('individual_scores', scores)
    print(f'Trial {trial.number}: score={value:.5f} n={trial.user_attrs["total_neurons"]} '
          f'synapses={count:.0f} seeds={scores}')
    return value


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, default=Path('./build/ca3_main'))
    parser.add_argument('--trials', type=int, default=300)
    parser.add_argument('--scale', type=float, default=0.000135,
                        help='Original log-domain reduction factor; 0.000135 gives a 200-neuron baseline before multipliers')
    parser.add_argument('--control-group-size', nargs='*', type=int, default=[1, 2],
                        help='Post-scaling groups with original 0.9..10x population search, 0=PC, 1=Basket, 2=MFA')
    parser.add_argument('--tune-background-currents', action='store_true',
                        help='Use original 200..600 pA range in all three populations')
    parser.add_argument('--control-conductance', type=float, nargs=2, default=None, metavar=('MIN','MAX'),
                        help='Original optional controlConductance multiplier range')
    parser.add_argument('--connectivity-policy', choices=CONNECTIVITY_POLICIES, default='rebalanced',
                        help='legacy: absolute p search using narrowed ranges; rebalanced: preserve pathway synapse counts; indegree: preserve incoming contacts per postsynaptic neuron')
    parser.add_argument('--weighted-score', action='store_true',
                        help='Use original optional population/synapse weighted scoring')
    parser.add_argument('--assembly-sizes', type=int, nargs='+', default=[20])
    parser.add_argument('--n-seeds', type=int, default=1)
    parser.add_argument('--seed', type=int, default=10)
    parser.add_argument('--stage', choices=['RESTING', 'PATTERN'], default='RESTING',
                        help='PATTERN executes train/full/partial; score still evaluates 5-s pre-training baseline')
    parser.add_argument('--study-name', default='ca3_rebalanced_original_score_fixed_current_v1')
    parser.add_argument('--db-dir', type=Path, default=Path('.'))
    parser.add_argument('--data-dir', type=Path, default=Path('./results/optuna_work'))
    parser.add_argument('--manual', action='store_true', help='single median-parameter trial without Optuna database')
    args=parser.parse_args()
    if args.scale<=0 or args.n_seeds<1 or args.trials<1:
        parser.error('scale, n-seeds, trials must be positive')
    if any(g not in (0,1,2) for g in args.control_group_size):
        parser.error('control-group-size must contain only 0, 1, 2')
    if not args.exe.is_file():
        parser.error(f'C++ executable not found: {args.exe} (compile ca3_main_fixed.cpp first)')
    args.db_dir.mkdir(parents=True, exist_ok=True)
    if args.manual:
        class MidpointTrial:
            number=0
            user_attrs={}
            def suggest_float(self, name, low, high): return (low+high)/2
            def set_user_attr(self, key, value): self.user_attrs[key]=value
        try:
            objective(MidpointTrial(),args)
        except optuna.TrialPruned as exc:
            print(f"Manual candidate rejected: {exc}. Try a smaller --scale such as 0.00008.")
        return
    study=optuna.create_study(
        study_name=args.study_name,
        storage=f'sqlite:///{args.db_dir / (args.study_name + ".db")}',
        direction='maximize', load_if_exists=True,
        sampler=optuna.samplers.TPESampler(seed=42)
    )
    study.optimize(lambda trial: objective(trial,args), n_trials=args.trials)
    completed = [t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]
    if completed:
        print(f'Best score: {study.best_value:.6f}')
        print('Best parameters:', study.best_trial.params)
    else:
        print('No completed trials. Inspect trial errors and simulation resources.')

if __name__ == '__main__':
    main()
