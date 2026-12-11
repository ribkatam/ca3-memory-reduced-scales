"""Memory measures: reconstruction (Kopsick et al., 2024), strict reconstruction,
precision, recall and F1, and the synaptic-operation estimate.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

METRICS = ('kopsick_pcc', 'f1', 'kopsick_pcc_strict')


def _assemblies(path: Path) -> list[list[int]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing expected pattern file: {path}")
    return [[int(x) for x in line.split()] for line in path.read_text().splitlines()]


def _spikes(path: Path) -> list[tuple[int, int]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing expected spike file: {path}")
    result = []
    for row in path.read_text().splitlines():
        parts = row.split()
        if len(parts) >= 2:
            result.append((int(parts[0]), int(parts[1])))
    return result


def _stimulus_ms(cfg: dict) -> int:
    spikes = int(cfg['num_spikes'])
    step = int(cfg['step_duration'])
    if spikes < 1 or step < 1:
        raise ValueError('num_spikes and step_duration must be positive')
    steps_per_sweep = (int(cfg['stim_duration']) // spikes) // step
    if steps_per_sweep < 1:
        raise ValueError('stim_duration is too short for num_spikes/step_duration')
    return spikes * steps_per_sweep * step


def _active(events: list[tuple[int, int]], n: int, start_ms: int, end_ms: int) -> set[int]:
    """One bit per neuron: >=1 spike in [start_ms, end_ms)."""
    return {neuron for neuron, t in events if start_ms <= t < end_ms and 0 <= neuron < n}


def binary_pcc(a: set[int], b: set[int], n: int) -> float | None:
    """Pearson r between length-n binary population vectors; no numpy needed."""
    if n < 2 or not a <= set(range(n)) or not b <= set(range(n)):
        raise ValueError('Invalid neuron ID or pyramidal population size')
    sa, sb = len(a), len(b)
    if sa in (0, n) or sb in (0, n):
        return None
    numerator = n * len(a & b) - sa * sb
    denominator = math.sqrt(sa * sb * (n - sa) * (n - sb))
    return max(-1.0, min(1.0, numerator / denominator))


def normalized_reconstruction(pcc_input: float, pcc_output: float | None) -> dict:
    """Paper signed reconstruction; undefined output stays undefined in reports."""
    if not math.isfinite(pcc_input) or not -1 <= pcc_input < 1:
        raise ValueError('Input PCC must be finite and less than 1 (degraded cue)')
    if pcc_output is None:
        return {'reconstruction_raw_pct': None, 'reconstruction_pct': None,
                'reconstruction_score': None, 'output_pcc_defined': False,
                'reconstruction_undefined_note': 'Output PCC undefined: constant spike-response vector'}
    if not math.isfinite(pcc_output) or not -1 <= pcc_output <= 1:
        raise ValueError('Output PCC outside [-1, 1]')
    signed = 100.0 * (pcc_output - pcc_input) / (1.0 - pcc_input)
    return {'reconstruction_raw_pct': signed, 'reconstruction_pct': signed,
            'reconstruction_score': signed / 100.0, 'output_pcc_defined': True,
            'reconstruction_undefined_note': ''}


def _undefined_pcc_optimization_penalty(input_pccs: list[float]) -> float:
    """Score strictly below every valid mean reconstruction for these cues."""
    if not input_pccs:
        raise ValueError('At least one pattern is required for PCC optimization')
    for r in input_pccs:
        if not math.isfinite(r) or not -1 <= r < 1:
            raise ValueError('Invalid input PCC for optimization penalty')
    return sum((-1.0 - r) / (1.0 - r) for r in input_pccs) / len(input_pccs) - 1.0


def _score_pattern(events, target, cue, n_pyramidal, start_ms, end_ms) -> dict:
    """Original F1 implementation, intentionally unchanged."""
    target, cue = set(target), set(cue)
    if not cue <= target:
        raise ValueError('Partial cue contains neuron absent from corresponding target')
    if not target or not target <= set(range(n_pyramidal)):
        raise ValueError('Target assembly is empty or contains an invalid neuron ID')
    omitted = target - cue
    if not omitted:
        raise ValueError('No omitted target neurons: cannot measure pattern completion')
    active = _active(events, n_pyramidal, start_ms, end_ms)
    true_positive = len(active & omitted)
    false_negative = len(omitted) - true_positive
    false_positive = len(active - target)
    true_negative = n_pyramidal - len(target) - false_positive
    precision = (true_positive / (true_positive + false_positive)
                 if true_positive + false_positive else 0.0)
    recall = true_positive / len(omitted)
    specificity = true_negative / (n_pyramidal - len(target)) if n_pyramidal > len(target) else 1.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {'tp': true_positive, 'fp': false_positive, 'fn': false_negative,
            'tn': true_negative, 'precision': precision, 'recall': recall,
            'specificity': specificity, 'f1': f1, 'response_start_ms': start_ms,
            'response_end_ms': end_ms, 'omitted_cells': len(omitted),
            'off_target_cells': n_pyramidal - len(target)}


def evaluate_memory(config: dict, trial_folder: str | Path, response_window_ms: int = 5,
                    test_time_offset_ms: int = 0, metric: str = 'kopsick_pcc') -> dict:
    """Both PCC and F1 use the second half of the effective gamma stimulus."""
    if metric not in METRICS:
        raise ValueError(f'Unknown memory metric {metric!r}; choose {METRICS}')
    folder = Path(trial_folder)
    if test_time_offset_ms < 0:
        raise ValueError('test_time_offset_ms must be nonnegative')
    n_test = int(config['max_presentation_test'])
    n_train = int(config['max_presentation_train'])
    if n_test != 1:
        raise ValueError('Exactly one test presentation per pattern is required')
    if n_train < 1:
        raise ValueError('Training needs at least one presentation')
    settle_ms = (int(config['pattern_settle_duration']) +
                 int(config.get('memory_startup_duration_ms', 0)))
    stimulus_ms = _stimulus_ms(config)
    isi = int(config['inter_stim_interval'])
    if response_window_ms < 0:
        raise ValueError('Deprecated response_window_ms must be nonnegative')
    if stimulus_ms < 2:
        raise ValueError('Stimulus must contain at least 2 ms for midpoint memory scoring')
    n_pc = int(config['n_0'])
    targets = _assemblies(folder / 'target_assemblies_train.txt')
    cues = _assemblies(folder / 'partial_cues_test.txt')
    n_patterns = int(config['num_patterns'])
    if len(targets) != n_patterns or len(cues) != n_patterns or not targets:
        raise ValueError('Mismatch between configured num_patterns and stored patterns')
    if any(len(set(target)) != len(target) or len(set(cue)) != len(cue)
           for target, cue in zip(targets, cues)):
        raise ValueError('Assemblies cannot contain duplicate IDs')
    if any(not cue or not set(cue) < set(target) or not set(target) <= set(range(n_pc))
           for target, cue in zip(targets, cues)):
        raise ValueError('Each cue must be a nonempty proper subset of a valid target')

    pc_name = ''.join(c if (c.isalnum() or c in '_-') else '_'
                      for c in str(config['group_name_0']))
    partial = _spikes(folder / f'spikes_{pc_name}_partial.txt')
    full = _spikes(folder / f'spikes_{pc_name}_full.txt')
    training = _spikes(folder / f'spikes_{pc_name}_train.txt')
    span = stimulus_ms + isi
    rows = []
    for idx, (target_list, cue_list) in enumerate(zip(targets, cues)):
        target, cue = set(target_list), set(cue_list)
        event_index = idx
        test_onset = test_time_offset_ms + settle_ms + event_index * span
        training_onset = (settle_ms +
                          ((n_train - 1) * n_patterns + idx) * span)
        midpoint = stimulus_ms // 2
        train_start = training_onset + midpoint
        test_start = test_onset + midpoint
        train_end_exclusive = training_onset + stimulus_ms
        test_end_exclusive = test_onset + stimulus_ms
        train_response = _active(training, n_pc, train_start, train_end_exclusive)
        partial_response = _active(partial, n_pc, test_start, test_end_exclusive)
        full_response = _active(full, n_pc, test_start, test_end_exclusive)
        r_in = binary_pcc(target, cue, n_pc)
        if r_in is None:
            raise ValueError('Input PCC is undefined: check target/cue/network size')
        r_out = binary_pcc(train_response, partial_response, n_pc)
        reconstruction = normalized_reconstruction(r_in, r_out)
        r_target = binary_pcc(target, partial_response, n_pc)
        target_reconstruction = normalized_reconstruction(r_in, r_target)
        r_full = binary_pcc(full_response, partial_response, n_pc)
        full_reconstruction = normalized_reconstruction(r_in, r_full)

        partial_f1 = _score_pattern(partial, target, cue, n_pc,
                                    test_start, test_end_exclusive)
        full_f1 = _score_pattern(full, target, [], n_pc,
                                 test_start, test_end_exclusive)
        rows.append({
            'repetition': 0, 'pattern_index': idx,
            **partial_f1,
            'full_cue_score_window_recall': full_f1['recall'],
            'full_cue_score_window_f1': full_f1['f1'],
            'full_cue_post_stim_recall': full_f1['recall'],
            'full_cue_post_stim_f1': full_f1['f1'],
            'f1_response_end_ms': test_end_exclusive,
            'f1_response_end_inclusive_ms': test_end_exclusive - 1,
            'gamma_response_start_ms': test_start,
            'gamma_response_end_ms': test_end_exclusive,
            'gamma_response_end_inclusive_ms': test_end_exclusive - 1,
            'training_reference_response_start_ms': train_start,
            'training_reference_response_end_ms': train_end_exclusive,
            'training_reference_response_end_inclusive_ms': train_end_exclusive - 1,
            'input_pcc': r_in, 'output_pcc': r_out,
            **reconstruction,
            'target_output_pcc': r_target,
            'target_reconstruction_pct': target_reconstruction['reconstruction_pct'],
            'full_cue_output_pcc': r_full,
            'full_cue_reconstruction_pct': full_reconstruction['reconstruction_pct'],
            'training_response_active_cells': len(train_response),
            'partial_response_active_cells': len(partial_response),
            'full_response_active_cells': len(full_response),
            'omitted_target_active_in_gamma': len(partial_response & (target - cue)),
            'off_target_active_in_gamma': len(partial_response - target),
        })
    def average(key):
        values = [row[key] for row in rows]
        return None if any(v is None for v in values) else sum(values) / len(values)

    f1_score = average('f1')
    undefined_output_count = sum(r['output_pcc'] is None for r in rows)
    if undefined_output_count:
        pcc_score = _undefined_pcc_optimization_penalty([r['input_pcc'] for r in rows])
    else:
        pcc_score = average('reconstruction_score')
    if any(r['target_output_pcc'] is None for r in rows):
        target_score = _undefined_pcc_optimization_penalty([r['input_pcc'] for r in rows])
    else:
        target_score = average('target_reconstruction_pct') / 100.0
    strict_score = min(pcc_score, target_score)
    expected_test_end = test_time_offset_ms + settle_ms + n_patterns * span
    expected_train_end = settle_ms + n_train * n_patterns * span
    for label, events, end in [('full', full, expected_test_end),
                               ('partial', partial, expected_test_end),
                               ('train', training, expected_train_end)]:
        if events and max(t for _, t in events) > end + 1000:
            raise ValueError(f'{label} spikes extend beyond expected phase duration; verify timestamps')
    result = {
        'metric': metric,
        'memory_score': {'kopsick_pcc': pcc_score, 'f1': f1_score,
                         'kopsick_pcc_strict': strict_score}[metric],
        'memory_target_pcc': target_score,
        'memory_kopsick_pcc_strict': strict_score,
        'memory_kopsick_pcc': pcc_score,
        'memory_f1': f1_score,
        'mean_reconstruction_pct': average('reconstruction_pct'),
        'mean_target_reconstruction_pct': average('target_reconstruction_pct'),
        'mean_full_cue_reconstruction_pct': average('full_cue_reconstruction_pct'),
        'n_undefined_output_pcc': undefined_output_count,
        'pcc_optimization_penalty_applied': bool(undefined_output_count),
        'definition': ('Kopsick (2024) signed normalized PCC gain: final training output vs partial test output, second gamma half'
                       if metric == 'kopsick_pcc' else
                       'Cue-excluded F1 during second half of gamma; same window as PCC'),
        'source': 'Kopsick et al. 2024, J Comput Neurosci 52:303–321, section 4.5',
        'adaptation_note': ('Paper formula and second-half gamma interval reproduced; '
                            'population-level binary spike activity is a documented adaptation, '
                            'not proven identical to original MATLAB script. '
                            'Undefined output PCC is reported as null. Optuna receives a strict lower-bound penalty when any output PCC is undefined.'),
        'paper_pcc_window': 'second half of effective gamma stimulation; end exclusive',
        'f1_window': 'second half of effective gamma stimulation; same window as PCC',
        'optimization_score_note': ('Signed reconstruction fraction when all output PCCs are defined; '
                                    'otherwise a whole-trial penalty strictly below the worst attainable valid '
                                    'mean score for the same input cue correlations.'),

        'response_window_ms': response_window_ms,
        'response_window_ms_deprecated': True,
        'memory_startup_duration_ms': int(config.get('memory_startup_duration_ms', 0)),
        'test_time_offset_ms': test_time_offset_ms,
        'stimulus_duration_actual_ms': stimulus_ms,
        'patterns': len(targets), 'presentations_per_pattern': 1,
        'aggregation_note': 'No test-repetition averaging; aggregate only across different stored patterns if >1',
        'mean_omitted_recall': average('recall'),
        'mean_off_target_specificity': average('specificity'),
        'mean_full_cue_score_window_f1': average('full_cue_score_window_f1'),
        'mean_full_cue_post_stim_f1': average('full_cue_post_stim_f1'),
        'per_pattern': rows,
    }
    (folder / 'memory_metrics.json').write_text(json.dumps(result, indent=2, allow_nan=False))
    with (folder / 'memory_per_pattern.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return result


def estimate_activity_cost(config: dict, folder: str | Path) -> dict:
    """Spike counts and EXPECTED event proxy; no CARLsim synaptic event tracing."""
    folder = Path(folder)
    phase_counts = {}
    expected_events = {}
    n = {str(i): int(config[f'n_{i}']) for i in range(3)}
    for phase in ('rest', 'train', 'full', 'partial'):
        if phase != 'rest' and str(config['optimization_stage']) == 'RESTING':
            continue
        group_counts = {}
        for gid in range(3):
            name = ''.join(c if (c.isalnum() or c in '_-') else '_'
                           for c in str(config[f'group_name_{gid}']))
            group_counts[str(gid)] = len(_spikes(folder / f'spikes_{name}_{phase}.txt'))
        phase_counts[phase] = group_counts
        expected_events[phase] = sum(
            spikes * sum(float(config[f'p_{pre}{post}']) * n[str(post)] for post in range(3))
            for pre, spikes in ((int(group), number) for group, number in group_counts.items())
        )
    result = {'spike_counts_by_phase_and_population': phase_counts,
              'estimated_transmitted_synaptic_events_by_phase': expected_events,
              'event_count_note': 'Approximate structural proxy: presynaptic spike count times expected outgoing connections; not measured CARLsim events, energy or FLOPs.'}
    (folder / 'activity_cost_proxy.json').write_text(json.dumps(result, indent=2))
    return result
