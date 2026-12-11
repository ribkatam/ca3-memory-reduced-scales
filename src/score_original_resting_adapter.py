"""Reads the simulator's spike and voltage output and scores it with objective.score.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
from pathlib import Path
import csv
import math
import json
import numpy as np
from objective import score


def safe_file_stem(name):
    return ''.join(c if (c.isalnum() or c in '_-') else '_' for c in name) or 'group'


def _read_voltage(path, group_id=0, duration_ms=5000):
    """Read the original DG runner's 500-ms CARLsim population-mean records."""
    expected = set(range(duration_ms))
    voltages = {}
    with Path(path).open(newline='') as f:
        reader = csv.DictReader(f)
        required = {'//i', 'ms', 'i*ms', 'Neuron_groupID', 'Neuron_group', 'mean_voltage'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Invalid original voltages.csv columns: {path}')
        for row in reader:
            gid = int(row['Neuron_groupID'])
            if gid != group_id:
                continue
            block = int(row['//i'])
            ms = int(row['ms'])
            time = int(row['i*ms'])
            value = float(row['mean_voltage'])
            if block < 0 or ms < 0 or ms >= 500 or time != block*500 + ms:
                raise ValueError(f'Malformed 500-ms voltage timestamp: {path}')
            if not (0 <= time < duration_ms) or time in voltages:
                raise ValueError(f'Duplicate/out-of-range original voltage sample at {time} ms')
            if not math.isfinite(value):
                raise ValueError(f'Nonfinite original population-average voltage: {path}')
            voltages[time] = value
    if set(voltages) != expected:
        raise ValueError(
            f'Expected {duration_ms} unique 1-ms population-mean voltage samples in '
            f'{path}; found {len(voltages)}')
    return np.asarray([voltages[t] for t in range(duration_ms)], dtype=float)


def _read_spikes(path, group, start_ms, end_ms):
    events = []
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                continue
            neuron, spike_time = int(fields[0]), int(fields[1])
            if start_ms <= spike_time < end_ms:
                events.append((group, neuron, spike_time - start_ms))
    return events


def _read_original_500ms_firing_rates(folder, suffix, config):
    """Original DG convention: mean of TEN independent 500-ms rates."""
    path = folder / f'rest_firing_rates{suffix}.csv'
    grouped_rates = {group: [] for group in range(3)}
    expected_names = {str(config[f'group_name_{g}']): g for g in range(3)}
    if len(expected_names) != 3:
        raise ValueError('Original 500-ms rate columns require unique population names')
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle)
        required = {'i', 'Neuron_groups', 'total_spikes', 'firing_rate'}
        if not required.issubset(set(reader.fieldnames or [])):
            raise ValueError(f'Incorrect 500-ms firing-rate CSV columns: {path}')
        for row in reader:
            group_name = row['Neuron_groups']
            if group_name not in expected_names:
                raise ValueError(f'Unknown group in 500-ms rate file: {group_name}')
            group = expected_names[group_name]
            block = int(row['i'])
            count = int(row['total_spikes'])
            hz = float(row['firing_rate'])
            expected_block = len(grouped_rates[group])
            if block != expected_block or not 0 <= block < 10:
                raise ValueError(f'Expected block {expected_block} for group {group}; got {block}')
            n = int(config[f'n_{group}'])
            expected_hz = count / (n * 0.5)
            if count < 0 or not math.isfinite(hz) or not math.isclose(
                hz, expected_hz, rel_tol=1e-5, abs_tol=1e-5
            ):
                raise ValueError(f'Incorrect per-block firing rate for group {group}, block {block}')
            if hz > 250.0:
                raise ValueError(f'500-ms 250-Hz safety cutoff exceeded: group={group}, block={block}')
            grouped_rates[group].append(hz)
    for group, rates in grouped_rates.items():
        if len(rates) != 10:
            raise ValueError(f'Expected ten 500-ms rates for group {group}; received {len(rates)}')
    return {group: sum(rates) / 10.0 for group, rates in grouped_rates.items()}


def score_trial(config, trial_folder, params, base_params):
    """Call original score() with its original five-second input conventions."""
    folder = Path(trial_folder)
    stage = str(config['optimization_stage']).upper()
    if stage not in ('RESTING', 'PATTERN'):
        raise ValueError(f'Unknown optimization stage: {stage}')
    suffix = '_rest'
    start_ms = int(config['rest_analysis_start_ms'])
    end_ms = int(config['rest_analysis_end_ms'])
    duration_ms = end_ms - start_ms
    if duration_ms != 5000:
        raise ValueError('Original score expects exactly 5000 ms of network activity')

    all_spikes = []
    firing_rate = _read_original_500ms_firing_rates(folder, suffix, config)
    for gid in (0, 1, 2):
        name = safe_file_stem(str(config[f'group_name_{gid}']))
        path = folder / f'spikes_{name}{suffix}.txt'
        spikes = _read_spikes(path, gid, start_ms, end_ms)
        all_spikes.extend(spikes)
        five_sec_rate = len(spikes) / (int(config[f'n_{gid}']) * (duration_ms / 1000.0))
        if not math.isclose(firing_rate[gid], five_sec_rate, rel_tol=1e-4, abs_tol=1e-4):
            raise ValueError(f'Inconsistent spikes vs 500-ms rates in population {gid}: '
                             f'{five_sec_rate} vs {firing_rate[gid]}')

    voltage = _read_voltage(folder / 'voltages.csv', group_id=0,
                            duration_ms=duration_ms)
    if len(voltage) != duration_ms:
        raise ValueError(f'Expected {duration_ms} pyramidal voltage samples; got {len(voltage)}')

    tag = folder.name
    result = score(tag, voltage.tolist(), all_spikes, firing_rate,
                   params, base_params, network='CA3', objDir=str(folder),
                   pltDir=str(folder), reduceSpace=True)
    with open(folder / 'original_score_summary.json', 'w') as out:
        json.dump({'score': float(result), 'firing_rates_hz': firing_rate,
                   'reference_firing_rates_hz': params.firing_rate,
                   'biological_reference_id': config['biological_reference_id'],
                   'scoring_source': 'unchanged objective.py:score',
                   'rate_source': 'ten_original_500ms_spike_monitor_blocks',
                   'voltage_source': 'original_10x500ms_CARLsim_getVectorV_final_row_voltages_csv',
                   'safety_cutoff_hz_per_500ms': 250.0,
                   'analysis_start_ms': start_ms,
                   'analysis_end_ms': end_ms}, out, indent=2)
    return float(result)
