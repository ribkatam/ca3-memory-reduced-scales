#!/usr/bin/env python3
"""Write the starting networks of a search at another scale from good trials at scale 0.0001.

Usage: python make_seeds_scale.py SCALE [source_study] [trial numbers ...]
Defaults: source ca3_joint_mfa_v1, trials 124 153 196.
Environment: MAX_SYNAPSES (20000 x SCALE / 0.0001), MFA_POP_MAX (30), MFA_MIN_PROB_FACTOR (1.0);
use the same values as for run_B_joint_scale.sh.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import contextlib, copy, io, json, os, sys
sys.path.insert(0, 'src')
import optuna
if len(sys.argv) < 2:
    sys.exit(__doc__)
SCALE = float(sys.argv[1])
study_name = sys.argv[2] if len(sys.argv) > 2 else 'ca3_joint_mfa_v1'
numbers = [int(x) for x in sys.argv[3:]] or [124, 153, 196]
OLD_SCALE = 0.0001
BUDGET = float(os.environ.get('MAX_SYNAPSES') or round(20000 * SCALE / OLD_SCALE))
POP_MAX = {1: 10.0, 2: float(os.environ.get('MFA_POP_MAX', 30))}
PROB_FACTOR = float(os.environ.get('MFA_MIN_PROB_FACTOR', 1.0))
MFA_PAIRS = [(0, 2), (2, 0)]
with contextlib.redirect_stdout(io.StringIO()):
    from ca3_optimizer_original import full_scale_three_group_network
    from networkParams import scaleNet
    g_old, c_old = scaleNet(*copy.deepcopy(full_scale_three_group_network()), OLD_SCALE)
    g_new, c_new = scaleNet(*copy.deepcopy(full_scale_three_group_network()), SCALE)
names = {g: g_new[g]['nType'] for g in g_new}
optuna.logging.set_verbosity(optuna.logging.WARNING)
study = optuna.load_study(study_name=study_name, storage=f'sqlite:///study_dbs/{study_name}.db')
by_number = {t.number: t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE}
missing = [n for n in numbers if n not in by_number]
if missing:
    sys.exit(f'No completed trial(s) {missing} in {study_name}')

def bounds(pair):
    p = float(c_new[pair]['prob']); low = 0.5 * p
    if pair in MFA_PAIRS:
        low = max(low, PROB_FACTOR * p)
    high = 1.0 if (g_new[pair[0]]['ei'] == 'i' or p >= 0.5) else 2.0 * p
    return min(low, high), high

def cells(v, g):
    return 1 if g == 0 else round(g_new[g]['pop'] * v[f'{names[g]} pop multiplier'])

def synapses(v):
    pop = {0: g_new[0]['pop'], 1: cells(v, 1), 2: cells(v, 2)}
    return sum(v[f'{names[a]}->{names[b]} p'] * pop[a] * pop[b] for (a, b) in c_new)

tag = 's' + f'{SCALE:.10f}'.rstrip('0').split('.')[1]
print(f'scale {SCALE:g}: {g_new[0]["pop"]} Pyramidal cells, {g_new[1]["pop"]} Basket and {g_new[2]["pop"]} MFA before multipliers; '
      f'budget {BUDGET:.0f} synapses')
seeds = []
for n in numbers:
    v = dict(by_number[n].params)
    for pair in c_new:
        key = f'{names[pair[0]]}->{names[pair[1]]} p'
        low, high = bounds(pair)
        v[key] = min(high, max(low, v[key] / float(c_old[pair]['prob']) * float(c_new[pair]['prob'])))
    for g in (1, 2):
        key = f'{names[g]} pop multiplier'
        old_cells = round(g_old[g]['pop'] * v[key])
        want = old_cells * g_new[0]['pop'] / g_old[0]['pop']
        v[key] = float(min(POP_MAX[g], max(0.9, want / g_new[g]['pop'])))
    while synapses(v) > BUDGET and cells(v, 2) > 1:
        v['MFA_ORDEN pop multiplier'] = max(0.9, (cells(v, 2) - 1) / g_new[2]['pop'])
        if v['MFA_ORDEN pop multiplier'] == 0.9:
            break
    fits = synapses(v) <= BUDGET
    print(f'trial {n}: {cells(v, 1)} Basket, {cells(v, 2)} MFA cells, {synapses(v):,.0f} synapses' + ('' if fits else '  (over budget, left out)'))
    if fits:
        seeds.append(v)
if not seeds:
    sys.exit('No starting point fits the budget.')
out = f'seeds_scale_{tag}.json'
with open(out, 'w') as f:
    json.dump(seeds, f, indent=2)
print(f'wrote {out}: {len(seeds)} starting points from trials {numbers} of {study_name}')
