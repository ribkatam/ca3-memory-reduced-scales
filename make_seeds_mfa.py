#!/usr/bin/env python3
"""Write seeds_mfa.json, the starting networks of the search at scale 0.0001.

Usage: python make_seeds_mfa.py [source_study] [trial numbers ...]
Defaults: source ca3_joint_noisy_budget_v1, trials 77 369 356.
seeds_mfa.json was made with this script from that earlier 400-trial search, whose database is
not archived; the file is included in the repository.
Environment: MFA_MIN_GAIN (1.0), MFA_MIN_PROB_FACTOR (1.0), MAX_SYNAPSES (20000);
use the same values as for run_B_joint_mfa.sh.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import contextlib, io, json, os, sys
sys.path.insert(0, 'src')
import optuna
with contextlib.redirect_stdout(io.StringIO()):
    from ca3_optimizer_original import full_scale_three_group_network
    from networkParams import scaleNet
    groups, conns = scaleNet(*full_scale_three_group_network(), 0.0001)

study_name = sys.argv[1] if len(sys.argv) > 1 else 'ca3_joint_noisy_budget_v1'
numbers = [int(x) for x in sys.argv[2:]] or [77, 369, 356]
GAIN_MIN = float(os.environ.get('MFA_MIN_GAIN', 1.0))
PROB_FACTOR = float(os.environ.get('MFA_MIN_PROB_FACTOR', 1.0))
BUDGET = float(os.environ.get('MAX_SYNAPSES', 20000))
names = {g: groups[g]['nType'] for g in groups}
PAIRS = [(0, 2), (2, 0)]
optuna.logging.set_verbosity(optuna.logging.WARNING)
study = optuna.load_study(study_name=study_name, storage=f'sqlite:///study_dbs/{study_name}.db')
by_number = {t.number: t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE}
missing = [n for n in numbers if n not in by_number]
if missing:
    sys.exit(f'No completed trial(s) {missing} in {study_name}')

def synapses(p):
    pop = {0: groups[0]['pop'], 1: round(groups[1]['pop'] * p['Basket pop multiplier']),
           2: round(groups[2]['pop'] * p['MFA_ORDEN pop multiplier'])}
    return sum(p[f'{names[a]}->{names[b]} p'] * pop[a] * pop[b] for (a, b) in conns)

print(f'lower bounds: gain multiplier {GAIN_MIN}, probability {PROB_FACTOR} x scaled value; budget {BUDGET:.0f} synapses')
for a, b in PAIRS:
    print(f'  {names[a]}->{names[b]}: scaled probability {conns[(a, b)]["prob"]:.4f}')
seeds = []
for n in numbers:
    base = dict(by_number[n].params)
    for gain in (GAIN_MIN, max(2.0, 2 * GAIN_MIN)):
        v = dict(base)
        for a, b in PAIRS:
            key = f'{names[a]}->{names[b]}'
            v[f'{key} cond multiplier'] = min(5.0, max(base[f'{key} cond multiplier'], gain))
            v[f'{key} p'] = max(base[f'{key} p'], PROB_FACTOR * conns[(a, b)]['prob'])
        while synapses(v) > BUDGET and round(v['MFA_ORDEN pop multiplier']) > 8:
            v['MFA_ORDEN pop multiplier'] = float(round(v['MFA_ORDEN pop multiplier']) - 1)
        fits = synapses(v) <= BUDGET
        print(f'trial {n}, gain >= {gain:g}: P->MFA gain x{v["Pyramidal->MFA_ORDEN cond multiplier"]:.2f} p {v["Pyramidal->MFA_ORDEN p"]:.3f}; '
              f'MFA->P gain x{v["MFA_ORDEN->Pyramidal cond multiplier"]:.2f} p {v["MFA_ORDEN->Pyramidal p"]:.3f}; '
              f'{round(v["MFA_ORDEN pop multiplier"])} MFA cells; {synapses(v):.0f} synapses' + ('' if fits else '  (over budget, left out)'))
        if fits:
            seeds.append(v)
if not seeds:
    sys.exit('No starting point fits the budget.')
with open('seeds_mfa.json', 'w') as f:
    json.dump(seeds, f, indent=2)
print(f'wrote seeds_mfa.json: {len(seeds)} starting points from trials {numbers} of {study_name}')
