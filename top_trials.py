#!/usr/bin/env python3
"""Progress report for a joint study.

Usage: python top_trials.py [study_name]
FIRST_TRIALS=N limits the report to trials 0 .. N-1.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import os, sys, optuna
name = sys.argv[1] if len(sys.argv) > 1 else 'ca3_joint_2023rates_v1'
s = optuna.load_study(study_name=name, storage=f'sqlite:///study_dbs/{name}.db')
S = optuna.trial.TrialState
_first = int(os.environ.get('FIRST_TRIALS') or 0)
trials = [t for t in s.trials if not _first or t.number < _first]
if _first:
    print(f'Only trials 0 to {_first - 1} ({len(trials)} of {len(s.trials)} in the study).')
complete = [t for t in trials if t.state == S.COMPLETE]
over = [t for t in complete if t.user_attrs.get('synapse_budget_exceeded')]
done = [t for t in complete if 'biology_weighted_components' in t.user_attrs]
print(f'{name}: {len(done)} simulated, {len(over)} over the synapse budget (not simulated), '
      f'{sum(t.state == S.PRUNED for t in trials)} pruned, {sum(t.state == S.RUNNING for t in trials)} running')
if not done:
    sys.exit()
noisy = any('noise mu' in k for k in done[0].params)
drive = [f'{g} {"noise mu" if noisy else "background current"}' for g in ('Pyramidal', 'Basket', 'MFA_ORDEN')]
dh = ('PC_mu', 'Bk_mu', 'MFA_mu') if noisy else ('PC_I', 'Bk_I', 'MFA_I')
import json, pathlib
_settings = pathlib.Path('results') / name / 'study_settings.json'
_saved = json.loads(_settings.read_text()) if _settings.is_file() else {}
_targets = _saved.get('rate_targets') or [0.42, 8.2, 1.04]
_scale = float(_saved.get('scale') or 0.0001)
_base = {k: max(1, int(n * _scale ** (2 / 3))) for k, n in (('Basket', 115), ('MFA_ORDEN', 562))}
print(f'Targets: Pyramidal {_targets[0]:g} Hz, Basket {_targets[1]:g} Hz, MFA {_targets[2]:g} Hz.  '
      'obj = optimized score; rate = closeness of rates to targets (0..1)')
print(f'{"trial":>5} {"obj":>6} {"bio":>5} {"sil":>5} {"per":>5} {"fir":>5} {"mem":>7} {"rate":>5} {"PC_Hz":>6} {"Bk_Hz":>6} {"MFA_Hz":>6} '
      f'{"syn":>7} {"nBk":>3} {"nMFA":>4} {dh[0]:>6} {dh[1]:>6} {dh[2]:>6} {"alpha":>6} {"tau":>5}')
first = sorted(done, key=lambda t: t.number)[:1]
for t in first + sorted(done, key=lambda t: -t.value)[:12]:
    c, p, u = t.user_attrs['biology_weighted_components'], t.params, t.user_attrs
    num = lambda key, fmt: format(p[key], fmt) if key in p else '-'
    hz = u.get('firing_rates_hz')
    rates = (f'{hz["0"]:6.2f} {hz["1"]:6.2f} {hz["2"]:6.2f}' if hz else f'{"-":>6} {"-":>6} {"-":>6}')
    rate = f'{u["rate_match_score"]:5.2f}' if 'rate_match_score' in u else f'{"-":>5}'
    syn = f'{u["expected_synapses"]:7.0f}' if 'expected_synapses' in u else f'{"-":>7}'
    f = '.2f' if noisy else '.0f'
    print(f'{t.number:5d} {t.value:6.3f} {u["biology_score"]:5.2f} {c["silence"]:5.2f} {c["periodicity"]:5.2f} '
          f'{c["firing"]:5.2f} {u["memory_score"]:7.3f} {rate} {rates} {syn} '
          f'{round(_base["Basket"] * p.get("Basket pop multiplier", 1)):3d} {round(_base["MFA_ORDEN"] * p.get("MFA_ORDEN pop multiplier", 1)):4d} '
          f'{num(drive[0], f):>6} {num(drive[1], f):>6} {num(drive[2], f):>6} '
          f'{num("stdp_alpha", ".3f"):>6} {num("stdp_tau", ".1f"):>5}')
top3 = [t.number for t in sorted(done, key=lambda t: -t.value)[:3]]
print(f'\nTop 3 by obj, to validate on several seeds:\npython validate_seeds.py {name} {" ".join(map(str, top3))}')
