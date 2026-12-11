#!/usr/bin/env python3
"""Re-test chosen trials of a joint study on several seeds.

Usage: python validate_seeds.py [study_name] [trial numbers ...]
Seeds 10 to 14 by default; VALIDATE_SEEDS=10,11 sets them. Run from the project root.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import json, os, subprocess, sys
from pathlib import Path

STUDY = sys.argv[1] if len(sys.argv) > 1 else 'ca3_joint_mfa_v1'
TRIALS = [int(x) for x in sys.argv[2:]] or [124, 153, 196]
SEEDS = [int(x) for x in os.environ.get('VALIDATE_SEEDS', '10,11,12,13,14').split(',')]
EXE = './build/ca3_main'
OUT = Path('results') / STUDY / 'seed_validation'
_sf = Path('results') / STUDY / 'study_settings.json'
_settings = json.loads(_sf.read_text()) if _sf.is_file() else {}
ASSEMBLY = int((_settings.get('assembly_sizes') or [20])[0])

rows = []
for trial in TRIALS:
    for seed in SEEDS:
        target = OUT / f'trial_{trial:05d}'
        proc = subprocess.run([sys.executable, 'src/ca3_experiments.py', 'test-memory', '--source', 'trial',
                               '--study-name', STUDY, '--trial-number', str(trial), '--memory-params', 'optimized',
                               '--test-seed', str(seed), '--exe', EXE, '--output-dir', str(target)],
                              capture_output=True, text=True)
        d = target / f'assembly_{ASSEMBLY}' / f'seed_{seed}'
        status = 'ok' if proc.returncode == 0 else ' | '.join(
            [l.strip() for l in proc.stderr.splitlines() if l.strip()][-2:])[:120]
        load = lambda name: json.loads((d / name).read_text()) if (d / name).is_file() else None
        rows.append((trial, seed, load('original_score_summary.json'), load('experiment_metrics.json'),
                     load('memory_metrics.json'), status))
        print(f'done trial {trial} seed {seed}: {status}', flush=True)

def cells(score, exp, mem):
    r = score['firing_rates_hz'] if score else None
    rate = (f'{r["0"]:6.2f} {r["1"]:6.2f} {r["2"]:6.2f}' if r else f'{"-":>6} {"-":>6} {"-":>6}')
    c = exp['biology_weighted_components'] if exp else None
    bio = (f'{exp["biology_score"]:5.2f} {c["silence"]:5.2f} {c["periodicity"]:5.2f} {c["firing"]:5.2f}' if c
           else f'{"-":>5} {"-":>5} {"-":>5} {"-":>5}')
    if mem:
        pp = mem['per_pattern']; m = lambda k: sum(x[k] for x in pp) / len(pp)
        memo = (f'{m("training_response_active_cells"):6.1f} {m("omitted_target_active_in_gamma"):6.1f} '
                f'{m("off_target_active_in_gamma"):6.1f} {mem["memory_target_pcc"]:7.3f} {mem["memory_kopsick_pcc"]:7.3f} '
                f'{mem["memory_kopsick_pcc_strict"]:7.3f}')
    else:
        memo = f'{"-":>6} {"-":>6} {"-":>6} {"-":>7} {"-":>7} {"-":>7}'
    return f'{rate} {bio} {memo}'

_tg = _settings.get('rate_targets') or [0.42, 8.2, 1.04]
print(f'\nTargets: Pyramidal {_tg[0]:g} Hz, Basket {_tg[1]:g} Hz, MFA {_tg[2]:g} Hz. Seed 10 is the seed the search used.')
print(f'uncued = uncued assembly cells completing (of {ASSEMBLY - ASSEMBLY // 2}); offtgt = off-target cells; strict = lower of paper and target score')
print(f'{"trial":>5} {"seed":>4} {"PC_Hz":>6} {"Bk_Hz":>6} {"MFA_Hz":>6} {"bio":>5} {"sil":>5} {"per":>5} {"fir":>5} '
      f'{"train":>6} {"uncued":>6} {"offtgt":>6} {"target":>7} {"paper":>7} {"strict":>7}  status')
for trial in TRIALS:
    mine = [r for r in rows if r[0] == trial]
    for _, seed, score, exp, mem, status in mine:
        print(f'{trial:5d} {seed:4d} {cells(score, exp, mem)}  {status[:40]}')
    good = [r for r in mine if r[3] and r[4]]
    if good:
        n = len(good)
        print(f'{trial:5d} mean  bio {sum(r[3]["biology_score"] for r in good) / n:.3f}   strict memory '
              f'{sum(r[4]["memory_kopsick_pcc_strict"] for r in good) / n:.3f}   joint '
              f'{sum(0.5 * r[3]["biology_score"] + 0.5 * r[4]["memory_kopsick_pcc_strict"] for r in good) / n:.3f}'
              f'   ({n} of {len(mine)} seeds ran)')
    print()

def _joint(trial):
    mine = [r for r in rows if r[0] == trial]
    vals = [0.5 * r[3]['biology_score'] + 0.5 * r[4]['memory_kopsick_pcc_strict'] for r in mine
            if r[3] and r[4] and r[4].get('memory_kopsick_pcc_strict') is not None]
    return sum(vals) / len(vals) if vals and len(vals) == len(SEEDS) else None
_scores = {t: _joint(t) for t in TRIALS}
_valid = {t: v for t, v in _scores.items() if v is not None}
if _valid:
    _best = max(_valid, key=lambda t: (_valid[t], -t))
    print(f'SELECTED trial {_best}: mean joint {_valid[_best]:.3f} over seeds {",".join(map(str, SEEDS))} '
          f'(candidates: {", ".join(f"{t}={v:.3f}" for t, v in _valid.items())})')
    (OUT / 'selected_trial.txt').write_text(f'{_best}\n')
else:
    print('SELECTED none: no trial ran with a defined memory score on every seed')
