#!/usr/bin/env python3
"""Runs the experiments behind the paper's results for one trial of a joint study.

Usage: python paper_experiments.py [study_name] [trial_number] [section ...]
Sections (default: all):
  final     baseline protocol on seeds 11-20
  cue       cue sizes                       (seeds 11-15)
  patterns  3 to 7 stored patterns          (seeds 11-15)
  training  1 to 65 training presentations  (seeds 11-15)
  size      assembly sizes, half cued       (seeds 11-15)
  params    table of the network's parameters
Run from the project root. Finished runs are skipped.
PAPER_QUICK=1 runs a short check (2 seeds). PAPER_STDP=alpha,tau sets STDP by hand.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import csv, json, os, statistics, subprocess, sys
from pathlib import Path
import optuna

ARGS = sys.argv[1:]
STUDY = ARGS[0] if len(ARGS) > 0 else 'ca3_joint_mfa_v1'
TRIAL = int(ARGS[1]) if len(ARGS) > 1 else 153
ALL = ['final', 'cue', 'patterns', 'training', 'size', 'params']
SECTIONS = ARGS[2:] or ALL
unknown = [s for s in SECTIONS if s not in ALL]
if unknown:
    sys.exit(f'Unknown section(s) {unknown}; choose from {ALL}')
QUICK = os.environ.get('PAPER_QUICK') == '1'
EXE = './build/ca3_main'
FINAL_SEEDS = [11, 12] if QUICK else list(range(11, 21))
SWEEP_SEEDS = [11] if QUICK else list(range(11, 16))
OUT = Path('results') / STUDY / 'paper' / f'trial_{TRIAL:05d}'
_sf = Path('results') / STUDY / 'study_settings.json'
_saved = json.loads(_sf.read_text()) if _sf.is_file() else {}
A = int(os.environ.get('PAPER_ASSEMBLY') or (_saved.get('assembly_sizes') or [20])[0])
BASE = dict(patterns=3, assembly=A, cued=A // 2, presentations=50)
CUES = sorted({max(1, round(A * k / 20)) for k in (10, 8, 6, 4, 3, 2, 1)}, reverse=True)

def cond(**change):
    c = dict(BASE); c.update(change); return c

PLAN = {
    'final': [(cond(), FINAL_SEEDS)],
    'cue': [(cond(cued=k), SWEEP_SEEDS) for k in ([CUES[0], CUES[-2]] if QUICK else CUES)],
    'patterns': [(cond(patterns=k), SWEEP_SEEDS) for k in ([3, 7] if QUICK else [3, 4, 5, 6, 7])],
    'training': [(cond(presentations=k), SWEEP_SEEDS) for k in ([1, 50] if QUICK else [1, 5, 10, 20, 35, 50, 65])],
    'size': [(cond(assembly=a, cued=a // 2), SWEEP_SEEDS) for a in ([A // 2, A] if QUICK else [A // 2, A, A * 3 // 2])],
}
tag = lambda c: f'p{c["patterns"]}_a{c["assembly"]}_c{c["cued"]}_t{c["presentations"]}'
KEYS = ('num_patterns', 'test_size_fraction', 'max_presentation_train', 'max_presentation_test',
        'injected_current', 'stim_duration', 'num_spikes', 'inter_stim_interval', 'step_duration',
        'score_window_ms')

optuna.logging.set_verbosity(optuna.logging.WARNING)
study = optuna.load_study(study_name=STUDY, storage=f'sqlite:///{Path("study_dbs").resolve() / (STUDY + ".db")}')
trial = next((t for t in study.trials if t.number == TRIAL), None)
if trial is None or trial.state != optuna.trial.TrialState.COMPLETE:
    sys.exit(f'Trial {TRIAL} of {STUDY} is not a completed trial')
base_sim = json.loads(Path('ca3_reference_params.json').read_text())['base_simulation']
if os.environ.get('PAPER_STDP'):
    _a, _t = (float(x) for x in os.environ['PAPER_STDP'].split(','))
    stdp = {'stdp_alpha': _a, 'stdp_tau': _t}
elif 'stdp_alpha' in trial.params:
    stdp = {'stdp_alpha': trial.params['stdp_alpha'], 'stdp_tau': trial.params['stdp_tau']}
else:
    sys.exit(f'Trial {TRIAL} of {STUDY} has no STDP values of its own. Give them, for example: '
             f'PAPER_STDP=0.049,4.0 python paper_experiments.py {STUDY} {TRIAL} final')
OUT.mkdir(parents=True, exist_ok=True)

def run_dir(c, seed):
    return OUT / tag(c) / f'assembly_{c["assembly"]}' / f'seed_{seed}'

def done(c, seed):
    d = run_dir(c, seed)
    return all((d / f).is_file() for f in ('memory_metrics.json', 'experiment_metrics.json'))

def run(c, seed):
    memory = {k: base_sim[k] for k in KEYS}
    memory.update(num_patterns=c['patterns'], assembly_size=c['assembly'],
                  test_size_fraction=(c['cued'] + 0.4) / c['assembly'],
                  max_presentation_train=c['presentations'], test_time_offset_ms=0, rand_seed=seed)
    spec = OUT / f'{tag(c)}.json'
    spec.write_text(json.dumps({'memory_metric': 'kopsick_pcc_strict', 'stdp': stdp, 'memory': memory}, indent=2))
    proc = subprocess.run([sys.executable, 'src/ca3_experiments.py', 'test-memory', '--source', 'trial',
                           '--study-name', STUDY, '--trial-number', str(TRIAL), '--memory-params', 'manual',
                           '--memory-config', str(spec), '--test-seed', str(seed), '--exe', EXE,
                           '--output-dir', str(OUT / tag(c))], capture_output=True, text=True)
    if proc.returncode == 0 and done(c, seed):
        return 'ok'
    return ' | '.join([l.strip() for l in (proc.stderr + proc.stdout).splitlines() if l.strip()][-2:])[:160]

todo, seen = [], set()
for section in SECTIONS:
    for c, seeds in PLAN.get(section, []):
        for seed in seeds:
            key = (tag(c), seed)
            if key not in seen:
                seen.add(key); todo.append((c, seed))
missing = [(c, s) for c, s in todo if not done(c, s)]
print(f'{STUDY} trial {TRIAL}: STDP alpha {stdp["stdp_alpha"]:.4f}, tau {stdp["stdp_tau"]:.2f} ms. '
      f'{len(todo)} runs needed, {len(todo) - len(missing)} already done, {len(missing)} to run.', flush=True)
failed = {}
for i, (c, seed) in enumerate(missing, 1):
    status = run(c, seed)
    if status != 'ok':
        failed[(tag(c), seed)] = status
    print(f'[{i}/{len(missing)}] {tag(c)} seed {seed}: {status}', flush=True)

WEIGHT = {'silence': 0.4, 'periodicity': 0.4, 'firing': 0.1, 'change': 0.1}
def collect(section, c, seed):
    d = run_dir(c, seed)
    if not done(c, seed):
        return None
    load = lambda name: json.loads((d / name).read_text()) if (d / name).is_file() else {}
    exp, mem, cost = load('experiment_metrics.json'), load('memory_metrics.json'), load('activity_cost_proxy.json')
    pp = mem['per_pattern']; mean = lambda k: sum(x[k] for x in pp) / len(pp)
    comp = exp['biology_weighted_components']; hz = exp['firing_rates_hz']
    spikes = cost.get('spike_counts_by_phase_and_population', {}); events = cost.get('estimated_transmitted_synaptic_events_by_phase', {})
    row = dict(section=section, condition=tag(c), seed=seed, patterns=c['patterns'], assembly_size=c['assembly'],
               cued_cells=c['cued'], cue_removed_pct=100 * (1 - c['cued'] / c['assembly']),
               presentations=c['presentations'],
               pyramidal_hz=hz['0'], basket_hz=hz['1'], mfa_hz=hz['2'],
               biology_score=exp['biology_score'], rate_match=exp.get('rate_match_score'),
               **{f'{k}_score': comp[k] / w for k, w in WEIGHT.items() if k in comp},
               uncued_recalled=mean('omitted_target_active_in_gamma'), uncued_total=mean('omitted_cells'),
               off_target_active=mean('off_target_active_in_gamma'),
               training_response_cells=mean('training_response_active_cells'),
               precision=mean('precision'), recall=mean('recall'), f1=mean('f1'),
               reconstruction_paper=mem['memory_kopsick_pcc'], reconstruction_vs_assembly=mem['memory_target_pcc'],
               reconstruction_strict=mem['memory_kopsick_pcc_strict'],
               neurons=exp.get('total_neurons'), synapses=exp.get('expected_synapses'),
               rest_spikes_per_s=sum(spikes.get('rest', {}).values()) / 5.0 if spikes else None,
               rest_synaptic_events_per_s=events.get('rest', 0) / 5.0 if events else None,
               recall_test_synaptic_events=events.get('partial'), training_synaptic_events=events.get('train'))
    return row

rows = []
for section in SECTIONS:
    for c, seeds in PLAN.get(section, []):
        rows += [r for r in (collect(section, c, s) for s in seeds) if r]
if rows:
    with open(OUT / 'paper_results.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def ms(values, fmt='{:.2f}'):
    values = [v for v in values if v is not None]
    if not values:
        return '-'
    sd = statistics.stdev(values) if len(values) > 1 else 0.0
    return f'{fmt.format(statistics.mean(values))} ± {fmt.format(sd)}'

summary = []
VARIED = {'cue': ('cued_cells', 'cued cells'), 'patterns': ('patterns', 'patterns'),
          'training': ('presentations', 'presentations'), 'size': ('assembly_size', 'assembly size')}
for section in SECTIONS:
    mine = [r for r in rows if r['section'] == section]
    if not mine:
        continue
    if section == 'final':
        print(f'\n== FINAL NETWORK, baseline protocol, {len(mine)} held-out seeds (mean ± SD) ==')
        for label, key, fmt in [('Pyramidal rate (Hz)', 'pyramidal_hz', '{:.2f}'), ('Basket rate (Hz)', 'basket_hz', '{:.2f}'),
                                ('MFA ORDEN rate (Hz)', 'mfa_hz', '{:.2f}'), ('Resting-state score', 'biology_score', '{:.3f}'),
                                ('  silence term (0-1)', 'silence_score', '{:.3f}'), ('  periodicity term (0-1)', 'periodicity_score', '{:.3f}'),
                                ('  firing term (0-1)', 'firing_score', '{:.3f}'), ('  change term (0-1)', 'change_score', '{:.3f}'),
                                ('Uncued cells recalled (of 10)', 'uncued_recalled', '{:.2f}'), ('Off-target cells active', 'off_target_active', '{:.2f}'),
                                ('Precision', 'precision', '{:.3f}'), ('Recall', 'recall', '{:.3f}'), ('F1', 'f1', '{:.3f}'),
                                ('Reconstruction, paper metric', 'reconstruction_paper', '{:.3f}'),
                                ('Reconstruction vs true assembly', 'reconstruction_vs_assembly', '{:.3f}'),
                                ('Reconstruction, strict', 'reconstruction_strict', '{:.3f}'),
                                ('Rest spikes per second', 'rest_spikes_per_s', '{:.0f}'),
                                ('Rest synaptic events per second', 'rest_synaptic_events_per_s', '{:.0f}'),
                                ('Synaptic events, recall test', 'recall_test_synaptic_events', '{:.0f}')]:
            if key in mine[0]:
                value = ms([r[key] for r in mine], fmt); print(f'  {label:<34} {value}')
                summary.append(dict(section=section, condition='baseline', measure=label.strip(), value=value, seeds=len(mine)))
        print(f'  Neurons {mine[0]["neurons"]}, expected synapses {mine[0]["synapses"]:.0f}')
        continue
    key, name = VARIED[section]
    print(f'\n== {section.upper()}: reconstruction against {name} (mean ± SD over seeds) ==')
    print(f'{name:>14} {"seeds":>5} {"uncued recalled":>16} {"off-target":>12} {"paper":>14} {"vs assembly":>14} {"strict":>14}')
    for value in sorted({r[key] for r in mine}, reverse=(section == 'cue')):
        g = [r for r in mine if r[key] == value]
        recalled = f'{statistics.mean(r["uncued_recalled"] for r in g):.1f} of {g[0]["uncued_total"]:.0f}'
        line = dict(section=section, condition=f'{name} = {value}', seeds=len(g), uncued_recalled=recalled,
                    off_target=ms([r['off_target_active'] for r in g]), paper=ms([r['reconstruction_paper'] for r in g], '{:.3f}'),
                    vs_assembly=ms([r['reconstruction_vs_assembly'] for r in g], '{:.3f}'),
                    strict=ms([r['reconstruction_strict'] for r in g], '{:.3f}'))
        summary.append(line)
        print(f'{value:>14} {len(g):>5} {recalled:>16} {line["off_target"]:>12} {line["paper"]:>14} {line["vs_assembly"]:>14} {line["strict"]:>14}')
if summary:
    fields = sorted({k for s in summary for k in s}, key=lambda k: ['section', 'condition', 'measure', 'value', 'seeds'].index(k) if k in ['section', 'condition', 'measure', 'value', 'seeds'] else 9)
    with open(OUT / 'paper_summary.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(summary)

if 'params' in SECTIONS:
    configs = sorted(OUT.glob('*/assembly_*/seed_*/config.txt'))
    if not configs:
        print('\n(params: no finished run yet; run the "final" section first)')
    else:
        cfg = dict(line.split(None, 1) for line in configs[0].read_text().splitlines() if ' ' in line)
        names = [cfg[f'group_name_{g}'] for g in range(3)]
        print('\n== FINAL NETWORK PARAMETERS ==')
        table = [('population', 'cells', 'noise mu', 'noise sigma')]
        for g in range(3):
            table.append((names[g], cfg[f'n_{g}'], cfg.get(f'bg_noise_mu_{g}', '-'), cfg.get(f'bg_noise_sigma_{g}', '-')))
        table.append(('', '', '', ''))
        table.append(('pathway', 'probability', 'weight', 'fast synaptic gain'))
        for pre in range(3):
            for post in range(3):
                k = f'{pre}{post}'
                table.append((f'{names[pre]} -> {names[post]}', f'{float(cfg["p_" + k]):.4f}', f'{float(cfg["winit_" + k]):.3f}',
                              f'{float(cfg["g_" + k]):.4f}'))
        table.append(('', '', '', ''))
        table += [('STDP alpha', cfg.get('stdp_alpha', '-'), '', ''), ('STDP tau (ms)', cfg.get('stdp_tau', '-'), '', ''),
                  ('Pyramidal weight ceiling', cfg.get('wmax_00', '-'), '', ''),
                  ('Pyramidal noise sigma in pattern window', cfg.get('bg_noise_sigma_pattern_0', '-'), '', ''),
                  ('Startup pulse (pA)', cfg.get('startup_stim_current_0', '-'), '', ''),
                  ('Startup cells', cfg.get('startup_stim_neurons_0', '-'), '', '')]
        for r in table:
            print(f'  {r[0]:<42} {r[1]:>12} {r[2]:>10} {r[3]:>24}')
        with open(OUT / 'network_parameters.csv', 'w', newline='') as f:
            csv.writer(f).writerows(table)
if failed:
    print(f'\n{len(failed)} run(s) FAILED and are missing from the tables:')
    for (t, s), status in failed.items():
        print(f'  {t} seed {s}: {status}')
print(f'\nFiles in {OUT}: paper_results.csv (one row per run), paper_summary.csv, network_parameters.csv')
