"""Effect of the posted time grid on the true-data results (>=100 per arm) -> results/gold_grid_sensitivity.json.
Run 01 and 21 with GRID=common_min (default), common_max and per_arm first, then 02."""
import json, os, math, statistics
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
load = lambda n: json.load(open(os.path.join(R, n), encoding='utf-8'))
dup = load('gold_summary.json')['duplicate_removed']
out = {}
for mode, sfx in (('common_min', ''), ('common_max', '_grid_common_max'), ('per_arm', '_grid_per_arm')):
    rows = [r for r in load('gold_variants%s.json' % sfx)['rows'] if 'error' not in r and r['ds'] not in dup and min(r['n_exp'], r['n_ctl']) >= 100]
    base = load('gold_baseline%s.json' % sfx)['summary']
    out[mode] = {}
    for k in ('K3', 'K4', 'K6', 'base', 'K12'):
        o = {'n': len(rows), 'two_line': base[k]}
        for kind in ('curve_only', 'informed'):
            v = [r['variants'][k] for r in rows]
            o[kind] = {'n': sum(x[kind + '_logerr'] is not None for x in v),
                       'median_fold': round(statistics.median(math.exp(x[kind + '_logerr']) for x in v if x[kind + '_logerr'] is not None), 3),
                       'reversed': sum(x[kind + '_dir_ok'] is False for x in v)}
        out[mode][k] = o
json.dump(out, open(os.path.join(R, 'gold_grid_sensitivity.json'), 'w'), indent=1)
for m, x in out.items():
    for k, o in x.items():
        print(m, k, o['curve_only']['median_fold'], o['curve_only']['reversed'], '| two-line', o['two_line']['median_fold'], o['two_line']['reversed'], o['two_line']['recon_closer'], o['two_line']['ratio_closer'], '| inf', o['informed']['median_fold'], o['informed']['reversed'], 'n', o['n'], o['two_line']['n'])
