"""Post hoc (23 Dec 2026) summaries answering the fresh review F items. Writes results/post_review_summary.json.
 F1: sim_baseline.json (27_sim_baseline.js): two-line baseline and arm sizes 50/150/400 in the simulation.
 F3: bootstrap of the true-data median fold error resampling source cohorts (clusters assigned by the analyst from dataset labels; unverified).
 F4: signed bias (median log reconstructed HR minus log true HR) in simulation and on true data.
 F5: pinned-interval coverage by cell.   F6: signed log difference, reconstruction minus posted HR, 33 records."""
import json, os, math, random, statistics
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
J = lambda n: json.load(open(os.path.join(R, n), encoding='utf-8'))
med = statistics.median
out = {}
# F1 + F4 simulation
sb = J('sim_baseline.json'); sim = J('simulation.json')
def stats(rows, key):
    xs = [r[key] for r in rows if r.get(key) is not None]
    f = [math.exp(abs(x)) for x in xs]
    return {'n': len(xs), 'median_log_bias': round(med(xs), 4), 'median_fold': round(med(f), 3), 'within20': round(sum(v < 1.2 for v in f) / len(f), 3)}
out['sim_baseline'] = {}
for n in (50, 150, 400):
    rows = [r for c in sb if c['n'] == n for r in c['rows']]
    o = {}
    for K in (4, 8):
        o[f'K{K}'] = {'reconstruction': stats(rows, f'K{K}_rec'), 'two_line': stats(rows, f'K{K}_two')}
        pr = [(r[f'K{K}_rec'], r[f'K{K}_two'], r[f'K{K}_true_log']) for r in rows if r.get(f'K{K}_rec') is not None and r.get(f'K{K}_two') is not None]
        o[f'K{K}']['n_pairs'] = len(pr)
        o[f'K{K}']['recon_closer'] = sum(abs(a) < abs(b) for a, b, t in pr); o[f'K{K}']['two_line_closer'] = sum(abs(b) < abs(a) for a, b, t in pr)
        # reversal: estimated log HR = true log + error; reversed when sign differs from the true log HR
        o[f'K{K}']['reconstruction']['reversed'] = sum((t + a) * t < 0 for a, b, t in pr)
        o[f'K{K}']['two_line']['reversed'] = sum((t + b) * t < 0 for a, b, t in pr)
    out['sim_baseline'][str(n)] = o
# n = 150 must reproduce the original simulation (same seeds): max abs difference in curve-only log error
mx = 0; cnt = 0
orig = {c['cell']['id']: c for c in sim['A']}
for c in sb:
    if c['n'] != 150: continue
    for r, o in zip(c['rows'], orig[c['cell']['id']]['rows']):
        for K in (4, 8):
            a, b = r[f'K{K}_rec'], o[f'K{K}_co']
            if a is not None and b is not None: mx = max(mx, abs(a - b)); cnt += 1
out['n150_reproduces_simulation_json'] = {'compared': cnt, 'max_abs_diff_log_error': round(mx, 8)}
ss = J('simulation_summary.json')
out['sim_signed_bias_range'] = {m: [min(v[m]['median_log_bias'] for v in ss['A'].values()), max(v[m]['median_log_bias'] for v in ss['A'].values())] for m in ('K4_co', 'K4_inf', 'K8_co', 'K8_inf')}
out['sim_signed_bias_by_row'] = {k: {m: v[m]['median_log_bias'] for m in v} for k, v in ss['A'].items()}
# F5 pinned coverage
si = J('sim_intervals.json')
out['pinned_cells'] = [{'id': x['cell']['id'], 'shape': x['cell']['shape'], 'scen': x['cell']['scen'], 'drop': x['cell']['drop'], 'covered': x['covered'], 'n': x['n']} for x in si if x['mode'] == 'inf_pinned']
# F3/F4 true data
gv = J('gold_variants.json'); gs = J('gold_summary.json'); dup = gs['duplicate_removed']
rows = [r for r in gv['rows'] if 'error' not in r and r['ds'] not in dup and r['n_exp'] >= 100 and r['n_ctl'] >= 100]
assert len(rows) == 28
def cluster(ds):
    if ds.startswith('cbio2_brcaMETABRIC'): return 'METABRIC'
    if ds in ('ebmt1', 'ebmt3'): return 'EBMT'
    return ds
cl = {}
for r in rows: cl.setdefault(cluster(r['ds']), []).append(r)
out['clusters'] = {'n_sets': len(rows), 'n_clusters': len(cl), 'multi_set_clusters': {k: [r['ds'] for r in v] for k, v in cl.items() if len(v) > 1}}
def boot_cluster(vid, kind, B=2000, seed=20261223):
    keys = list(cl); rng = random.Random(seed); ms = []
    for _ in range(B):
        xs = [math.exp(r['variants'][vid][kind + '_logerr']) for k in (rng.choice(keys) for _ in keys) for r in cl[k]]
        ms.append(med(xs))
    ms.sort(); return [round(ms[int(.025 * B)], 3), round(ms[int(.975 * B)], 3)]
out['gold_cluster_bootstrap'] = {}
for vid in ('K3', 'K4', 'K6', 'base', 'K12'):
    o = {}
    for kind in ('curve_only', 'informed'):
        xs = [r['variants'][vid][kind + '_logerr'] for r in rows]
        sg = [math.log(r['variants'][vid][kind + '_HR'] / r['true_HR']) for r in rows if r['variants'][vid].get(kind + '_HR')]
        o[kind] = {'median_fold': round(med([math.exp(x) for x in xs]), 3), 'ci_cluster': boot_cluster(vid, kind), 'ci_independent_from_gold_summary': gs['summary']['ge100_per_arm'][vid][kind]['median_fold_ci95'],
                   'median_signed_log_bias': round(med(sg), 4), 'n_signed': len(sg), 'n_over': sum(x > 0 for x in sg), 'n_under': sum(x < 0 for x in sg)}
    out['gold_cluster_bootstrap'][vid] = o
# F6 live
ls = J('live_scores.json')
def sd(key):
    xs = [math.log(r[key] / r['registry_HR']) for r in ls if r.get(key) is not None]
    rng = random.Random(20261223); bs = sorted(med([rng.choice(xs) for _ in xs]) for _ in range(2000))
    return {'n': len(xs), 'median_signed_log_diff': round(med(xs), 4), 'ci95': [round(bs[50], 4), round(bs[1949], 4)], 'median_ratio': round(math.exp(med(xs)), 3), 'n_below_posted': sum(x < 0 for x in xs), 'n_above_posted': sum(x > 0 for x in xs)}
out['live_signed'] = {'recon': sd('recon_HR'), 'cumhaz': sd('cumhaz_HR')}
# toward-null shift: median of (log est - log ref) * (-sign(log ref)); positive = estimate closer to HR 1 than the reference
def toward(pairs):
    v = [(math.log(e / t)) * (-1 if math.log(t) > 0 else 1) for e, t in pairs]
    return {'median_toward_null_log': round(med(v), 4), 'n_toward_null': sum(x > 0 for x in v), 'n_away': sum(x < 0 for x in v), 'n': len(v)}
out['gold_toward_null'] = {vid: {kind: toward([(r['variants'][vid][kind + '_HR'], r['true_HR']) for r in rows if r['variants'][vid].get(kind + '_HR')]) for kind in ('curve_only', 'informed')} for vid in ('K3', 'K4', 'K6', 'base', 'K12')}
out['gold_true_hr_above_1'] = sum(r['true_HR'] > 1 for r in rows)
out['live_toward_null'] = {'recon': toward([(r['recon_HR'], r['registry_HR']) for r in ls]), 'cumhaz': toward([(r['cumhaz_HR'], r['registry_HR']) for r in ls if r['cumhaz_HR']])}
out['live_posted_hr_below_1'] = sum(r['registry_HR'] < 1 for r in ls)
tr = [r['trueHR'] for c in sim['A'] for r in c['rows']]
out['sim_true_hr_below_1'] = {'n': len(tr), 'below_1': sum(x < 1 for x in tr)}
json.dump(out, open(os.path.join(R, 'post_review_summary.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
