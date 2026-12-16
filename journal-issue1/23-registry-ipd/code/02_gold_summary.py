"""Summaries of results/gold_variants.json (true-IPD check; one duplicated dataset removed) -> results/gold_summary.json, results/gold_table.csv.
Fold error = exp(|log(recon HR) - log(true HR)|). Median CI: bootstrap over datasets (2000, seed 20261209).
Design labels are the analyst's reading of the dataset descriptions in the repository script labels (owner to verify)."""
import json, os, random, statistics, csv
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
d = json.load(open(os.path.join(RES, 'gold_variants.json')))
rows = [r for r in d['rows'] if 'error' not in r]
# 'retinopathy' and 'diabetic' are the same diabetic-retinopathy laser-trial data (197 v 197, 155 events); keep one.
# Both treat the paired eyes of a patient as independent arms.
DUPLICATE = {'retinopathy': 'diabetic'}
for dup, kept in DUPLICATE.items():
    a, b = ([r for r in rows if r['ds'] == n] for n in (dup, kept))
    assert len(a) == 1 and len(b) == 1 and all(a[0][k] == b[0][k] for k in ('n_exp', 'n_ctl', 'events', 'true_HR', 'censored_frac')) and a[0]['variants'] == b[0]['variants'], 'not identical'
rows = [r for r in rows if r['ds'] not in DUPLICATE]
RANDOMIZED = {'veteran','pbc','diabetic','retinopathy','myeloid','udca2','gehan','pharmacoSmoking','cgd_fe','bladder_fe','burn'}
def grp(r):
    if r['ds'].startswith('cbio'): return 'cbioportal_cohort'
    return 'randomized' if r['ds'] in RANDOMIZED else 'observational_or_unclear'
for r in rows: r['group'] = grp(r)
big = lambda r: r['n_exp'] >= 100 and r['n_ctl'] >= 100
def med(xs): return statistics.median(xs) if xs else None
def boot(xs, B=2000, seed=20261209):
    if len(xs) < 3: return None
    rng = random.Random(seed); ms = sorted(statistics.median([rng.choice(xs) for _ in xs]) for _ in range(B))
    return [ms[int(0.025*B)], ms[int(0.975*B)]]
def summ(sub, vid, kind):
    xs = [r['variants'][vid][kind + '_logerr'] for r in sub if r['variants'][vid][kind + '_logerr'] is not None]
    dirs = [r['variants'][vid][kind + '_dir_ok'] for r in sub if r['variants'][vid][kind + '_dir_ok'] is not None]
    f = [2.718281828459045 ** x for x in xs]
    return {'n': len(xs), 'median_fold': round(med(f), 3) if f else None,
            'median_fold_ci95': [round(v, 3) for v in boot(f)] if boot(f) else None,
            'within20': sum(1 for v in f if v < 1.2), 'within10': sum(1 for v in f if v < 1.1),
            'p90_fold': round(sorted(f)[int(0.9*(len(f)-1))], 3) if f else None,
            'direction_ok': sum(1 for v in dirs if v), 'n_dir': len(dirs)}
subsets = {'all_sets': rows, 'ge100_per_arm': [r for r in rows if big(r)],
           'ge100_noncbio': [r for r in rows if big(r) and r['group'] != 'cbioportal_cohort'],
           'ge100_cbio': [r for r in rows if big(r) and r['group'] == 'cbioportal_cohort'],
           'ge100_other': [r for r in rows if big(r) and r['group'] == 'observational_or_unclear'],
           'ge100_randomized': [r for r in rows if big(r) and r['group'] == 'randomized'],
           'randomized_any_size': [r for r in rows if r['group'] == 'randomized'],
           'ge100_censored_gt70': [r for r in rows if big(r) and r['censored_frac'] > 0.70],
           'ge100_censored_le70': [r for r in rows if big(r) and r['censored_frac'] <= 0.70]}
out = {'duplicate_removed': DUPLICATE, 'counts': {k: len(v) for k, v in subsets.items()}, 'summary': {}}
for sk, sub in subsets.items():
    out['summary'][sk] = {}
    for v in d['variants']:
        out['summary'][sk][v['id']] = {'curve_only': summ(sub, v['id'], 'curve_only'), 'informed': summ(sub, v['id'], 'informed')}
# agreement with repository's committed result (base variant, 4 dp)
repo = json.load(open(os.path.join(os.environ.get('REGISTRY_IPD_DIR') or os.path.join(HERE, '..', '..', '..', '..', 'registry-ipd'), 'realipd', 'goldstandard_results.json')))
rm = {r['ds']: r for r in repo if r and 'error' not in r}
mx = 0
# the repository builds each arm's grid separately, so it is compared with the per_arm run
pa = {r['ds']: r for r in json.load(open(os.path.join(RES, 'gold_variants_grid_per_arm.json')))['rows'] if 'error' not in r}
for r in rows:
    rr = rm.get(r['ds'])
    r2 = pa.get(r['ds'])
    if rr and r2: mx = max(mx, abs(r2['variants']['base']['curve_only_logerr'] - rr['curve_only']['HR_logerr']), abs(r2['variants']['base']['informed_logerr'] - rr['censoring_informed']['HR_logerr']))
out['max_abs_diff_vs_repo_committed_logerr_base_per_arm_grid'] = mx
# per-dataset table (base + K4)
with open(os.path.join(RES, 'gold_table.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['ds','group','n_exp','n_ctl','events','censored_frac','true_HR','fold_curve_base','fold_informed_base','fold_curve_K4','fold_informed_K4'])
    fo = lambda x: '' if x is None else round(2.718281828459045**x, 3)
    for r in rows:
        v = r['variants']; w.writerow([r['ds'], r['group'], r['n_exp'], r['n_ctl'], r['events'], r['censored_frac'], r['true_HR'], fo(v['base']['curve_only_logerr']), fo(v['base']['informed_logerr']), fo(v['K4']['curve_only_logerr']), fo(v['K4']['informed_logerr'])])
json.dump(out, open(os.path.join(RES, 'gold_summary.json'), 'w'), indent=1)
print(out['counts']); print('max diff vs repo', mx)
for sk in ('all_sets','ge100_per_arm','ge100_noncbio','ge100_cbio','ge100_randomized','randomized_any_size'):
    for vid in ('base','K4','K5r2','ev0.9'):
        s = out['summary'][sk][vid]; print(sk, vid, 'curve', s['curve_only']['median_fold'], f"{s['curve_only']['within20']}/{s['curve_only']['n']}", 'inf', s['informed']['median_fold'], f"{s['informed']['within20']}/{s['informed']['n']}")
