"""results/live_scores.json -> results/live_summary.json: medians, within 20%, inclusion (Wilson), paired differences. Post hoc."""
import json, os, math, statistics, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
rows = json.load(open(os.path.join(R, 'live_scores.json')))
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return [round(c-h, 3), round(c+h, 3)]
def boot(xs, f, B=2000, seed=20261212):
    rng = random.Random(seed); v = sorted(f([rng.choice(xs) for _ in xs]) for _ in range(B))
    return [round(v[int(.025*B)], 3), round(v[int(.975*B)], 3)]
out = {'n': len(rows), 'n_with_95ci': sum(r['registry_CI95'] is not None for r in rows), 'harvested_count_ignored': sum(r['harvested_count_ignored'] for r in rows)}
for k in ('recon', 'cumhaz', 'null'):
    f = [r['fold_'+k] for r in rows if r['fold_'+k] is not None]; c = [r['in_CI_'+k] for r in rows if r['in_CI_'+k] is not None]
    out[k] = {'n_fold': len(f), 'median_fold': round(statistics.median(f), 3), 'median_fold_ci95': boot(f, statistics.median), 'within20': sum(v < 1.2 for v in f),
              'in_CI': sum(c), 'n_CI': len(c), 'wilson95': wilson(sum(c), len(c))}
for k in ('cumhaz', 'null'):
    pairs = [(r['in_CI_recon'], r['in_CI_'+k]) for r in rows if r['in_CI_recon'] is not None and r['in_CI_'+k] is not None]
    d = lambda p: sum(int(a) - int(b) for a, b in p) / len(p)
    fp = [math.log(r['fold_recon']) - math.log(r['fold_'+k]) for r in rows if r['fold_'+k] is not None]
    out['paired_vs_'+k] = {'n': len(pairs), 'recon_only': sum(a and not b for a, b in pairs), 'other_only': sum(b and not a for a, b in pairs),
                           'difference': round(d(pairs), 3), 'ci95': boot(pairs, d),
                           'n_fold': len(fp), 'recon_closer': sum(x < 0 for x in fp), 'other_closer': sum(x > 0 for x in fp)}
c = [r for r in rows if r['registry_CI95']]
out['median_registry_ci_width_fold'] = round(statistics.median(r['registry_CI95'][1]/r['registry_CI95'][0] for r in c), 2)
out['opposite_side_of_1'] = sum((r['recon_HR']-1)*(r['registry_HR']-1) < 0 for r in rows)
def brief(sub):
    o = {'n': len(sub), 'n_with_95ci': sum(r['registry_CI95'] is not None for r in sub), 'opposite_side_of_1': sum((r['recon_HR']-1)*(r['registry_HR']-1) < 0 for r in sub)}
    for k in ('recon', 'cumhaz', 'null'):
        f = [r['fold_'+k] for r in sub if r['fold_'+k] is not None]; c = [r['in_CI_'+k] for r in sub if r['in_CI_'+k] is not None]
        o[k] = {'n_fold': len(f), 'median_fold': round(statistics.median(f), 3), 'within20': sum(v < 1.2 for v in f), 'in_CI': sum(c), 'n_CI': len(c)}
    return o
out['subsets'] = {'same_measure': brief([r for r in rows if r['same_measure']]), 'other_measure': brief([r for r in rows if not r['same_measure']]),
                  'same_time_frame': brief([r for r in rows if r['same_time_frame']]), 'time_labels_agree': brief([r for r in rows if r['time_labels_agree']])}
def counted(tag, est):
    return [{'nct': r['nct'], 'posted_counts': r['posted_counts' if tag == 1 else 'posted_counts_v2'], 'registry_HR': r['registry_HR'], 'registry_CI95': r['registry_CI95'],
             'recon_HR': r['recon_HR'], 'counted_HR': r[est + '_HR'], 'in_CI_recon': r['in_CI_recon'], 'in_CI_counted': r['in_CI_' + est], 'fold_recon': r['fold_recon'], 'fold_counted': r['fold_' + est]}
            for r in rows if r.get(est + '_HR') is not None]
out['with_posted_counts'] = counted(1, 'counted'); out['with_posted_counts_v2'] = counted(2, 'counted_v2')
out['opposite_rows'] = [{'nct': r['nct'], 'registry_HR': r['registry_HR'], 'recon_HR': r['recon_HR']} for r in rows if (r['recon_HR']-1)*(r['registry_HR']-1) < 0]
json.dump(out, open(os.path.join(R, 'live_summary.json'), 'w'), indent=1); print(json.dumps(out))
