"""Summarise results/registry_side.json -> results/registry_summary.json (recon vs trivial baselines vs registry-posted HR)."""
import json, os, math, statistics, random
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
d = json.load(open(os.path.join(RES, 'registry_side.json'))); rows = d['rows']
def wilson(k, n, z=1.96):
    if n == 0: return None
    p = k/n; den = 1+z*z/n; c = (p+z*z/(2*n))/den; h = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return [round(c-h,3), round(c+h,3)]
def boot_med(xs, B=2000, seed=20261209):
    rng = random.Random(seed); ms = sorted(statistics.median([rng.choice(xs) for _ in xs]) for _ in range(B)); return [round(ms[int(.025*B)],3), round(ms[int(.975*B)],3)]
def block(sub):
    o = {'n': len(sub)}
    for key in ('recon','cumhaz','null'):
        f = [r['fold_'+key] for r in sub if r['fold_'+key] is not None]
        ci = [r['in_CI_'+key] for r in sub if r['in_CI_'+key] is not None]
        o[key] = {'n_fold': len(f), 'median_fold': round(statistics.median(f),3) if f else None, 'median_fold_ci95': boot_med(f) if len(f)>=5 else None,
                  'within20': sum(1 for v in f if v < 1.2), 'in_CI': sum(ci), 'n_CI': len(ci), 'in_CI_wilson95': wilson(sum(ci), len(ci))}
    z = [r['abs_z_recon'] for r in sub if r['abs_z_recon'] is not None]
    o['median_abs_z_recon'] = round(statistics.median(z),3) if z else None
    w = [r['ci_width_fold'] for r in sub if r['ci_width_fold'] is not None]
    o['median_registry_CI_width_fold'] = round(statistics.median(w),3) if w else None
    return o
def repo_block(sub):
    # what the repository's own scoring computes (recon HR = repo_recon_HR, which is exactly 1 when both arms carry the same role)
    f = [math.exp(abs(math.log(r['repo_recon_HR'])-math.log(r['registry_HR']))) for r in sub]
    ci = [(r['registry_CI'][0] <= round(r['repo_recon_HR'],3) <= r['registry_CI'][1]) for r in sub if r['registry_CI']]
    ci_unr = [(r['registry_CI'][0] <= r['repo_recon_HR'] <= r['registry_CI'][1]) for r in sub if r['registry_CI']]
    return {'n': len(sub), 'median_fold': round(statistics.median(f),3), 'within20': sum(1 for v in f if v<1.2), 'in_CI_unrounded': sum(ci_unr), 'in_CI_rounded3dp_as_repo': sum(ci), 'n_CI': len(ci), 'n_hr_exactly_1': sum(1 for r in sub if r['repo_recon_HR']==1)}
out = {'n_scored': len(rows), 'repo_scoring_as_is': repo_block(rows), 'repo_scoring_self_comparison_rows': repo_block([r for r in rows if r['repo_pairing_self_comparison']]),
       'repo_scoring_other_rows': repo_block([r for r in rows if not r['repo_pairing_self_comparison']]),
       'n_roles_determinable': sum(r['determinable'] for r in rows), 'n_self_comparison': sum(r['repo_pairing_self_comparison'] for r in rows),
       'roles_determinable': block([r for r in rows if r['determinable']]), 'roles_undetermined_default_pairing': block([r for r in rows if not r['determinable']]),
       'determinable_events_posted': block([r for r in rows if r['determinable'] and r['events_posted']]), 'determinable_no_events': block([r for r in rows if r['determinable'] and not r['events_posted']]),
       'all': block(rows),
       'curve_source': block([r for r in rows if r['source']=='curve']), 'sibling_source': block([r for r in rows if r['source']=='sibling']),
       'events_posted': block([r for r in rows if r['events_posted']]), 'no_events_posted': block([r for r in rows if not r['events_posted']]),
       'K_le4': block([r for r in rows if r['K_min'] <= 4]), 'K_ge5': block([r for r in rows if r['K_min'] >= 5]),
       'registry_CI_excludes_1': block([r for r in rows if r['registry_CI'] and not (r['registry_CI'][0] <= 1 <= r['registry_CI'][1])]),
       'registry_CI_includes_1': block([r for r in rows if r['registry_CI'] and (r['registry_CI'][0] <= 1 <= r['registry_CI'][1])]),
       'unique_ncts': len({r['nct'] for r in rows})}
k=json.load(open(os.path.join(RES,'registry_side.json')))['census']['minK']
out['census_minK_ge5']=sum(v for kk,v in k.items() if int(kk)>=5); out['census_minK_ge3']=sum(v for kk,v in k.items() if int(kk)>=3); out['census_minK_total']=sum(k.values())
# agreement with committed gallery_expanded.json
g = json.load(open('C:/Projects/registry-ipd/realipd/gallery_expanded.json'))
gm = {r['nct']: r for r in g['rows']}
out['max_abs_diff_recon_HR_vs_repo'] = max(abs(r['recon_HR']-gm[r['nct']]['recon_HR']) for r in rows if r['nct'] in gm)
out['n_in_repo_rows'] = sum(1 for r in rows if r['nct'] in gm)
json.dump(out, open(os.path.join(RES, 'registry_summary.json'), 'w'), indent=1)
for k in ('all','events_posted','no_events_posted','K_le4','K_ge5','registry_CI_excludes_1','registry_CI_includes_1'):
    b = out[k]; print(k, b['n'], {m: (b[m]['median_fold'], f"{b[m]['within20']}/{b[m]['n_fold']}", f"{b[m]['in_CI']}/{b[m]['n_CI']}") for m in ('recon','cumhaz','null')}, 'absz', b['median_abs_z_recon'], 'w', b['median_registry_CI_width_fold'])
print(out['max_abs_diff_recon_HR_vs_repo'], out['n_in_repo_rows'], out['unique_ncts'])
