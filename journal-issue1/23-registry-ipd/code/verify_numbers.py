"""Check headline numbers and new text of manuscript.md against saved results. Exit 1 on any mismatch."""
import json, os, re, gzip, statistics, hashlib, sys, math
H = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(H, '..'); R = os.path.join(P, 'results')
M = open(os.path.join(P, 'manuscript.md'), encoding='utf-8').read()
J = lambda n: json.load(open(os.path.join(R, n), encoding='utf-8'))
ev, ls, gs, ss, si, rows, gold = J('event_count_screen.json'), J('live_summary.json'), J('gold_summary.json'), J('simulation_summary.json'), J('sim_intervals.json'), J('live_scores.json'), J('gold_variants.json')
lk, link = J('live_link_summary.json'), J('live_link.json')
fails = []; n = 0
def has(text):
    global n; n += 1
    if text not in M: fails.append('missing: ' + text)
def eq(label, a, b):
    global n; n += 1
    if a != b: fails.append(f'{label}: {a} != {b}')
pct = lambda x: f'{100*x:.0f}%'
def row(text):
    """compare a table row number by number; saved values are rounded to 3 dp, so allow half a unit of the last printed digit"""
    global n; n += 1
    num = r'\d+(?:\.\d+)?'
    shape = lambda t: re.sub(num, '#', t)
    for line in M.split('\n'):
        if shape(line) == shape(text):
            a, b = re.findall(num, line), re.findall(num, text)
            if all(abs(float(x) - float(y)) <= 0.0101 if '.' in x else abs(float(x) - float(y)) <= 1 for x, y in zip(a, b)) and line.split('|')[1] == text.split('|')[1]: return
    fails.append('no matching row: ' + text)
# flow and data faults
has(f"Of {ev['records']} records, {ev['matched_outcome']} had their stored curve reproduced by a live outcome measure and {ev['unmatched']} did not")
has(f"In {ev['records_with_rising_curve']} records at least one stored curve rose over time ({ev['records_rising_by_over_0.01']} by more than one percentage point; {ev['rising_among_matched']} of the {ev['records_with_rising_curve']}")
has(f"In {ev['matched_to_count_measure']}, the matching outcome measure reports counts")
has(f"Taken together, {ev['records_rising_count_or_unmatched']} records")
has(f"In {ev['counts_failing_screen']} of the {ev['records_with_count_all_arms']}")
eq('no event row among stored-count records', ev['counts_with_event_row_in_same_outcome'], 0); eq('one reproduced record with a deaths row', ev['matched_records_with_event_row'], 1)
m_ = J('live_match.json')['records']; eq('which', [k for k, v in m_.items() if v.get('event_count_row_in_outcome')], ['NCT00159861'])
has(f"Of {lk['two_arm_matched']} reproduced two-arm records, {ev['two_arm_same_outcome_hr']} had an HR analysis in the same outcome measure")
has(f"found an HR in {lk['with_hr']}, {lk['hr_from_other_measure']} of them in a different measure, and the reference-arm rule resolved {lk['hr_resolved']} of the {lk['with_hr']}")
eq('scored', ls['n'], lk['hr_resolved']); eq('rows in order', lk['scored_rows_in_order'], lk['hr_resolved']); eq('rising among scored', lk['scored_rising'], 0)
has(f"agreed with the stored times in {lk['time_all_match']} records"); eq('time differ', lk['time_any_differ'], 1)
eq('time record', [k for k, v in link.items() if v.get('time_check', {}).get('points_differ')], ['NCT00686959'])
has(f"linked for only {lk['with_count']} of the {lk['two_arm_matched']} records; under the second, for {lk['v2_with_count']} ({', '.join(lk['v2_records'][:-1])} and {lk['v2_records'][-1]}), {lk['v2_hr_resolved_with_count']} of them scored")
w = ls['with_posted_counts']; eq('v1 scored with counts', len(w), 1)
a2_, b2_ = ls['with_posted_counts_v2']; eq('v2 scored records', [a2_['nct'], b2_['nct']], lk['v2_scored_records'])
eq('v1 result unchanged in v2', (a2_['counted_HR'], a2_['posted_counts']), (w[0]['counted_HR'], w[0]['posted_counts']))
p1, p2_ = list(a2_['posted_counts'].values()), list(b2_['posted_counts'].values())
inp_ = json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8'))
h1, h2 = ([x['total_events'] for x in inp_[r['nct']]['arms']] for r in (a2_, b2_))
has(f"({h1[0]} and {h1[1]} instead of {p1[0]} and {p1[1]}; {h2[0]} and {h2[1]} instead of {p2_[0]} and {p2_[1]})")
has(f"was {a2_['counted_HR']:.2f} instead of {a2_['recon_HR']:.2f} (posted {a2_['registry_HR']:.2f}, 95% CI {a2_['registry_CI95'][0]:.2f} to {a2_['registry_CI95'][1]:.2f}) and {b2_['counted_HR']:.2f} instead of {b2_['recon_HR']:.2f} (posted {b2_['registry_HR']:.2f}, no 95% interval)")
eq('counts move away', [abs(math.log(r['counted_HR'] / r['registry_HR'])) > abs(math.log(r['recon_HR'] / r['registry_HR'])) for r in (a2_, b2_)], [True, True]); eq('no CI', b2_['registry_CI95'], None)
has(f"was linked in {lk['with_count']} of {lk['two_arm_matched']} two-arm records by our first rule and {lk['v2_with_count']} by a broader second")
tf_ = ls['subsets']['same_time_frame']
has(f"In those {tf_['n']} ({tf_['n_with_95ci']} with a 95% interval), the reconstruction fell inside the interval in {tf_['recon']['in_CI']}, the two-line calculation in {tf_['cumhaz']['in_CI']} and HR = 1 in {tf_['null']['in_CI']}, with median fold errors of {tf_['recon']['median_fold']:.2f}, {tf_['cumhaz']['median_fold']:.2f} and {tf_['null']['median_fold']:.2f}")
has(f"Of these, {lk['hr_resolved'] - lk['scored_other_endpoints']} concern overall, progression-free, disease-free or invasive disease-free survival and {lk['scored_other_endpoints']} other")
gb = J('gold_baseline.json'); eq('baseline datasets', gb['datasets'], gs['counts']['ge100_per_arm'])
for label, v_ in (('K = 3', 'K3'), ('K = 4', 'K4'), ('K = 6', 'K6'), ('K = 8', 'base'), ('K = 12', 'K12')):
    g_, b_ = gs['summary']['ge100_per_arm'][v_]['curve_only'], gb['summary'][v_]; eq('ratio defined ' + v_, b_['n'], 28)
    has(f"| {label} | {g_['median_fold']:.2f} | {g_['within20']}/{g_['n']} | {g_['n_dir'] - g_['direction_ok']}/{g_['n_dir']} | {b_['median_fold']:.2f} | {b_['within20']}/{b_['n']} | {b_['reversed']}/{b_['n']} | {b_['recon_closer']} : {b_['ratio_closer']} |")
eq('two-line same at every K', len({(v_['median_fold'], v_['reversed'], v_['within20']) for v_ in gb['summary'].values()}), 1)
has(f"gave {gb['summary']['K4']['median_fold']:.2f}, with {gb['summary']['K4']['reversed']} reversals")
has(f"the reconstruction was closer to the true HR in {gb['summary']['K3']['recon_closer']} and {gb['summary']['K4']['recon_closer']} of 28 datasets")
u = ls['subsets']
has(f"was {u['same_measure']['recon']['median_fold']:.2f} in the {u['same_measure']['n']} records with the HR in the curve's own measure, {u['other_measure']['recon']['median_fold']:.2f} in the {u['other_measure']['n']} linked from another measure, and {u['same_time_frame']['recon']['median_fold']:.2f} in the {u['same_time_frame']['n']} whose")
studies = json.load(gzip.open(os.path.join(R, 'ctgov_api.json.gz'), 'rt', encoding='utf-8'))
eq('fetch date', studies['fetched'], '2026-12-12'); eq('studies returned', len(studies['studies']), 595)
# Table 1 and paired differences
for key, name in (('recon', 'Reconstruction'), ('cumhaz', 'Cumulative-hazard ratio'), ('null', 'HR = 1')):
    x = ls[key]; lo, hi = x['median_fold_ci95']; a, b = x['wilson95']
    has(f"| {name} | {x['median_fold']:.2f} ({lo:.2f} to {hi:.2f}) | {x['within20']}/{x['n_fold']} | {x['in_CI']}/{x['n_CI']} ({pct(a)} to {pct(b)}) |")
pc, pn = ls['paired_vs_cumhaz'], ls['paired_vs_null']
has(f"alone was inside the interval in {pc['recon_only']} record and the ratio alone in {pc['other_only']} (difference {pc['difference']:.2f}, 95% CI {pc['ci95'][0]:.2f} to {pc['ci95'][1]:.2f})")
eq('null reverse', pn['other_only'], 0)
has(f"closer to the posted HR in {pc['recon_closer']} and further in {pc['other_closer']}")
has(f"was {pn['difference']:.2f} ({pn['ci95'][0]:.2f} to {pn['ci95'][1]:.2f}), with {pn['recon_only']} records")
has(f"upper to lower limit {ls['median_registry_ci_width_fold']}")
eq('opposite side', ls['opposite_side_of_1'], 1)
eq('both same', ls['recon']['in_CI'], ls['cumhaz']['in_CI']); has(f"the reconstruction and the two-line calculation each fell inside it in {ls['recon']['in_CI']}, and HR = 1 in {ls['null']['in_CI']}")
# Table 2
for label, v in (('K = 3', 'K3'), ('K = 4', 'K4'), ('K = 6', 'K6'), ('K = 8', 'base'), ('K = 12', 'K12')):
    s = gs['summary']['ge100_per_arm'][v]; cells = []
    for kind in ('curve_only', 'informed'):
        x = s[kind]; lo, hi = x['median_fold_ci95']; cells += [f"{x['median_fold']:.2f} ({lo:.2f} to {hi:.2f})", f"{x['within20']}/{x['n']}", f"{x['n_dir'] - x['direction_ok']}/{x['n_dir']}"]
    row(f"| {label} | " + ' | '.join(cells) + ' |')
wrong = lambda s_, v, k='curve_only': gs['summary'][s_][v][k]['n_dir'] - gs['summary'][s_][v][k]['direction_ok']
G = gs['summary']['ge100_per_arm']
has(f"with the HR on the other side of 1 in {wrong('ge100_per_arm', 'K4')} and {wrong('ge100_per_arm', 'base')} datasets")
has(f"the 90th percentile fold error was {G['K4']['curve_only']['p90_fold']:.2f}")
big = [r for r in gold['rows'] if 'error' not in r and r['ds'] not in gs['duplicate_removed'] and min(r['n_exp'], r['n_ctl']) >= 100]
revs = {(r['ds'], r['true_HR']) for r in big for k in ('K3', 'K4', 'K6', 'base', 'K12') if r['variants'][k]['curve_only_dir_ok'] is False}
eq('reversal datasets', sorted(round(t, 2) for _, t in revs), [1.03, 1.05])
eq('at most two reversals', max(wrong_k for wrong_k in (sum(r['variants'][k]['curve_only_dir_ok'] is False for r in big) for k in ('K3', 'K4', 'K6', 'base', 'K12'))), 2)
has('confined to two datasets with true HRs of 1.03 and 1.05')
t50 = [r['true_HR'] for r in gold['rows'] if 'error' not in r and r['ds'] not in gs['duplicate_removed'] for k in ('K4', 'base') if r['variants'][k]['curve_only_dir_ok'] is False]
eq('all-50 reversal range', (round(min(t50), 2), round(max(t50), 2)), (0.99, 1.05))
x4, x8 = gs['summary']['ge100_per_arm']['K4']['curve_only'], gs['summary']['ge100_per_arm']['base']['curve_only']
has(f"median fold error of {x4['median_fold']:.2f} (bootstrap 95% interval {x4['median_fold_ci95'][0]:.2f} to {x4['median_fold_ci95'][1]:.2f}), {x4['within20']} of 28 were within 20%")
has(f"Eight points gave {x8['median_fold']:.2f} ({x8['within20']} of 28 within 20%")
# time grid
eq('grid of main runs', (gold.get('grid'), gb.get('grid')), ('common_min', 'common_min'))
gc, sg, sgc = J('harvest_grid_check.json'), J('gold_grid_sensitivity.json'), J('sim_grid_check.json')
has(f"shared all posted times in {gc['two_arm_shared_grid']} of {gc['two_arm']} two-arm records ({gc['scored_shared_grid']} of the {gc['scored']} scored")
eq('sim grids identical', (sgc['datasets'], sgc['arms_end_differently']), (1200, 0))
for mode, lead in (('common_max', 'the reconstruction without the count gave '), ('per_arm', 'a separate grid for each arm, the reconstruction gave ')):
    d_ = sg[mode]
    has(lead + f"{d_['K4']['curve_only']['median_fold']:.2f} and {d_['base']['curve_only']['median_fold']:.2f} at four and eight points, with {d_['K4']['curve_only']['reversed']} and {d_['base']['curve_only']['reversed']} reversals")
    has(f"{d_['K4']['two_line']['median_fold']:.2f} and {d_['base']['two_line']['median_fold']:.2f}, with {d_['K4']['two_line']['reversed']} and {d_['base']['two_line']['reversed']} reversals")
inf_ = [sg[g_][k]['informed'] for g_ in sg for k in sg[g_]]
has(f"With the true count the median was {min(x['median_fold'] for x in inf_):.2f} to {max(x['median_fold'] for x in inf_):.2f} under all three constructions, with at most {max(x['reversed'] for x in inf_)} reversal")
S4, S8 = gs['summary'], None
med = lambda s_, v: gs['summary'][s_][v]['curve_only']['median_fold']
has(f"the median was {med('ge100_randomized', 'base'):.2f} in the 4 randomised sets (so classed by an AI reading of dataset descriptions; not verified by a person), {med('ge100_cbio', 'base'):.2f} in the 12 cBioPortal cohorts and {med('ge100_other', 'base'):.2f} in the 12 others (at four points {med('ge100_randomized', 'K4'):.2f}, {med('ge100_cbio', 'K4'):.2f} and {med('ge100_other', 'K4'):.2f})")
eq('group sizes', [gs['counts'][k] for k in ('ge100_randomized', 'ge100_cbio', 'ge100_other')], [4, 12, 12])
_ar = [wrong('all_sets', k) for k in ('K3', 'K4', 'K6', 'K12', 'base')]; _ai = [wrong('all_sets', k, 'informed') for k in ('K3', 'K4', 'K6', 'K12', 'base')]
has(f"{min(_ar)} or {max(_ar)} of 50 were reversed at every K (all with a true HR between 0.99 and 1.05), against {min(_ai)} or {max(_ai)} with the true count")
sim = J('simulation.json')
def sw(key):
    x = [(r['trueHR'], r.get(key)) for c in sim['A'] for r in c['rows'] if r.get(key) is not None]
    return sum((math.log(t) + e) * math.log(t) < 0 for t, e in x), len(x)
eq('sim n', {sw(k)[1] for k in ('K4_co', 'K8_co', 'K4_inf', 'K8_inf')}, {1200}); eq('sim curve same', sw('K4_co')[0], sw('K8_co')[0])
has(f"in {sw('K4_co')[0]} of 1,200 runs at both four and eight points, and the estimate with the count in {sw('K4_inf')[0]} and {sw('K8_inf')[0]}")
mech = J('sim_mechanism.json')
eq('shared choice covered', {x['shared_choice_covered'] for x in mech}, {100})
eq('shared choice width 2.3', {round(x['shared_choice_median_width'], 1) for x in mech}, {2.3}); has('the median width was 2.3 fold in all 12 cells')
hv = [x['share_below_055'] for x in mech if x['cell']['drop'] == 0.06]; has(f"({100*min(hv):.0f}% to {100*max(hv):.0f}% by cell)")
dr = J('direction_reading.json'); sc = link
eq('read all scored', dr['records_read'], lk['hr_resolved'])
eq('direction ids scored', all(sc[n_].get('reference_arm_id') for n_ in dr['state_a_direction']), True)
has(f"read the {dr['records_read']} analysis texts of the scored records: {len(dr['state_a_direction'])} state a direction")
eq('sim engine', gold['engine_commit'], 'f91657d')
cites = []
for g_ in re.findall(r'\[(\d+(?:,\d+)*)\]', M[M.index('## Introduction'):M.index('## References')]):
    for x in g_.split(','):
        if int(x) not in cites: cites.append(int(x))
eq('citation order, all cited', cites, list(range(1, 17))); eq('references', len(re.findall(r'^\d+\. ', M[M.index('## References'):], re.M)), 16)
a = gs['summary']['all_sets']
has(f"median without the count was {a['K4']['curve_only']['median_fold']:.2f} at K = 4 and {a['base']['curve_only']['median_fold']:.2f} at K = 8")
eq('analysable', gs['counts']['all_sets'], 50); eq('big', gs['counts']['ge100_per_arm'], 28); eq('randomised', gs['counts']['ge100_randomized'], 4)
eq('one duplicate removed', gs['duplicate_removed'], {'retinopathy': 'diabetic'})
# Table 3
names = {'PH': 'Proportional', 'nonPH': 'Delayed'}
for scen in ('PH', 'nonPH'):
    for drop in (0, 0.02, 0.06):
        k = f'{scen}_drop{drop}'; A = ss['A'][k]
        row(f"| {names[scen]}, {ss['cens_realised'][k]:.2f} | " + ' | '.join(f"{A[m]['median_fold']:.2f} ({pct(A[m]['within20'])})" for m in ('K4_co', 'K4_inf', 'K8_co', 'K8_inf')) + ' |')
        cells = []
        for mode in ('co', 'inf_default', 'inf_pinned'):
            c = [r for r in si if r['mode'] == mode and r['cell']['scen'] == scen and r['cell']['drop'] == drop]
            cov = sum(r['covered'] for r in c) / sum(r['n'] for r in c); se = 100 * math.sqrt(cov * (1 - cov) / sum(r['n'] for r in c))
            cells.append(f"{pct(cov)} ({'0' if se == 0 else f'{se:.1f}'}); {statistics.mean(r['median_width'] for r in c):.2f}")
        has(f"| {names[scen]}, {ss['cens_realised'][k]:.2f} | " + ' | '.join(cells) + ' |')
for mode in ('co', 'inf_default'):
    c = [r for r in si if r['mode'] == mode]; eq(mode + ' covered all', (sum(r['covered'] for r in c), sum(r['n'] for r in c)), (1200, 1200))
d = [r['median_width'] for r in si if r['mode'] == 'inf_default']; has(f"{min(d):.1f} to {max(d):.1f} fold")
p = [r for r in si if r['mode'] == 'inf_pinned']; has(f"covered {pct(min(r['coverage'] for r in p))} to 100%")
heavy = [r['coverage'] for r in p if r['cell']['drop'] == 0.06]; has(f"and {pct(min(heavy))} to {pct(max(heavy))} at the heaviest dropout, 0.06 per month")
# other text
with_n = [t for t in json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8')).values() if all(a.get('total_events') is not None for a in t['arms'])]
screened = sum(all(a.get('km_points') for a in t['arms']) for t in with_n)
eq('screened count', screened, ev['records_with_count_all_arms'])
has(f"stored for {len(with_n)} records ({pct(len(with_n)/ev['records'])}); {screened} of them had curve points in every arm and were screened")
eq('engine sha', hashlib.sha256(open(os.path.join(H, 'engine_snapshot_f91657d.js'), 'rb').read()).hexdigest()[:8], '5eb3349d')
inp = json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8'))
eq('median posted points', statistics.median(min(len([q for q in (a['km_points'] or []) if q['t'] > 0]) for a in t['arms']) for t in inp.values()), 4)
# F items (22 Dec 2026 review)
ax = J('arxiv_check.json')
for aid, num in (('2511.01785', 7), ('2509.18141', 8)):
    line = [l for l in M.split('\n') if re.match(rf'{num}\. ', l)][0].lower()
    eq('arxiv title ' + aid, ax[aid]['title'].lower().split(': ', 1)[1] in line.replace('-', '-'), True)
    eq('arxiv authors ' + aid, all(a_.split()[-1].lower() in line and a_.split()[0][0].lower() in line for a_ in ax[aid]['authors']), True)
    eq('arxiv id ' + aid, ('arxiv:' + aid) in line, True)
_si = {(r['cell']['id']): r['median_width'] for r in si if r['mode'] == 'inf_default'}
has(f"is a mean of {_si[2]:.2f} (shape 1) and {_si[8]:.2f} (shape 1.5)")
eq('widest cell id 8 is shape 1.5 PH drop 0.06', [r['cell'] for r in si if r['mode'] == 'inf_default' and r['cell']['id'] == 8][0], {'id': 8, 'shape': 1.5, 'scen': 'PH', 'drop': 0.06})
eq('narrowest cell', min(_si, key=_si.get) in (1, 4), True)
eq('pooled range', (f"{min(statistics.mean(r['median_width'] for r in si if r['mode']=='inf_default' and r['cell']['scen']==s_ and r['cell']['drop']==d_) for s_ in ('PH','nonPH') for d_ in (0,0.02,0.06)):.2f}", f"{max(statistics.mean(r['median_width'] for r in si if r['mode']=='inf_default' and r['cell']['scen']==s_ and r['cell']['drop']==d_) for s_ in ('PH','nonPH') for d_ in (0,0.02,0.06)):.2f}"), ('2.24', '4.95'))
has('2.24 to 4.95 pooled over shapes')
for lab, k in (('K = 3', 'K3'), ('K = 4', 'K4'), ('K = 6', 'K6'), ('K = 8', 'base'), ('K = 12', 'K12')):
    c_, i_ = a['K3' if k == 'K3' else k]['curve_only'], a[k]['informed']
    row(f"| All 50, {lab} | {c_['median_fold']:.2f} ({c_['median_fold_ci95'][0]:.2f} to {c_['median_fold_ci95'][1]:.2f}) | {c_['within20']}/50 | {wrong('all_sets', k)}/50 | {i_['median_fold']:.2f} ({i_['median_fold_ci95'][0]:.2f} to {i_['median_fold_ci95'][1]:.2f}) | {i_['within20']}/50 | {wrong('all_sets', k, 'informed')}/50 |")
has('in-sample: the engine')
has('Table S1')
eq('14 unresolved', lk['with_hr'] - lk['hr_resolved'], 14)
for cls in ('[X]', '[H]', '[F]'):
    has('- ' + cls + ' ')
# F items (23 Dec 2026 fresh review): results/post_review_summary.json from code/28_post_review_summary.py
PR = J('post_review_summary.json'); sbl = PR['sim_baseline']
eq('n150 reproduces simulation.json exactly', (PR['n150_reproduces_simulation_json']['compared'], PR['n150_reproduces_simulation_json']['max_abs_diff_log_error']), (2400, 0))
eq('sim true HR below 1', (PR['sim_true_hr_below_1']['n'], PR['sim_true_hr_below_1']['below_1']), (1200, 1174)); has('below 1 in 1,174 of 1,200 runs')
eq('n150 reversals match text', (sbl['150']['K4']['reconstruction']['reversed'], sbl['150']['K8']['reconstruction']['reversed']), (sw('K4_co')[0], sw('K8_co')[0]))
for k_, v_ in PR['sim_signed_bias_by_row'].items():
    eq('signed bias = simulation_summary ' + k_, v_, {m: ss['A'][k_][m]['median_log_bias'] for m in v_})
for scen in ('PH', 'nonPH'):
    for drop in ('0', '0.02', '0.06'):
        k = f'{scen}_drop{drop}'; v_ = PR['sim_signed_bias_by_row'][k]
        has(f"| {names[scen]}, {ss['cens_realised'][k]:.2f} | " + ' | '.join(f"{v_[m]:+.3f}" for m in ('K4_co', 'K4_inf', 'K8_co', 'K8_inf')) + ' |')
b4 = PR['sim_signed_bias_by_row']; k4 = [b4[k]['K4_co'] for k in b4]; k8 = [b4[k]['K8_co'] for k in b4]
eq('five of six positive at K4', sum(x > 0 for x in k4), 5); eq('four of six positive at K8', sum(x > 0 for x in k8), 4)
has(f"(+{min(x for x in k4 if x > 0):.3f} to +{max(k4):.3f})")
for nn in ('50', '150', '400'):
    for m_, lab in (('reconstruction', 'Reconstruction, no count'), ('two_line', 'Two-line calculation')):
        c_ = lambda K: f"{sbl[nn]['K'+str(K)][m_]['median_fold']:.2f} ({sbl[nn]['K'+str(K)][m_]['median_log_bias']:+.3f}; {round(100*sbl[nn]['K'+str(K)][m_]['within20'])}%; {sbl[nn]['K'+str(K)][m_]['reversed']})"
        has(f"| {nn} | {lab} | {c_(4)} | {c_(8)} |")
    eq('1200 runs per size', (sbl[nn]['K4']['n_pairs'], sbl[nn]['K8']['n_pairs']), (1200, 1200))
has(f"{sbl['150']['K4']['recon_closer']} : {sbl['150']['K4']['two_line_closer']} and {sbl['150']['K8']['recon_closer']} : {sbl['150']['K8']['two_line_closer']} runs")
has(f"closer in {sbl['400']['K4']['recon_closer']} : {sbl['400']['K4']['two_line_closer']} runs")
# true data: signed bias and cohort bootstrap
gcb, tn = PR['gold_cluster_bootstrap'], PR['gold_toward_null']
eq('clusters', (PR['clusters']['n_sets'], PR['clusters']['n_clusters'], sorted(PR['clusters']['multi_set_clusters'])), (28, 25, ['EBMT', 'METABRIC'])); has('25 clusters, assigned by us')
eq('22 of 28 true HR above 1', PR['gold_true_hr_above_1'], 22)
for lab, v_ in (('K = 3', 'K3'), ('K = 4', 'K4'), ('K = 6', 'K6'), ('K = 8', 'base'), ('K = 12', 'K12')):
    x = gcb[v_]['curve_only']
    eq('cluster median equals Table 2 ' + v_, x['median_fold'], gs['summary']['ge100_per_arm'][v_]['curve_only']['median_fold'])
    has(f"| {lab} | {x['median_fold']:.2f} ({x['ci_cluster'][0]:.2f} to {x['ci_cluster'][1]:.2f}) | {x['median_signed_log_bias']:+.3f} | {tn[v_]['curve_only']['n_toward_null']}/28 | {gcb[v_]['informed']['median_signed_log_bias']:+.3f} |")
eq('24 nearer 1 at K3 to base, 21 at K12', [tn[v_]['curve_only']['n_toward_null'] for v_ in ('K3', 'K4', 'K6', 'base', 'K12')], [24, 24, 24, 24, 21])
has('24 of 28 datasets at three to eight points and 21 at twelve'); has('Without the count the reconstructed HR was closer to 1 than the true HR in 24 of 28 datasets')
has(f"a median shift of {tn['K4']['curve_only']['median_toward_null_log']:.2f} on the log scale at four points"); has(f"(median shift {tn['K4']['curve_only']['median_toward_null_log']:.2f} on the log scale at four points)")
# registry records: signed difference
lsr = PR['live_signed']; c_, d_ = lsr['recon'], lsr['cumhaz']
sgn = [math.log(r['recon_HR'] / r['registry_HR']) for r in rows]
eq('median signed (recompute)', round(statistics.median(sgn), 4), c_['median_signed_log_diff']); eq('above/below', (sum(x > 0 for x in sgn), sum(x < 0 for x in sgn)), (c_['n_above_posted'], c_['n_below_posted']))
eq('posted HR below 1', (PR['live_posted_hr_below_1'], len(rows)), (28, 33))
has(f"was {c_['median_signed_log_diff']:+.3f} (bootstrap 95% CI {c_['ci95'][0]:.3f} to {c_['ci95'][1]:.3f}; ratio {c_['median_ratio']:.2f}), with the reconstruction above the posted HR in {c_['n_above_posted']} and below it in {c_['n_below_posted']} of {c_['n']}")
has(f"the two-line calculation gave {d_['median_signed_log_diff']:+.3f} ({d_['ci95'][0]:.3f} to {d_['ci95'][1]:.3f})")
ltn = PR['live_toward_null']['recon']; has(f"nearer 1 than the posted HR in {ltn['n_toward_null']} of 33 (median shift {ltn['median_toward_null_log']:.3f} on the log scale)")
# F5: pinned coverage
pc_ = {x['id']: x['covered'] for x in PR['pinned_cells']}
eq('pinned cells = sim_intervals', pc_, {r['cell']['id']: r['covered'] for r in si if r['mode'] == 'inf_pinned'})
has(f"{min(pc_[i] for i in (1,4,7,10))}% to {max(pc_[i] for i in (1,4,7,10))}% of runs at dropout 0.02"); eq('lowest pinned cell is shape 1.5 delayed 0.06', min(pc_, key=pc_.get), 11)
has('the lowest cell, 54%, was shape 1.5 with the delayed effect'); has(f"pools the cells of {pc_[2]}% and {pc_[8]}% (proportional) and {pc_[5]}% and {pc_[11]}% (delayed)")
eq('pooled pinned 56 and 59', ((pc_[2] + pc_[8]) // 2, (pc_[5] + pc_[11]) // 2), (56, 59))
ab = M[M.index('## Abstract'):M.index('## Introduction')].replace('## Abstract', '').replace('**', '')
n += 1
if len(ab.split()) > 350: fails.append(f'abstract {len(ab.split())} words')
n += 1
if re.search(r'[A-Za-z]:[\\/]|/Users/', M): fails.append('local path in manuscript')
for bad in ('earlier draft', 'AI panel', 'Supplementary note', 'account of the AI system', 'as in earlier drafts', 'correction above', 'could not supply', ' ### ', '29 datasets', '51 datasets', '43 other repositories', 'headline checks', 'conservative by construction', 'safe but not sharp', '3,600', 'in 8 and 5 datasets', 'figure2_true_ipd', 'figure3_registry_hr'):
    n += 1
    if bad in M: fails.append('removed text present: ' + bad)
for f in re.findall(r'\]\((figures/[^)]+)\)', M):
    n += 1
    if not os.path.exists(os.path.join(P, f)): fails.append('no figure ' + f)
print(f'checks {n}, mismatches {len(fails)}, abstract words {len(ab.split())}')
for x in fails: print(' ', x)
sys.exit(1 if fails else 0)
