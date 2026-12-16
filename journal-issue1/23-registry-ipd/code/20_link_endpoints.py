"""Link posted event counts and hazard ratios to each reproduced two-arm curve by ENDPOINT, following
results/endpoint_link_rule.txt (post hoc). Reads live_match.json, ctgov_api.json.gz. Writes results/live_link.json
and results/live_link_summary.json. 'count' follows version 1; 'count_v2' follows
results/endpoint_link_rule_v2.txt (adds events-and-censored tables). No reconstruction is run here."""
import json, gzip, os, re, collections, importlib.util, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
api = json.load(gzip.open(os.path.join(R, 'ctgov_api.json.gz'), 'rt', encoding='utf-8'))['studies']
M = json.load(open(os.path.join(R, 'live_match.json'), encoding='utf-8'))['records']
ov_path = os.path.join(R, 'direction_overrides.json')
overrides = json.load(open(ov_path, encoding='utf-8')) if os.path.exists(ov_path) else {}

COMP = re.compile(r'placebo|control|standard of care|standard care|usual care|observation', re.I)
CTYPES = {'PLACEBO_COMPARATOR', 'ACTIVE_COMPARATOR', 'SHAM_COMPARATOR', 'NO_INTERVENTION'}
words = lambda s: set(re.findall(r'[a-z0-9]+', (s or '').lower())) - {'plus', 'and', 'arm', 'group', 'mg', 'the', 'of'}
def comparator_like(title, armgroups):          # same rule as 13_match_outcomes.py
    if COMP.search(title or ''): return True
    best, score = None, 0
    for g in armgroups:
        a, b = words(title), words(g.get('label'))
        s = len(a & b) / len(a | b) if (a | b) else 0
        if s > score: best, score = g, s
    return bool(best and best.get('type') in CTYPES)

def num(x):
    try: return float(str(x).replace(',', ''))
    except (TypeError, ValueError): return None

NOT_OS = r'progress|recurr|relaps|disease.free|event.free|graft|deteriorat|transplant|censor|failure|safety|adverse|due to|on.treatment|non.relapse'
def endpoint(title):
    t = (title or '').lower()
    if re.search(r'invasive disease.free|\bidfs\b', t): return 'IDFS'
    if re.search(r'disease.free|recurrence.free|relapse.free|\bdfs\b|\brfs\b|(recurrence|relapse) or death', t): return 'DFS'
    if re.search(r'progression.free|\bpfs\b|progression or death', t): return 'PFS'
    if re.search(r'event.free survival|\befs\b', t): return 'EFS'
    if re.search(r'overall survival|\bos\b|(participants|patients|subjects) who died|number of deaths|survival (rate|probabilit)|^survival', t) and not re.search(NOT_OS, t): return 'OS'
    c = re.sub(r'\([^)]*\)', ' ', t)
    c = re.sub(r'\bat (months?|weeks?|years?|days?)\b.*$|\bat \d.*$', ' ', c)
    c = re.sub(r'kaplan.meier|\b(estimates?|estimated|proportions?|percentages?|probabilit(y|ies)|number|rates?|of|the|participants|patients|subjects|who|with|were|time|to|a|an)\b', ' ', c)
    c = ' '.join(re.findall(r'[a-z0-9]+', c))
    return 'core:' + c if c else None

def assessor(t):
    t = t.lower()
    if 'investigator' in t: return 'inv'
    if re.search(r'independent|central|blinded|committee|\birc\b|\birf\b|\bbirc\b|\bbicr\b', t): return 'ind'
    return None
def same_endpoint(a, b):
    if endpoint(a) is None or endpoint(a) != endpoint(b): return False
    x, y = assessor(a), assessor(b)
    if x and y and x != y: return False
    f = lambda t: set(re.findall(r'\b(part|phase|period) (\d+|[ivx]+)\b', t.lower()))
    return f(a) == f(b)

norm = lambda s: ''.join(re.findall(r'[a-z0-9]+', (s or '').lower()))
def denoms(om):
    d = om.get('denoms', [])
    pick = next((x for x in d if x.get('units') == 'Participants'), d[0] if d else None)
    return {c['groupId']: num(c.get('value')) for c in pick.get('counts', [])} if pick else {}
def arm_map(curve, other, ids):
    """curve group id -> group id in the other measure, by identical title and equal denominator; None if not possible"""
    ct = {g['id']: norm(g.get('title')) for g in curve.get('groups', [])}
    ot = collections.defaultdict(list)
    for g in other.get('groups', []): ot[norm(g.get('title'))].append(g['id'])
    cd, od = denoms(curve), denoms(other); out = {}
    for i in ids:
        c = ot.get(ct.get(i), [])
        if len(c) != 1 or cd.get(i) is None or od.get(c[0]) != cd.get(i): return None
        out[i] = c[0]
    return out if len(set(out.values())) == len(ids) else None

COUNT_TITLE = r'(number|count) of (deaths|events|recurrences)|(number|count) of (participants|patients|subjects) (who |that )?(died|with (an? )?(event|recurrence|relapse|progression|disease progression|death)|experiencing (an? )?(event|death|disease relapse|disease progression|recurrence))|who died|overall survival.*number of deaths'
def count_values(om, amap):
    if 'PERCENT' in str(om.get('unitOfMeasure', '')).upper() or re.search(r'adverse', om.get('title', ''), re.I): return None
    if not re.search(r'participant|patient|subject|death|event', str(om.get('unitOfMeasure', '')), re.I): return None
    if not re.search(COUNT_TITLE, om.get('title', ''), re.I): return None
    cls = om.get('classes', [])
    if len(cls) != 1 or len(cls[0].get('categories', [])) != 1: return None
    v = {m.get('groupId'): num(m.get('value')) for m in cls[0]['categories'][0].get('measurements', [])}
    d = denoms(om); out = {}
    for i, j in amap.items():
        x = v.get(j)
        if x is None or x != int(x) or not (0 < x <= d[j]): return None
        out[i] = int(x)
    return out

def table_values(om, amap):
    """version 2 only (results/endpoint_link_rule_v2.txt): two rows, events and censored, summing to the denominator"""
    unit = str(om.get('unitOfMeasure', ''))
    if 'PERCENT' in unit.upper() or re.search(r'adverse', om.get('title', ''), re.I): return None
    if not re.search(r'participant|patient|subject|death|event', unit, re.I): return None
    rows = [(f"{c.get('title') or ''} {k.get('title') or ''}", {m.get('groupId'): num(m.get('value')) for m in k.get('measurements', [])})
            for c in om.get('classes', []) for k in c.get('categories', [])]
    if len(rows) != 2: return None
    cens = [r for r in rows if re.search(r'censor', r[0], re.I)]
    ev = [r for r in rows if not re.search(r'censor', r[0], re.I) and re.search(r'event|death|died|observed|progress|relaps|recurr', r[0], re.I)]
    if len(cens) != 1 or len(ev) != 1: return None
    d = denoms(om); out = {}
    for i, j in amap.items():
        e, c = ev[0][1].get(j), cens[0][1].get(j)
        if e is None or c is None or e != int(e) or c != int(c) or not e > 0 or e + c != d[j]: return None
        out[i] = int(e)
    return out

links = {}
for nct, m in M.items():
    if not (m['matched'] and m['n_arms'] == 2): continue
    st = api[nct]; oms = st['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    curve = oms[m['om_index']]; ids = [None, None]
    cohort_ids = m.get('arm_ids')
    links[nct] = {'om_index': m['om_index']}
m_cohort = json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8'))
for nct, L in links.items():
    st = api[nct]; oms = st['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    ci_ = L['om_index']; curve = oms[ci_]; ids = [a['arm_id'] for a in m_cohort[nct]['arms']]
    tf = lambda o: norm(o.get('timeFrame'))
    L.update({'endpoint': endpoint(curve.get('title')), 'curve_title': curve.get('title'), 'arm_ids': ids})
    counts, counts2, hrs = [], [], []
    for i, om in enumerate(oms):
        if i != ci_ and not same_endpoint(curve.get('title', ''), om.get('title', '')): continue
        amap = {x: x for x in ids} if i == ci_ else arm_map(curve, om, ids)
        if amap is None: continue
        same_tf = tf(om) == tf(curve)
        cv = count_values(om, amap)
        if cv: counts.append({'om_index': i, 'title': om.get('title'), 'time_frame': om.get('timeFrame'), 'same_time_frame': same_tf, 'counts': cv})
        cv2 = cv or table_values(om, amap)
        if cv2: counts2.append({'om_index': i, 'title': om.get('title'), 'time_frame': om.get('timeFrame'), 'same_time_frame': same_tf, 'counts': cv2, 'layout': 'single_total' if cv else 'events_and_censored'})
        for an in om.get('analyses', []):
            if re.search(r'hazard ratio|\bHR\b', an.get('paramType', '') or '', re.I) and num(an.get('paramValue')) and set(an.get('groupIds', [])) == set(amap.values()):
                two95 = str(an.get('ciPctValue', '')).startswith('95') and an.get('ciNumSides') != 'ONE_SIDED'
                hrs.append({'order': (0 if i == ci_ else 1 if same_tf else 2, 0 if om.get('type') == 'PRIMARY' else 1, i),
                            'om_index': i, 'title': om.get('title'), 'time_frame': om.get('timeFrame'), 'same_time_frame': same_tf, 'hr': num(an['paramValue']),
                            'ci': [num(an.get('ciLowerLimit')), num(an.get('ciUpperLimit'))] if two95 else None,
                            'analysis_text': ' | '.join(str(an.get(k)) for k in ('groupDescription', 'paramType', 'statisticalComment', 'estimateComment', 'nonInferiorityComment') if an.get(k))})
    if counts:
        tier = [c for c in counts if c['same_time_frame']] or counts
        if len({json.dumps(c['counts'], sort_keys=True) for c in tier}) == 1: L['count'] = tier[0]
        else: L['count_unresolved'] = True
    if counts2:
        tier = [c for c in counts2 if c['same_time_frame']] or counts2
        if len({json.dumps(c['counts'], sort_keys=True) for c in tier}) == 1: L['count_v2'] = tier[0]
        else: L['count_v2_unresolved'] = True
    if hrs:
        hrs.sort(key=lambda h: h['order']); h = hrs[0]; h.pop('order')
        L['hr'] = h; L['n_hr_candidates'] = len(hrs)
        gt = {g['id']: g.get('title') for g in curve.get('groups', [])}
        ag = st.get('protocolSection', {}).get('armsInterventionsModule', {}).get('armGroups', [])
        flags = [comparator_like(gt.get(i), ag) for i in ids]
        ref, rule = (ids[flags.index(True)], 'arm_type_or_title') if flags.count(True) == 1 else (None, 'unresolved')
        if nct in overrides: ref, rule = overrides[nct]['reference_arm_id'], 'analysis_text'
        L.update({'group_titles': [gt.get(i) for i in ids], 'reference_arm_id': ref, 'rule': rule})
# time labels of the curve measure against the stored times, for the records that will be scored
UNIT = {'day': 30.4375, 'week': 30.4375 / 7, 'month': 1.0, 'year': 1 / 12}
def label_times(s):
    s = s.lower()
    return [(float(a), u) for a, u in re.findall(r'(\d+(?:\.\d+)?)\s*-?\s*(day|week|month|year)', s)] + \
           [(float(a), u) for u, a in re.findall(r'\b(day|week|month|year)s?\s*(\d+(?:\.\d+)?)', s)] + \
           [(float(a), u) for lst, u in re.findall(r'((?:\d+, )+(?:and )?\d+) (day|week|month|year)', s) for a in re.findall(r'\d+', lst)]
def time_check(nct, L):
    om = api[nct]['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][L['om_index']]
    t_ = m_cohort[nct]; n_ok = n_bad = n_none = 0
    if t_.get('time_unit') != 'months': return {'points_match': 0, 'points_differ': 0, 'points_no_label': -1}
    for a in t_['arms']:
        for q in a['km_points']:
            if q['t'] <= 0: continue
            labs = []
            for c in om.get('classes', []):
                for cat in c.get('categories', []):
                    for x in cat.get('measurements', []):
                        v = num(x.get('value'))
                        if x.get('groupId') == a['arm_id'] and v is not None and any(abs(p - q['S']) <= 6e-4 for k in (1.0, 100.0) for p in (v / k, 1 - v / k)):
                            labs.append(label_times(f"{c.get('title') or ''} {cat.get('title') or ''}"))
            labs = [l for l in labs if l]
            if not labs: n_none += 1
            elif any(abs(v - q['t'] * UNIT[u]) <= max(0.03 * v, 0.05) for l in labs for v, u in l): n_ok += 1
            else: n_bad += 1
    return {'points_match': n_ok, 'points_differ': n_bad, 'points_no_label': n_none}
for n, x in links.items():
    if x.get('reference_arm_id'): x['time_check'] = time_check(n, x)
json.dump(links, open(os.path.join(R, 'live_link.json'), 'w'), indent=1)
v = list(links.values()); sc = [x for x in v if x.get('reference_arm_id')]
S = {'two_arm_matched': len(v), 'with_count': sum('count' in x for x in v), 'count_unresolved': sum(bool(x.get('count_unresolved')) for x in v),
     'count_from_other_measure': sum('count' in x and x['count']['om_index'] != x['om_index'] for x in v),
     'with_hr': sum('hr' in x for x in v), 'hr_from_other_measure': sum('hr' in x and x['hr']['om_index'] != x['om_index'] for x in v),
     'hr_resolved': len(sc), 'hr_resolved_with_count': sum('count' in x for x in sc),
     'hr_resolved_same_time_frame': sum(x['hr']['same_time_frame'] for x in sc),
     'harvest_count_differs': sum('count' in x and all(a.get('total_events') is not None for a in m_cohort[n]['arms']) and any(a['total_events'] != x['count']['counts'][a['arm_id']] for a in m_cohort[n]['arms']) for n, x in links.items()),
     'harvest_count_stored_and_linked': sum('count' in x and all(a.get('total_events') is not None for a in m_cohort[n]['arms']) for n, x in links.items())}
def vs_harvest(key):
    stored = [(n, x) for n, x in links.items() if key in x and all(a.get('total_events') is not None for a in m_cohort[n]['arms'])]
    return len(stored), sum(any(a['total_events'] != x[key]['counts'][a['arm_id']] for a in m_cohort[n]['arms']) for n, x in stored)
S.update({'v2_with_count': sum('count_v2' in x for x in v), 'v2_count_unresolved': sum(bool(x.get('count_v2_unresolved')) for x in v),
          'v2_from_events_table': sum(x.get('count_v2', {}).get('layout') == 'events_and_censored' for x in v), 'v2_hr_resolved_with_count': sum('count_v2' in x for x in sc),
          'v2_records': sorted(n for n, x in links.items() if 'count_v2' in x), 'v2_scored_records': sorted(n for n, x in links.items() if 'count_v2' in x and x.get('reference_arm_id')),
          'v2_harvest_stored_and_linked': vs_harvest('count_v2')[0], 'v2_harvest_differs': vs_harvest('count_v2')[1]})
cls = collections.Counter(x['endpoint'] if not x['endpoint'].startswith('core:') else 'other' for x in sc)
S.update({'scored_endpoint_classes': dict(cls), 'scored_other_endpoints': cls['other']})
tc = [x['time_check'] for x in sc]
S.update({'time_all_match': sum(t['points_differ'] == 0 and t['points_no_label'] == 0 and t['points_match'] > 0 for t in tc),
          'time_any_differ': sum(t['points_differ'] > 0 for t in tc), 'time_some_unlabelled_none_differ': sum(t['points_differ'] == 0 and t['points_no_label'] != 0 for t in tc)})
def shape(n, x):   # scored curves: does any rise, and do the stored points follow the live rows in row order
    om = api[n]['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][x['om_index']]; rising = False; ordered = True
    for a in m_cohort[n]['arms']:
        S_ = [q['S'] for q in sorted(a['km_points'], key=lambda q: q['t']) if q['t'] > 0]
        rising |= any(y > z + 1e-9 for z, y in zip(S_, S_[1:]))
        live = [num(m.get('value')) for c in om.get('classes', []) for k in c.get('categories', []) for m in k.get('measurements', []) if m.get('groupId') == a['arm_id']]
        live = [v for v in live if v is not None]
        ordered &= any(all(abs(((1 - v / k) if f else v / k) - y) <= 6e-4 for v, y in zip(live[o:], S_)) for o in range(len(live) - len(S_) + 1) for f in (False, True) for k in (1.0, 100.0))
    return rising, ordered
sh = [shape(n, x) for n, x in links.items() if x.get('reference_arm_id')]
S.update({'scored_rising': sum(r for r, _ in sh), 'scored_rows_in_order': sum(o for _, o in sh)})
json.dump(S, open(os.path.join(R, 'live_link_summary.json'), 'w'), indent=1); print(S)
