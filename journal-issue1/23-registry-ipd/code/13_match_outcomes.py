"""Match each harvested curve to the live outcome measure that reproduces it; screen the harvested event counts;
apply the reference-arm rule to records with a hazard ratio on that same outcome. Post hoc.
Writes ../results/live_match.json and ../results/event_count_screen.json.

Reference-arm rule, two-arm curves only:
 an outcome group is comparator-like if its title matches placebo|control|standard of care|usual care|observation,
 or its best-matching registered arm group (word overlap) is PLACEBO/ACTIVE/SHAM_COMPARATOR or NO_INTERVENTION.
 The pair is resolved only if exactly one of the two groups is comparator-like. The hazard ratio is taken as
 other arm versus that arm unless an analysis text states the direction (results/direction_overrides.json)."""
import json, gzip, os, re, collections
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
api = json.load(gzip.open(os.path.join(R, 'ctgov_api.json.gz'), 'rt', encoding='utf-8'))
cohort = json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8'))

def num(x):
    try: return float(str(x).replace(',', ''))
    except (TypeError, ValueError): return None

def om_values(om):
    v = collections.defaultdict(list)
    for c in om.get('classes', []):
        for cat in c.get('categories', []):
            for m in cat.get('measurements', []):
                x = num(m.get('value'))
                if x is not None: v[m.get('groupId')].append(x)
    return v

def reproduces(arms, om):
    vals = om_values(om)
    for flip in (False, True):
        for scale in (1.0, 100.0):
            ok = True
            for a in arms:
                pool = [((1 - x / scale) if flip else x / scale) for x in vals.get(a['arm_id'], [])]
                if not pool or any(min(abs(p - q['S']) for p in pool) > 6e-4 for q in a['km_points'] if q['t'] > 0):
                    ok = False; break
            if ok: return True
    return False

COMP = re.compile(r'placebo|control|standard of care|standard care|usual care|observation', re.I)
CTYPES = {'PLACEBO_COMPARATOR', 'ACTIVE_COMPARATOR', 'SHAM_COMPARATOR', 'NO_INTERVENTION'}
words = lambda s: set(re.findall(r'[a-z0-9]+', (s or '').lower())) - {'plus', 'and', 'arm', 'group', 'mg', 'the', 'of'}

def comparator_like(title, armgroups):
    if COMP.search(title or ''): return True
    best, score = None, 0
    for g in armgroups:
        a, b = words(title), words(g.get('label'))
        s = len(a & b) / len(a | b) if (a | b) else 0
        if s > score: best, score = g, s
    return bool(best and best.get('type') in CTYPES)

ov_path = os.path.join(R, 'direction_overrides.json')
overrides = json.load(open(ov_path, encoding='utf-8')) if os.path.exists(ov_path) else {}
match, screen = {}, []
for nct, t in cohort.items():
    st = api['studies'].get(nct, {})
    oms = st.get('resultsSection', {}).get('outcomeMeasuresModule', {}).get('outcomeMeasures', [])
    arms = t['arms']
    usable = all(a.get('km_points') for a in arms)
    hits = [i for i, om in enumerate(oms) if usable and reproduces(arms, om)]
    rec = {'n_arms': len(arms), 'matched': bool(hits), 'n_matching_outcomes': len(hits)}
    if hits:
        hits.sort(key=lambda i: 0 if oms[i].get('type') == 'PRIMARY' else 1)
        om = oms[hits[0]]
        rec.update({'om_index': hits[0], 'om_title': om.get('title'), 'param': om.get('paramType'), 'unit': om.get('unitOfMeasure')})
        # an event count belongs to this outcome only if the same measure has a row labelled as a count of events
        rec['event_count_row_in_outcome'] = any(
            re.search(r'number of (participants with )?events|events? count|number of deaths|\bdeaths\b', f"{c.get('title','')} {cat.get('title','')}", re.I)
            for c in om.get('classes', []) for cat in c.get('categories', []))
        if len(arms) == 2:
            ids = [a['arm_id'] for a in arms]
            hrs = [a for a in om.get('analyses', []) if re.search(r'hazard ratio|\bHR\b', a.get('paramType', '') or '', re.I)
                   and num(a.get('paramValue')) and set(a.get('groupIds', [])) == set(ids)]
            rec['n_hr_analyses'] = len(hrs)
            if hrs:
                h = hrs[0]
                gt = {g['id']: g.get('title') for g in om.get('groups', [])}
                ag = st.get('protocolSection', {}).get('armsInterventionsModule', {}).get('armGroups', [])
                flags = [comparator_like(gt.get(i), ag) for i in ids]
                ref, rule = (ids[flags.index(True)], 'arm_type_or_title') if flags.count(True) == 1 else (None, 'unresolved')
                if nct in overrides: ref, rule = overrides[nct]['reference_arm_id'], 'analysis_text'
                two_sided95 = str(h.get('ciPctValue', '')).startswith('95') and h.get('ciNumSides') != 'ONE_SIDED'
                rec.update({'group_titles': [gt.get(i) for i in ids], 'arm_ids': ids, 'reference_arm_id': ref, 'rule': rule,
                            'hr': num(h['paramValue']), 'ci': [num(h.get('ciLowerLimit')), num(h.get('ciUpperLimit'))] if two_sided95 else None,
                            'analysis_text': ' | '.join(str(h.get(k)) for k in ('groupDescription', 'paramType', 'statisticalComment', 'estimateComment', 'nonInferiorityComment') if h.get(k))})
    match[nct] = rec
    # screen of the harvested event counts (all arms carry one)
    if all(a.get('total_events') is not None for a in arms) and usable:
        bad = []
        for a in arms:
            p = next((q for q in a['km_points'] if q['t'] > 0), None)
            implied = a['N'] * (1 - p['S'])
            bad.append(a['total_events'] < 0.5 * implied or a['total_events'] > a['N'])
        flow = st.get('resultsSection', {}).get('participantFlowModule', {})
        reasons = collections.defaultdict(set)
        for per in flow.get('periods', []):
            for dw in per.get('dropWithdraws', []):
                for x in dw.get('reasons', []):
                    reasons[dw.get('type', '')].add(x.get('numSubjects'))
        screen.append({'nct': nct, 'fails_screen': any(bad), 'matched_outcome': rec['matched'],
                       'count_row_in_outcome': rec.get('event_count_row_in_outcome', False)})
json.dump({'fetched': api['fetched'], 'records': match}, open(os.path.join(R, 'live_match.json'), 'w'), indent=1)
scored = [m for m in match.values() if m.get('reference_arm_id')]
def rises(t):
    for a in t['arms']:
        S = [q['S'] for q in sorted(a.get('km_points') or [], key=lambda q: q['t'])]
        if any(y > x + 1e-9 for x, y in zip(S, S[1:])): return True
    return False
up = [n for n, t in cohort.items() if rises(t)]
def cnt_unit(nct):
    m = match[nct]
    if not m['matched']: return False
    return str(m.get('param')).startswith('COUNT')
def in_order(nct):
    # stricter check for scored records: each arm's curve is the live rows in row order (value or 1 - value, proportion or percent)
    m, t = match[nct], cohort[nct]
    om = api['studies'][nct]['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][m['om_index']]
    v = om_values(om)
    for a in t['arms']:
        S = [q['S'] for q in a['km_points'] if q['t'] > 0]
        live = v[a['arm_id']]
        if not any(all(abs(((1 - x / k) if f else x / k) - y) <= 6e-4 for x, y in zip(live[o:], S)) for o in range(len(live) - len(S) + 1) for f in (False, True) for k in (1.0, 100.0)):
            return False
    return True
big = [n for n, t in cohort.items() if any(y > x + 0.01 for a in t['arms'] for S in [[q['S'] for q in sorted(a.get('km_points') or [], key=lambda q: q['t'])]] for x, y in zip(S, S[1:]))]
summ = {'records_rising_count_or_unmatched': sum((n in up) or cnt_unit(n) or not match[n]['matched'] for n in cohort),
        'records_rising_by_over_0.01': len(big), 'records_with_rising_curve': len(up), 'rising_among_matched': sum(match[n]['matched'] for n in up),
        'unmatched': sum(not m['matched'] for m in match.values()),
        'matched_to_count_measure': sum(cnt_unit(n) for n in match),
        'resolved_all_rows_in_order': sum(in_order(n) for n, m in match.items() if m.get('reference_arm_id')),
        'resolved_rising': sum(n in up for n, m in match.items() if m.get('reference_arm_id')),
        'records': len(cohort), 'matched_outcome': sum(m['matched'] for m in match.values()),
        'records_with_count_all_arms': len(screen), 'counts_failing_screen': sum(s['fails_screen'] for s in screen),
        'counts_with_event_row_in_same_outcome': sum(s['count_row_in_outcome'] for s in screen),
        'matched_records_with_event_row': sum(bool(m.get('event_count_row_in_outcome')) for m in match.values()),
        'two_arm': sum(m['n_arms'] == 2 for m in match.values()),
        'two_arm_matched': sum(m['n_arms'] == 2 and m['matched'] for m in match.values()),
        'two_arm_same_outcome_hr': sum('hr' in m for m in match.values()),
        'resolved': len(scored), 'resolved_by_text': sum(m['rule'] == 'analysis_text' for m in scored)}
json.dump(summ, open(os.path.join(R, 'event_count_screen.json'), 'w'), indent=1)
print(summ)
