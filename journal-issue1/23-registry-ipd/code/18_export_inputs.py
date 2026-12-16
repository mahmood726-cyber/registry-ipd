"""Export every field the analysis reads from the harvested records (which are not in the public software repository)
to ../results/harvested_inputs_full.json.gz, so that 13 and 14 run from the deposited files alone.
Run once, by someone who holds the harvest (REGISTRY_IPD_DIR/cohort). Order of records is preserved."""
import json, gzip, glob, os
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
REPO = os.environ.get('REGISTRY_IPD_DIR') or os.path.join(H, '..', '..', '..', '..', 'registry-ipd')
out = {}
for f in sorted(glob.glob(os.path.join(REPO, 'cohort', '*.json'))):
    t = json.load(open(f, encoding='utf-8'))
    if isinstance(t, dict) and t.get('nct_id') and isinstance(t.get('arms'), list):
        out[t['nct_id']] = {'nct_id': t['nct_id'], 'time_unit': t.get('time_unit'),
                            'arms': [{k: a.get(k) for k in ('arm_id', 'label', 'role', 'N', 'total_events', 'follow_up_max', 'km_points', 'nar_points', 'median')} for a in t['arms']]}
json.dump(out, gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'wt', encoding='utf-8'))
print(len(out), 'records')
