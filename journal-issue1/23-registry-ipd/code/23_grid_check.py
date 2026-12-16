"""How the harvested records post the two arms: are the time points shared? Writes results/harvest_grid_check.json."""
import json, gzip, os, collections
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
C = json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8'))
L = json.load(open(os.path.join(R, 'live_link.json'), encoding='utf-8'))
tm = lambda a: [q['t'] for q in (a['km_points'] or [])]
shared = lambda t: all(tm(a) == tm(t['arms'][0]) for a in t['arms'])
two = {n: t for n, t in C.items() if len(t['arms']) == 2}
scored = [n for n, x in L.items() if x.get('reference_arm_id')]
fu = collections.Counter()
for t in C.values():
    for a in t['arms']:
        f, k = a.get('follow_up_max'), tm(a)
        fu['missing' if f is None or not k else 'equals_last_time' if abs(f - k[-1]) < 1e-3 else 'later' if f > k[-1] else 'earlier'] += 1
out = {'records': len(C), 'records_shared_grid': sum(shared(t) for t in C.values()), 'two_arm': len(two), 'two_arm_shared_grid': sum(shared(t) for t in two.values()),
       'scored': len(scored), 'scored_shared_grid': sum(shared(C[n]) for n in scored), 'arm_follow_up_vs_last_time': dict(fu)}
json.dump(out, open(os.path.join(R, 'harvest_grid_check.json'), 'w'), indent=1); print(out)
