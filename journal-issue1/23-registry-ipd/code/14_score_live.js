#!/usr/bin/env node
/* Paper 23, post hoc: reconstruction against the hazard ratio posted for the same ENDPOINT, two-arm records with
 * a resolved reference arm (results/live_link.json, rule in results/endpoint_link_rule.txt). Curve-only for all;
 * additionally with the linked posted event counts where both arms have one (rule versions 1 and 2). The harvested counts are never used.
 * Writes ../results/live_scores.json */
'use strict';
const fs = require('fs'); const path = require('path');
const RIPD = require('./engine_snapshot_f91657d.js'); const _ = RIPD._;
const R = path.join(__dirname, '..', 'results');
const COHORT = JSON.parse(require('zlib').gunzipSync(fs.readFileSync(path.join(R, 'harvested_inputs_full.json.gz'))).toString('utf8'));
const M = JSON.parse(fs.readFileSync(path.join(R, 'live_link.json'), 'utf8'));
const coxHR = (a, b) => Math.exp(_.coxLogHR(a.map(r => ({ time: r.time, status: r.status, x: 1 })).concat(b.map(r => ({ time: r.time, status: r.status, x: 0 })))).beta);
const stepS = (pts, t) => { let s = 1; for (const p of pts) { if (p.t <= t + 1e-9) s = p.S; else break; } return s; };
const rows = [];
for (const [nct, m] of Object.entries(M)) {
  if (!m.reference_arm_id) continue;
  const t = JSON.parse(JSON.stringify(COHORT[nct]));
  const harvestedCount = t.arms.every(a => a.total_events != null);
  t.arms.forEach(a => { a.total_events = null; }); t.hr = null;
  const r = RIPD.reconstruct(t);
  if (r.tier !== 'A') continue;
  const ref = r.arms.find(a => a.arm_id === m.reference_arm_id), oth = r.arms.find(a => a.arm_id !== m.reference_arm_id);
  const tr = t.arms.find(a => a.arm_id === ref.arm_id), to = t.arms.find(a => a.arm_id === oth.arm_id);
  const tstar = Math.min(tr.km_points[tr.km_points.length - 1].t, to.km_points[to.km_points.length - 1].t);
  const So = stepS(to.km_points, tstar), Sr = stepS(tr.km_points, tstar);
  const cum = So > 0 && So < 1 && Sr > 0 && Sr < 1 ? Math.log(So) / Math.log(Sr) : null;
  const est = { recon: coxHR(oth.ipd, ref.ipd), cumhaz: cum, null: 1 };
  const hr = m.hr.hr;
  const ci = m.hr.ci && m.hr.ci[0] > 0 && m.hr.ci[1] > m.hr.ci[0] ? m.hr.ci : null;
  for (const [key, name] of [['count', 'counted'], ['count_v2', 'counted_v2']]) {   // with the posted counts, rule versions 1 and 2
    if (!m[key]) continue;
    const t2 = JSON.parse(JSON.stringify(COHORT[nct])); t2.arms.forEach(a => { a.total_events = m[key].counts[a.arm_id]; }); t2.hr = null;
    const r2 = RIPD.reconstruct(t2);
    if (r2.tier === 'A') est[name] = coxHR(r2.arms.find(a => a.arm_id !== m.reference_arm_id).ipd, r2.arms.find(a => a.arm_id === m.reference_arm_id).ipd);
  }
  const row = { nct, outcome: m.curve_title, hr_outcome: m.hr.title, same_measure: m.hr.om_index === m.om_index, same_time_frame: m.hr.same_time_frame, time_labels_agree: m.time_check.points_differ === 0, posted_counts: m.count ? m.count.counts : null, posted_counts_v2: m.count_v2 ? m.count_v2.counts : null, rule: m.rule, K_min: Math.min(tr.km_points.length, to.km_points.length), n: tr.N + to.N, harvested_count_ignored: harvestedCount, registry_HR: hr, registry_CI95: ci };
  for (const [k, v] of Object.entries(est)) {
    row[k + '_HR'] = v == null ? null : +v.toFixed(4);
    row['fold_' + k] = v == null ? null : +Math.exp(Math.abs(Math.log(v / hr))).toFixed(4);
    row['in_CI_' + k] = v == null || !ci ? null : v >= ci[0] && v <= ci[1];
  }
  rows.push(row);
}
fs.writeFileSync(path.join(R, 'live_scores.json'), JSON.stringify(rows, null, 1));
console.log('scored', rows.length);
