#!/usr/bin/env node
/* Does passing the TRUE hr in the trial object (as the repository gold-standard script does) change the reconstruction?
   Compares curve-only and informed reconstructed HR with hr = true value versus hr = null, K = 8. Writes ../results/hr_leak_check.json */
const fs = require('fs'); const path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || path.resolve(__dirname, '../../../../registry-ipd');
const RIPD = require(path.join(REPO, 'src', 'engine.js')); const _ = RIPD._;
const { CONFIGS, loadArms, coxHR } = require(path.join(REPO, 'validate', 'goldstandard.js'));
const out = []; let maxd = 0, nd = 0;
for (const cfg of CONFIGS) {
  const { expT, ctlT } = loadArms(cfg); if (expT.length < 20 || ctlT.length < 20) continue;
  const kmE = _.kmFromIPD(expT), kmC = _.kmFromIPD(ctlT); const trueHR = coxHR(expT, ctlT).hr;
  const coarse = (km, ipd) => { const tmax = 0.95 * Math.max(...ipd.map(r => r.time)); const pts = [{ t: 0, S: 1 }];
    for (let i = 1; i <= 8; i++) { const t = tmax * i / 8; pts.push({ t: +t.toFixed(2), S: +_.evalKM(km, t).toFixed(4) }); }
    return { km_points: pts, nar_points: [], N: ipd.length, total_events: ipd.filter(r => r.status === 1).length, follow_up_max: +tmax.toFixed(2) }; };
  const mk = (hr, ev) => { const t = { nct_id: 'G', time_unit: 'days', arms: [
    Object.assign({ arm_id: 'exp', label: 'Experimental', role: 'experimental' }, coarse(kmE, expT)),
    Object.assign({ arm_id: 'ctl', label: 'Comparator', role: 'comparator' }, coarse(kmC, ctlT))], hr };
    if (!ev) t.arms.forEach(a => { a.total_events = null; }); return t; };
  const hrOf = (t) => { const r = RIPD.reconstruct(t, {}); const e = r.arms.find(a => a.role === 'experimental'), c = r.arms.find(a => a.role === 'comparator'); return coxHR(e.ipd, c.ipd).hr; };
  const hrObj = { value: +trueHR.toFixed(4), favors_arm_id: trueHR < 1 ? 'exp' : 'ctl', method: 'Cox(true)' };
  for (const ev of [false, true]) {
    const a = hrOf(mk(hrObj, ev)), b = hrOf(mk(null, ev)); const d = Math.abs(a - b);
    out.push({ ds: cfg.ds, events_posted: ev, hr_with_true_hr: +a.toFixed(5), hr_with_null: +b.toFixed(5), abs_diff: d }); if (d > 1e-9) nd++; maxd = Math.max(maxd, d);
  }
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'hr_leak_check.json'), JSON.stringify({ n_compared: out.length, n_differing: nd, max_abs_diff: maxd, rows: out }, null, 1));
console.log('compared', out.length, 'differing', nd, 'max', maxd);
