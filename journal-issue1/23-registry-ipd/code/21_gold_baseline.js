#!/usr/bin/env node
/*
 * Paper 23, post hoc: the no-reconstruction baseline on TRUE patient-level data. For each dataset and number of posted
 * time points K, log S(experimental) / log S(comparator) at the last time posted in both arms, from exactly the posted
 * points that 01_gold_variants.js hands to the engine (grid.js; S rounded to 4 decimals).
 * Needs a registry-ipd checkout (env REGISTRY_IPD_DIR) for the datasets, and ../results/gold_variants.json and
 * gold_summary.json (run 01 and 02 first). Writes ../results/gold_baseline.json
 */
const fs = require('fs'), path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || path.resolve(__dirname, '../../../../registry-ipd');
const _ = require('./engine_snapshot_f91657d.js')._;
const { CONFIGS, loadArms, coxHR } = require(path.join(REPO, 'validate', 'goldstandard.js'));
const GRID = require('./grid.js');
const R = path.join(__dirname, '..', 'results');
const gold = JSON.parse(fs.readFileSync(path.join(R, 'gold_variants' + GRID.suffix + '.json'), 'utf8'));
const dup = JSON.parse(fs.readFileSync(path.join(R, 'gold_summary.json'), 'utf8')).duplicate_removed;
const KS = { K3: 3, K4: 4, K6: 6, base: 8, K12: 12 };
function posted(km, ipd, other, K) {
  const tmax = GRID.horizon(ipd, other), pts = [];
  for (let i = 1; i <= K; i++) { const t = tmax * i / K; pts.push({ t: +t.toFixed(2), S: +_.evalKM(km, t).toFixed(4) }); }
  return pts;
}
const at = (pts, t) => { let s = 1; for (const p of pts) { if (p.t <= t + 1e-9) s = p.S; else break; } return s; };
const rows = [];
for (const cfg of CONFIGS) {
  const g = gold.rows.find(r => r.ds === cfg.ds);
  if (!g || g.error || cfg.ds in dup || g.n_exp < 100 || g.n_ctl < 100) continue;
  const { expT, ctlT } = loadArms(cfg);
  const trueHR = coxHR(expT, ctlT).hr;
  if (Math.abs(trueHR - g.true_HR) > 1e-3) throw new Error('data differ from gold_variants: ' + cfg.ds);
  const kmE = _.kmFromIPD(expT), kmC = _.kmFromIPD(ctlT), row = { ds: cfg.ds, true_HR: +trueHR.toFixed(4), variants: {} };
  for (const [id, K] of Object.entries(KS)) {
    const e = posted(kmE, expT, ctlT, K), c = posted(kmC, ctlT, expT, K);
    const t = Math.min(e[e.length - 1].t, c[c.length - 1].t), Se = at(e, t), Sc = at(c, t);
    const hr = Se > 0 && Se < 1 && Sc > 0 && Sc < 1 ? Math.log(Se) / Math.log(Sc) : null;
    const rec = g.variants[id].curve_only_logerr;
    row.variants[id] = hr == null ? { HR: null } : { HR: +hr.toFixed(4), logerr: +Math.abs(Math.log(hr) - Math.log(trueHR)).toFixed(5),
      reversed: Math.sign(Math.log(hr)) !== Math.sign(Math.log(trueHR)), recon_logerr: rec };
  }
  rows.push(row);
}
const median = a => { const s = [...a].sort((x, y) => x - y), n = s.length; return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2; };
const summary = {};
for (const id of Object.keys(KS)) {
  const v = rows.map(r => r.variants[id]).filter(x => x.HR != null);
  summary[id] = { n: v.length, median_fold: +median(v.map(x => Math.exp(x.logerr))).toFixed(3), within20: v.filter(x => Math.exp(x.logerr) < 1.2).length,
    reversed: v.filter(x => x.reversed).length, recon_closer: v.filter(x => x.recon_logerr < x.logerr).length, ratio_closer: v.filter(x => x.logerr < x.recon_logerr).length };
}
fs.writeFileSync(path.join(R, 'gold_baseline' + GRID.suffix + '.json'), JSON.stringify({ grid: GRID.MODE, datasets: rows.length, summary, rows }, null, 1));
console.log(rows.length, JSON.stringify(summary));
