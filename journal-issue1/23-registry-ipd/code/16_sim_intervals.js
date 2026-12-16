#!/usr/bin/env node
/* Paper 23, post hoc: interval coverage and width per simulation cell with the event count loosely used (default) and pinned (pinEvents),
 * same generator and seeds as 06_simulation.js, 100 replicates per cell, K = 8, M = 100. */
const fs = require('fs'); const path = require('path');
const RIPD = require('./engine_snapshot_f91657d.js'); const _ = RIPD._;
function mulberry32(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
const lnmed = Math.log(2);
function simArm(rng, n, shape, scenario, treated) {
  const lam0 = lnmed / Math.pow(24, shape);      // H0(t) = lam0 t^shape
  const out = [];
  for (let i = 0; i < n; i++) {
    const u = -Math.log(1 - rng());
    let T;
    if (!treated) T = Math.pow(u / lam0, 1 / shape);
    else if (scenario === 'PH') T = Math.pow(u / (lam0 * 0.65), 1 / shape);
    else { // delayed: HR 1 before 6 months, 0.55 after
      const H6 = lam0 * Math.pow(6, shape);
      T = u <= H6 ? Math.pow(u / lam0, 1 / shape) : Math.pow((H6 + (u - H6) / 0.55) / lam0, 1 / shape);
    }
    out.push(T);
  }
  return out;
}
function observe(rng, T, dropRate) {
  return T.map(t => { const c = dropRate > 0 ? -Math.log(1 - rng()) / dropRate : Infinity; const cen = Math.min(36, c);
    return t <= cen ? { time: Math.max(t, 1e-3), status: 1 } : { time: cen, status: 0 }; });
}
const coxHR = (a, b) => _.coxLogHR(a.map(r => ({ time: r.time, status: r.status, x: 1 })).concat(b.map(r => ({ time: r.time, status: r.status, x: 0 }))));
function coarse(ipd, K) { const km = _.kmFromIPD(ipd), tmax = 0.95 * Math.max(...ipd.map(r => r.time)); const pts = [{ t: 0, S: 1 }];
  for (let i = 1; i <= K; i++) { const t = tmax * i / K; pts.push({ t: +t.toFixed(3), S: +_.evalKM(km, t).toFixed(4) }); }
  return { km_points: pts, nar_points: [], N: ipd.length, total_events: ipd.filter(r => r.status === 1).length, follow_up_max: +tmax.toFixed(3) }; }
function mkTrial(e, c, K, useEv) { const t = { nct_id: 'SIM', time_unit: 'months', arms: [Object.assign({ arm_id: 'exp', label: 'E', role: 'experimental' }, coarse(e, K)), Object.assign({ arm_id: 'ctl', label: 'C', role: 'comparator' }, coarse(c, K))], hr: null };
  if (!useEv) t.arms.forEach(a => { a.total_events = null; }); return t; }
const cells = []; let cellId = 0;
for (const shape of [1.0, 1.5]) for (const scen of ['PH', 'nonPH']) for (const drop of [0, 0.02, 0.06]) cells.push({ id: cellId++, shape, scen, drop });
const MODES = [['co', false, false], ['inf_default', true, false], ['inf_pinned', true, true]];
const REPS = 100, out = [];
for (const cell of cells) {
  const acc = {}; MODES.forEach(m => acc[m[0]] = { n: 0, covered: 0, width: [] });
  for (let rep = 0; rep < REPS; rep++) {
    const rng = mulberry32(1000 * (cell.id + 1) + rep);
    const e = observe(rng, simArm(rng, 150, cell.shape, cell.scen, true), cell.drop), c = observe(rng, simArm(rng, 150, cell.shape, cell.scen, false), cell.drop);
    const trueHR = Math.exp(coxHR(e, c).beta);
    for (const [name, ev, pin] of MODES) {
      const h = RIPD.reconstructEnsemble(mkTrial(e, c, 8, ev), { M: 100, pinEvents: pin }).ensemble.hr;
      const a = acc[name]; a.n++; a.covered += (trueHR >= h.lo && trueHR <= h.hi) ? 1 : 0; a.width.push(h.hi / h.lo);
    }
  }
  for (const [name] of MODES) { const a = acc[name]; a.width.sort((x, y) => x - y); const p = a.covered / a.n;
    out.push({ cell, mode: name, n: a.n, covered: a.covered, coverage: p, mc_se: Math.sqrt(p * (1 - p) / a.n), median_width: (a.width[49] + a.width[50]) / 2 }); }
  console.log('cell', cell.id, 'done');
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'sim_intervals.json'), JSON.stringify(out, null, 1));
