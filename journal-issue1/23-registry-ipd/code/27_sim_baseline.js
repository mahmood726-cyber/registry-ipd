#!/usr/bin/env node
/* Paper 23, post hoc (23 Dec 2026): (a) the no-reconstruction two-line baseline inside the simulation and (b) a second and third arm size.
 * Same generator and seeds as 06_simulation.js (n = 150 reproduces its curve-only results, checked in 28_sim_baseline_summary.py); n = 50 and 400 are new.
 * For each replicate and K = 4, 8 posted points per arm (grid up to 0.95 x that arm's own last observed time, as in 06_simulation.js):
 * reconstruction without the event count (signed log error vs the realised Cox HR) and the two-line calculation log S_e / log S_c at the last time
 * posted in both arms (step value), signed log error. 100 replicates per cell. Writes ../results/sim_baseline.json */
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
const stepS = (pts, t) => { let s = 1; for (const p of pts) { if (p.t <= t + 1e-9) s = p.S; else break; } return s; };
const out = [];
for (const n of [50, 150, 400]) for (const cell of cells) {
  const rows = [];
  for (let rep = 0; rep < 100; rep++) {
    const rng = mulberry32(1000 * (cell.id + 1) + rep);
    const e = observe(rng, simArm(rng, n, cell.shape, cell.scen, true), cell.drop), c = observe(rng, simArm(rng, n, cell.shape, cell.scen, false), cell.drop);
    const trueLog = coxHR(e, c).beta; const row = { rep };
    for (const K of [4, 8]) {
      const t = mkTrial(e, c, K, false);
      try { const r = RIPD.reconstruct(t, {}); const ea = r.arms.find(a => a.role === 'experimental'), ca = r.arms.find(a => a.role === 'comparator');
        row['K' + K + '_rec'] = coxHR(ea.ipd, ca.ipd).beta - trueLog; } catch (x) { row['K' + K + '_rec'] = null; }
      const pe = t.arms[0].km_points, pc = t.arms[1].km_points, ts = Math.min(pe[pe.length - 1].t, pc[pc.length - 1].t), Se = stepS(pe, ts), Sc = stepS(pc, ts);
      row['K' + K + '_two'] = Se > 0 && Se < 1 && Sc > 0 && Sc < 1 ? Math.log(Math.log(Se) / Math.log(Sc)) - trueLog : null;
      row['K' + K + '_true_log'] = trueLog;
    }
    rows.push(row);
  }
  out.push({ n, cell, rows }); console.log('n', n, 'cell', cell.id, 'done');
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'sim_baseline.json'), JSON.stringify(out));
