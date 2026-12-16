#!/usr/bin/env node
/* Diagnostic for the default interval with an event count (post hoc; the engine file is not changed).
 * In reconstructEnsemble each ARM of each imputation independently takes either a draw near the supplied count or a draw
 * from [0.55*E0, E0], E0 being the curve-only event count. For every simulation cell of 16_sim_intervals.js this records
 * (1) true events / E0 and (2) the default interval width when one choice is made per imputation for both arms
 * (patched copy of the engine held in memory). Writes ../results/sim_mechanism.json */
const fs = require('fs'); const path = require('path'); const Module = require('module');
const file = path.join(__dirname, 'engine_snapshot_f91657d.js');
const RIPD = require(file); const _ = RIPD._;
let src = fs.readFileSync(file, 'utf8').replace(/\r\n/g, '\n');
const rep1 = (a, b) => { if (src.split(a).length !== 2) throw new Error('patch point not unique: ' + a); src = src.replace(a, b); };
rep1('const t2 = JSON.parse(JSON.stringify(trial));\n      for (const a of t2.arms) {', 'const t2 = JSON.parse(JSON.stringify(trial)); const pick = rng();\n      for (const a of t2.arms) {');
rep1('e = rng() < 0.5 ? Math.max', 'e = pick < 0.5 ? Math.max');
const m = new Module(file); m.filename = file; m.paths = module.paths; m._compile(src, file); const SHARED = m.exports;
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
const out = [];
for (const cell of cells) {
  const ratio = [], width = []; let covered = 0;
  for (let rep = 0; rep < 100; rep++) {
    const rng = mulberry32(1000 * (cell.id + 1) + rep);
    const e = observe(rng, simArm(rng, 150, cell.shape, cell.scen, true), cell.drop), c = observe(rng, simArm(rng, 150, cell.shape, cell.scen, false), cell.drop);
    const trueHR = Math.exp(coxHR(e, c).beta);
    const t = mkTrial(e, c, 8, true);
    const r0 = RIPD.reconstruct(t, { ignoreTotalEvents: true });
    for (const a of r0.arms) ratio.push(t.arms.find(x => x.arm_id === a.arm_id).total_events / a.ipd.filter(x => x.status === 1).length);
    const h = SHARED.reconstructEnsemble(mkTrial(e, c, 8, true), { M: 100 }).ensemble.hr;
    covered += (trueHR >= h.lo && trueHR <= h.hi) ? 1 : 0; width.push(h.hi / h.lo);
  }
  width.sort((x, y) => x - y);
  out.push({ cell, events_over_curve_only: ratio.reduce((a, b) => a + b, 0) / ratio.length, share_below_055: ratio.filter(x => x < 0.55).length / ratio.length,
    shared_choice_covered: covered, shared_choice_median_width: (width[49] + width[50]) / 2 });
  console.log('cell', cell.id, 'done');
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'sim_mechanism.json'), JSON.stringify(out, null, 1));
