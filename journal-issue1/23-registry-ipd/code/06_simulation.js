#!/usr/bin/env node
/*
 * Paper 23: simulated validation with KNOWN individual-level truth, generated independently of the repository's own benchmarks.
 * Two-arm trials, n = 150 per arm. Event times Weibull (shape 1.0 or 1.5; control median 24 months), treatment hazard ratio 0.65
 * (PH) or a delayed effect (hazard ratio 1 before month 6, 0.55 after; "nonPH"). Administrative censoring at 36 months plus
 * independent exponential dropout (rate per month 0, 0.02, 0.06 => low / medium / high censoring).
 * Registry-style input: K evenly spaced posted survival values (to 4 dp) to 0.95 x last observed time, N, and optionally the true total events.
 * Truth for HR = Cox HR of the simulated individual data (realised, as in the repository's gold-standard design).
 * Part A: point estimates (reconstruct), 100 replicates per cell. Part B: multiple-imputation interval coverage (reconstructEnsemble, M = 100), 40 replicates per cell, K = 8.
 * Seeds fixed (mulberry32). Writes ../results/simulation.json
 */
const fs = require('fs'); const path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || path.resolve(__dirname, '../../../../registry-ipd');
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
const res = { design: { n_per_arm: 150, shapes: [1, 1.5], scenarios: ['PH', 'nonPH'], dropout_rates: [0, 0.02, 0.06], K: [4, 8], repsA: 100, repsB: 40, M: 100 }, A: [], B: [] };
for (const cell of cells) {
  const rows = [];
  for (let rep = 0; rep < 100; rep++) {
    const rng = mulberry32(1000 * (cell.id + 1) + rep);
    const e = observe(rng, simArm(rng, 150, cell.shape, cell.scen, true), cell.drop), c = observe(rng, simArm(rng, 150, cell.shape, cell.scen, false), cell.drop);
    const cox = coxHR(e, c); const trueLog = cox.beta; const cens = 1 - (e.concat(c).filter(r => r.status).length / 300);
    const row = { rep, trueHR: Math.exp(trueLog), cens };
    for (const K of [4, 8]) for (const ev of [false, true]) {
      try { const r = RIPD.reconstruct(mkTrial(e, c, K, ev), {}); const ea = r.arms.find(a => a.role === 'experimental'), ca = r.arms.find(a => a.role === 'comparator');
        row[`K${K}_${ev ? 'inf' : 'co'}`] = coxHR(ea.ipd, ca.ipd).beta - trueLog; } catch (x) { row[`K${K}_${ev ? 'inf' : 'co'}`] = null; }
    }
    rows.push(row);
  }
  res.A.push({ cell, rows });
  // Part B: interval coverage, K=8
  const rowsB = [];
  for (let rep = 0; rep < 40; rep++) {
    const rng = mulberry32(1000 * (cell.id + 1) + rep);
    const e = observe(rng, simArm(rng, 150, cell.shape, cell.scen, true), cell.drop), c = observe(rng, simArm(rng, 150, cell.shape, cell.scen, false), cell.drop);
    const trueHR = Math.exp(coxHR(e, c).beta); const o = { rep, trueHR };
    for (const ev of [false, true]) { try { const en = RIPD.reconstructEnsemble(mkTrial(e, c, 8, ev), { M: 100 }); const h = en.ensemble.hr; o[ev ? 'inf' : 'co'] = { lo: h.lo, hi: h.hi, est: h.est, covered: trueHR >= h.lo && trueHR <= h.hi }; } catch (x) { o[ev ? 'inf' : 'co'] = null; } }
    rowsB.push(o);
  }
  res.B.push({ cell, rows: rowsB });
  console.log('cell', cell.id, 'done');
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'simulation.json'), JSON.stringify(res));
