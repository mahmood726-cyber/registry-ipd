/* Paper 23: does the simulation's posted grid differ between arms? Same generator and seeds as 06_simulation.js. */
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
const top = x => Math.max(...x.map(r => r.time));
const out = { datasets: 0, arms_end_differently: 0, max_abs_end_difference_months: 0 };
let id = 0;
for (const shape of [1.0, 1.5]) for (const scen of ['PH', 'nonPH']) for (const drop of [0, 0.02, 0.06]) { for (let rep = 0; rep < 100; rep++) {
  const rng = mulberry32(1000 * (id + 1) + rep);
  const e = observe(rng, simArm(rng, 150, shape, scen, true), drop), c = observe(rng, simArm(rng, 150, shape, scen, false), drop);
  const d = Math.abs(top(e) - top(c)); out.datasets++; if (d > 1e-9) out.arms_end_differently++; out.max_abs_end_difference_months = Math.max(out.max_abs_end_difference_months, d);
} id++; }
fs.writeFileSync(path.join(__dirname, '..', 'results', 'sim_grid_check.json'), JSON.stringify(out, null, 1)); console.log(JSON.stringify(out));
