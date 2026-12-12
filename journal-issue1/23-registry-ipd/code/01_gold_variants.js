#!/usr/bin/env node
/*
 * Paper 23: re-run of the registry-ipd gold-standard check on TRUE patient-level data, with extra
 * variants that the repository does not report together:
 *   base      K=8 evenly spaced posted timepoints, S rounded to 4 decimals (the repository's setting)
 *   K3..K12   fewer / more posted timepoints (real registry postings are typically 3-4)
 *   K5r2      K=5 and S rounded to 2 decimals (coarse posting)
 *   ev0.9/1.1 the posted total-event count is 10% too low / too high (informed method only)
 *
 * Reads (read-only): a checkout of registry-ipd at commit 19d0426 (env REGISTRY_IPD_DIR; default C:/Projects/registry-ipd)
 * Writes: ../results/gold_variants.json
 * Usage:  node 01_gold_variants.js
 */
const fs = require('fs');
const path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || 'C:/Projects/registry-ipd';
const RIPD = require(path.join(REPO, 'src', 'engine.js'));
const _ = RIPD._;
const { CONFIGS, loadArms, coxHR } = require(path.join(REPO, 'validate', 'goldstandard.js'));

const VARIANTS = [
  { id: 'base', K: 8, dec: 4, evmult: 1 },
  { id: 'K3', K: 3, dec: 4, evmult: 1 },
  { id: 'K4', K: 4, dec: 4, evmult: 1 },
  { id: 'K5', K: 5, dec: 4, evmult: 1 },
  { id: 'K6', K: 6, dec: 4, evmult: 1 },
  { id: 'K12', K: 12, dec: 4, evmult: 1 },
  { id: 'K5r2', K: 5, dec: 2, evmult: 1 },
  { id: 'ev0.9', K: 8, dec: 4, evmult: 0.9 },
  { id: 'ev1.1', K: 8, dec: 4, evmult: 1.1 },
];

function coarse(km, ipd, K, dec, evmult) {
  const tmax = 0.95 * Math.max(...ipd.map(r => r.time));
  const pts = [{ t: 0, S: 1 }];
  for (let i = 1; i <= K; i++) { const t = tmax * i / K; pts.push({ t: +t.toFixed(2), S: +_.evalKM(km, t).toFixed(dec) }); }
  const ev = ipd.filter(r => r.status === 1).length;
  return { km_points: pts, nar_points: [], N: ipd.length, total_events: Math.round(ev * evmult), follow_up_max: +tmax.toFixed(2) };
}

function recon(expT, ctlT, kmE, kmC, trueHR, v, useEvents) {
  const aE = coarse(kmE, expT, v.K, v.dec, v.evmult), aC = coarse(kmC, ctlT, v.K, v.dec, v.evmult);
  const t = { nct_id: 'G', time_unit: 'days', arms: [
    Object.assign({ arm_id: 'exp', label: 'Experimental', role: 'experimental' }, aE),
    Object.assign({ arm_id: 'ctl', label: 'Comparator', role: 'comparator' }, aC)],
    hr: { value: +trueHR.toFixed(4), favors_arm_id: trueHR < 1 ? 'exp' : 'ctl', method: 'Cox(true)' } };
  if (!useEvents) t.arms.forEach(a => { a.total_events = null; });
  const r = RIPD.reconstruct(t, {});
  if (!r.arms) return null;
  const e = r.arms.find(a => a.role === 'experimental'), c = r.arms.find(a => a.role === 'comparator');
  return coxHR(e.ipd, c.ipd).hr;
}

const rows = [];
for (const cfg of CONFIGS) {
  const { expT, ctlT } = loadArms(cfg);
  if (expT.length < 20 || ctlT.length < 20) { rows.push({ ds: cfg.ds, error: 'too few rows' }); continue; }
  const kmE = _.kmFromIPD(expT), kmC = _.kmFromIPD(ctlT);
  const trueHR = coxHR(expT, ctlT).hr;
  const nEv = expT.concat(ctlT).filter(r => r.status === 1).length;
  const base = { ds: cfg.ds, label: cfg.label, n_exp: expT.length, n_ctl: ctlT.length, events: nEv,
    censored_frac: +(1 - nEv / (expT.length + ctlT.length)).toFixed(3), true_HR: +trueHR.toFixed(4), variants: {} };
  for (const v of VARIANTS) {
    let co = null, inf = null;
    try { co = recon(expT, ctlT, kmE, kmC, trueHR, v, false); } catch (e) { co = null; }
    try { inf = recon(expT, ctlT, kmE, kmC, trueHR, v, true); } catch (e) { inf = null; }
    const le = (h) => (h == null || !isFinite(h) || h <= 0) ? null : +Math.abs(Math.log(h) - Math.log(trueHR)).toFixed(5);
    base.variants[v.id] = { curve_only_HR: co == null ? null : +co.toFixed(4), informed_HR: inf == null ? null : +inf.toFixed(4),
      curve_only_logerr: le(co), informed_logerr: le(inf),
      curve_only_dir_ok: co == null ? null : (Math.sign(Math.log(co)) === Math.sign(Math.log(trueHR))),
      informed_dir_ok: inf == null ? null : (Math.sign(Math.log(inf)) === Math.sign(Math.log(trueHR))) };
  }
  rows.push(base);
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'gold_variants.json'),
  JSON.stringify({ engine_commit: '19d0426', variants: VARIANTS, rows }, null, 1));
console.log('wrote gold_variants.json', rows.length, 'datasets');
