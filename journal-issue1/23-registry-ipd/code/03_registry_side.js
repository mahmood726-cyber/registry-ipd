#!/usr/bin/env node
/*
 * Paper 23: registry-side checks on the REAL AACT-derived trial files saved in the repository (cohort/*.json,
 * harvested earlier from the 2026-06-01 AACT snapshot; the snapshot itself is not on this PC).
 *  (a) descriptive census of the harvested files (tier, arms, posted timepoints, posted event counts)
 *  (b) re-score the validation-grade set against the registry-posted HR (as the repository's gallery_expanded.js does)
 *      and add two trivial baselines that need no reconstruction:
 *         null      : predict HR = 1
 *         cumhaz    : ratio of -ln S at the last common posted timepoint (experimental / comparator)
 * Writes ../results/registry_side.json
 */
const fs = require('fs'); const path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || 'C:/Projects/registry-ipd';
const RIPD = require(path.join(REPO, 'src', 'engine.js')); const _ = RIPD._;
const COHORT = path.join(REPO, 'cohort'); const RD = path.join(REPO, 'realipd');
const load = f => JSON.parse(fs.readFileSync(path.join(RD, f), 'utf8'));
const cen = load('census_full_aact.json'); const vg = cen.validation_grade_ncts_broad;
let bf = {}; try { bf = load('validation_hr_backfill.json').hr || {}; } catch (e) {}
const coxHR = (a, b) => Math.exp(_.coxLogHR(a.map(r => ({ time: r.time, status: r.status, x: 1 })).concat(b.map(r => ({ time: r.time, status: r.status, x: 0 }))).slice()).beta);

// (a) census
const files = fs.readdirSync(COHORT).filter(f => f.endsWith('.json'));
const cs = { files: files.length, tiers: {}, armsDist: {}, minK: {}, all_arms_total_events_posted: 0, any_arm_total_events_posted: 0, errors: 0, hr_posted: 0, badge: {} };
const trials = {};
for (const f of files) {
  let t; try { t = JSON.parse(fs.readFileSync(path.join(COHORT, f), 'utf8')); } catch (e) { cs.errors++; continue; }
  if (Array.isArray(t) || !Array.isArray(t.arms) || !t.nct_id) { cs.nonTrial = (cs.nonTrial || 0) + 1; continue; }
  trials[t.nct_id || f.replace('.json', '')] = t;
  cs.armsDist[t.arms.length] = (cs.armsDist[t.arms.length] || 0) + 1;
  const k = Math.min(...t.arms.map(a => (a.km_points || []).length)); cs.minK[k] = (cs.minK[k] || 0) + 1;
  const evs = t.arms.map(a => a.total_events);
  if (evs.every(e => e != null)) cs.all_arms_total_events_posted++; if (evs.some(e => e != null)) cs.any_arm_total_events_posted++;
  if (t.hr && t.hr.value != null) cs.hr_posted++;
  let r; try { r = RIPD.reconstruct(t); } catch (e) { cs.tiers.error = (cs.tiers.error || 0) + 1; continue; }
  cs.tiers[r.tier] = (cs.tiers[r.tier] || 0) + 1; const b = r.audit && r.audit.badge; cs.badge[b] = (cs.badge[b] || 0) + 1;
}

// (b) scoring
const stepS = (pts, t) => { let s = 1; for (const p of pts) { if (p.t <= t + 1e-9) s = p.S; else break; } return s; };
const rows = [];
for (const nct of vg) {
  const t = trials[nct]; if (!t) continue;
  let r; try { r = RIPD.reconstruct(t); } catch (e) { continue; }
  if (r.tier !== 'A' || !r.arms || r.arms.length !== 2) continue;
  let regHR = null, lo = null, hi = null, source = 'curve';
  if (t.hr && t.hr.value != null) { regHR = t.hr.value; lo = t.hr.ci_low; hi = t.hr.ci_high; }
  else if (bf[nct] && bf[nct].value != null) { const b = bf[nct]; regHR = b.value; lo = b.ci_low; hi = b.ci_high; source = b.from_sibling_outcome ? 'sibling' : 'curve'; }
  if (regHR == null) continue;
  // Role resolution. The repository's gallery scripts use find(experimental)||arms[1] and find(comparator)||arms[0];
  // when BOTH arms carry the role 'experimental' both lookups return arms[0], so the "HR" is arm 0 against itself (= 1 exactly).
  const eF = r.arms.find(a => a.role === 'experimental'), cF = r.arms.find(a => a.role === 'comparator');
  const determinable = !!(eF && cF);
  const e = eF || r.arms[1], c = cF || r.arms[0];
  const reproRepo = coxHR(e.ipd, c.ipd);                       // what the repository script computes
  const fixedE = determinable ? eF : r.arms[1], fixedC = determinable ? cF : r.arms[0];
  const recon = determinable ? reproRepo : coxHR(r.arms[1].ipd, r.arms[0].ipd);   // undetermined: arms[1] vs arms[0] (the engine's own default)
  const selfPair = (e === c);
  const ea = t.arms.find(a => a.arm_id === fixedE.arm_id) || t.arms[1], ca = t.arms.find(a => a.arm_id === fixedC.arm_id) || t.arms[0];
  const tstar = Math.min(ea.km_points[ea.km_points.length - 1].t, ca.km_points[ca.km_points.length - 1].t);
  const Se = stepS(ea.km_points, tstar), Sc = stepS(ca.km_points, tstar);
  const cum = (Se > 0 && Se < 1 && Sc > 0 && Sc < 1) ? Math.log(Se) / Math.log(Sc) : null;
  const hasCI = Number.isFinite(lo) && Number.isFinite(hi) && lo > 0 && hi > lo;
  const fold = (x) => x == null ? null : Math.exp(Math.abs(Math.log(x) - Math.log(regHR)));
  const se = hasCI ? (Math.log(hi) - Math.log(lo)) / (2 * 1.96) : null;
  rows.push({ nct, source, determinable, repo_pairing_self_comparison: selfPair, repo_recon_HR: +reproRepo.toFixed(4), roles: r.arms.map(a=>a.role).join('/'), events_posted: (ea.total_events != null && ca.total_events != null), K_min: Math.min(ea.km_points.length, ca.km_points.length),
    registry_HR: regHR, registry_CI: hasCI ? [lo, hi] : null, recon_HR: +recon.toFixed(4), cumhaz_HR: cum == null ? null : +cum.toFixed(4),
    fold_recon: +fold(recon).toFixed(4), fold_cumhaz: cum == null ? null : +fold(cum).toFixed(4), fold_null: +fold(1).toFixed(4),
    in_CI_recon: hasCI ? (recon >= lo && recon <= hi) : null, in_CI_cumhaz: hasCI && cum != null ? (cum >= lo && cum <= hi) : null,
    in_CI_null: hasCI ? (1 >= lo && 1 <= hi) : null, ci_width_fold: hasCI ? +(hi / lo).toFixed(3) : null,
    abs_z_recon: se ? +(Math.abs(Math.log(recon) - Math.log(regHR)) / se).toFixed(3) : null });
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'registry_side.json'), JSON.stringify({ engine_commit: '19d0426', census: cs, validation_grade_ncts: vg.length, scored_rows: rows.length, rows }, null, 1));
console.log(JSON.stringify(cs), 'scored', rows.length);
