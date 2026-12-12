#!/usr/bin/env node
/* Re-score the repository's 20 "high-confidence published HR" rows (realipd/cohort_pubmed_validation.json) with correct arm pairing.
   Writes ../results/published_rescore.json */
const fs = require('fs'); const path = require('path');
const REPO = process.env.REGISTRY_IPD_DIR || 'C:/Projects/registry-ipd';
const RIPD = require(path.join(REPO, 'src', 'engine.js')); const _ = RIPD._;
const coxHR = (a, b) => Math.exp(_.coxLogHR(a.map(r => ({ time: r.time, status: r.status, x: 1 })).concat(b.map(r => ({ time: r.time, status: r.status, x: 0 }))).slice()).beta);
const d = JSON.parse(fs.readFileSync(path.join(REPO, 'realipd', 'cohort_pubmed_validation.json'), 'utf8'));
const out = [];
for (const r of d.rows.filter(x => x.hr_high_confidence)) {
  const t = JSON.parse(fs.readFileSync(path.join(REPO, 'cohort', r.nct + '.json'), 'utf8'));
  const res = RIPD.reconstruct(t); const eF = res.arms.find(a => a.role === 'experimental'), cF = res.arms.find(a => a.role === 'comparator');
  const det = !!(eF && cF); const e = eF || res.arms[1], c = cF || res.arms[0];
  const repoLike = coxHR((res.arms.find(a => a.role === 'experimental') || res.arms[1]).ipd, (res.arms.find(a => a.role === 'comparator') || res.arms[0]).ipd);
  const fixed = det ? coxHR(eF.ipd, cF.ipd) : coxHR(res.arms[1].ipd, res.arms[0].ipd);
  const f = x => Math.exp(Math.abs(Math.log(x) - Math.log(r.published_HR)));
  out.push({ nct: r.nct, pmid: r.pmid, roles: res.arms.map(a => a.role).join('/'), n_arms_reconstructed: res.arms.length, determinable: det, published_HR: r.published_HR,
    repo_recon_HR: r.recon_HR, repo_like_recomputed: +repoLike.toFixed(3), fixed_recon_HR: +fixed.toFixed(3), fold_repo: +f(repoLike).toFixed(3), fold_fixed: +f(fixed).toFixed(3), fold_null: +f(1).toFixed(3) });
}
fs.writeFileSync(path.join(__dirname, '..', 'results', 'published_rescore.json'), JSON.stringify(out, null, 1));
for (const o of out) console.log(o.nct, o.roles, o.determinable, o.published_HR, o.repo_recon_HR, o.fixed_recon_HR);
