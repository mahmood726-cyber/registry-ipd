// B5 / P63, review round 2 (independent Codex review of registry-ipd#2).
// The step median must be survfit's PRINTED median (summary(fit)$table["median"]), which survival 3.8.6 computes with
// minmin() inside survival:::survmean: keep S < 0.5 + sqrt(eps) (strict); if the first kept S is within sqrt(eps) of
// 0.5 and the curve later drops below it at all, the median is the midpoint of the two times, else the first time.
// (quantile.survfit uses a different rule, findq, which disagrees on edge cases; the paper compares printed medians.)
// The first fix still differed from minmin:
//   - a later small drop: S = 0.500000014 at 2, 0.500000001 at 4, 0 at 12 -> survfit 3, engine 7 (Codex finding 2);
//   - S exactly 0.5 + sqrt(eps): survfit skips it (strict <) -> 12, engine 7 (Codex finding 1).
// Expected values: R 4.6.0 / survival 3.8.6, minmin() taken from survival:::survmean's body and run on the same
// doubles (%.17g); the live tests recompute them, plus survfit printed medians on 200 random censored samples.
'use strict';
const test = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawnSync } = require('child_process');
const RIPD = require('../src/engine.js');
const _ = RIPD._;

const TOL = Math.sqrt(2.220446049250313e-16);
const NL = String.fromCharCode(10);
const st = (pairs) => pairs.map(([t, S]) => ({ t, S }));
// name, steps, survfit printed median (null = NA)
const CASES = [
  ['later small drop (Codex finding 2)', st([[2, 0.500000014], [4, 0.500000001], [12, 0]]), 3],
  ['S exactly 0.5 + sqrt(eps) (Codex finding 1)', st([[2, 0.5 + TOL], [12, 0]]), 12],
  ['curve ends within tolerance above 0.5', st([[2, 0.75], [5, 0.5 + 1e-9]]), 5],
  ['curve ends on 0.5 with a censored last time', st([[2, 0.75], [5, 0.5], [9, 0.5]]), 5],
  ['exact 0.5 plateau then a drop', st([[3, 0.5], [6, 0.5], [8, 0.25]]), 5.5],
  ['never reaches 0.5', st([[2, 0.8], [4, 0.6]]), null],
  ['clean crossing', st([[2, 0.9], [5, 0.4], [7, 0.1]]), 5],
  ['S = 0.5 + 1.4e-8 then 0 (first-round case)', st([[2, 0.5 + 1.4e-8], [12, 0]]), 7],
];

for (const [name, steps, want] of CASES) {
  test(`step median equals survfit's printed median: ${name} (${want})`, () => {
    assert.strictEqual(_.medianFromKM(steps), want);
  });
}

test('interpolated median keeps its own rule', () => {
  const m = _.medianFromKM(st([[2, 0.9], [5, 0.4]]), { interpolate: true });
  assert.ok(Math.abs(m - (2 + 0.4 / 0.5 * 3)) < 1e-12, 'interpolated ' + m);
});

const RS = process.env.RSCRIPT || 'Rscript';
const probe = spawnSync(RS, ['-e', 'cat(requireNamespace("survival", quietly = TRUE))'], { encoding: 'utf8', timeout: 300000 });
const R_SKIP = probe.status === 0 && /TRUE/.test(probe.stdout || '') ? false : 'Rscript with survival not available';

function runR(lines) {
  const f = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'ripd-minmin-')), 'q.R');
  fs.writeFileSync(f, lines.join(NL) + NL);
  const out = spawnSync(RS, ['--vanilla', f], { encoding: 'utf8', timeout: 900000 });
  return (out.stdout || '') + (out.stderr || '');
}
const g = (v) => v.toPrecision(17);
const PRINT = (label) => `cat("${label}", if (is.na(m)) "NA" else sprintf("%.17g", m), fill = TRUE)`;

test('R comparison: survfit minmin() on the same doubles equals the engine for every case', { skip: R_SKIP }, () => {
  const src = [
    'suppressPackageStartupMessages(library(survival))',
    // minmin is local to survmean: take R's own definition out of the function body; do not re-implement it
    'fnd <- function(e) { if (is.call(e)) { if (identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("minmin"))) return(eval(e[[3]])); for (z in as.list(e)[-1]) { r <- fnd(z); if (!is.null(r)) return(r) } }; NULL }',
    'minmin <- fnd(body(survival:::survmean)); stopifnot(is.function(minmin))',
  ];
  CASES.forEach(([, steps], i) => {
    src.push(`m <- minmin(c(${steps.map(s => g(s.S)).join(', ')}), c(${steps.map(s => g(s.t)).join(', ')}))`);
    src.push(PRINT('case ' + i));
  });
  const out = runR(src);
  const lines = out.split(/\r?\n/).filter(l => /^case /.test(l));
  assert.strictEqual(lines.length, CASES.length, out);
  for (const l of lines) {
    const [, i, v] = l.trim().match(/^case (\d+) (\S+)$/);
    const r = v === 'NA' ? null : Number(v);
    assert.strictEqual(CASES[+i][2], r, `embedded expectation for ${CASES[+i][0]}: R ${v}`);
    assert.strictEqual(_.medianFromKM(CASES[+i][1]), r, `${CASES[+i][0]}: R ${v}`);
  }
});

test('R comparison: survfit printed medians on 200 random censored samples equal medianFromKM(kmFromIPD())', { skip: R_SKIP }, () => {
  let seed = 20261204;
  const rnd = () => ((seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648);
  const sets = [];
  for (let k = 0; k < 200; k++) {
    const n = 4 + Math.floor(rnd() * 30);
    const ipd = [];
    // coarse integer times make ties and exact 0.5 plateaus common
    for (let i = 0; i < n; i++) ipd.push({ time: 1 + Math.floor(rnd() * 8), status: rnd() < 0.7 ? 1 : 0 });
    sets.push(ipd);
  }
  const src = ['suppressPackageStartupMessages(library(survival))'];
  sets.forEach((ipd, k) => {
    src.push(`f <- survfit(Surv(c(${ipd.map(r => r.time).join(',')}), c(${ipd.map(r => r.status).join(',')})) ~ 1)`);
    src.push('m <- unname(summary(f)$table["median"])');
    src.push(PRINT('set ' + k));
  });
  const out = runR(src);
  const lines = out.split(/\r?\n/).filter(l => /^set /.test(l));
  assert.strictEqual(lines.length, sets.length, out.slice(0, 2000));
  let plateaus = 0;
  for (const l of lines) {
    const [, k, v] = l.trim().match(/^set (\d+) (\S+)$/);
    const km = _.kmFromIPD(sets[+k]);
    if (km.some(s => Math.abs(s.S - 0.5) < TOL)) plateaus++;
    assert.strictEqual(_.medianFromKM(km), v === 'NA' ? null : Number(v), `set ${k}: R ${v}`);
  }
  assert.ok(plateaus >= 10, 'the random sets must exercise exact 0.5 plateaus; got ' + plateaus);
});
