// B5 blocker (P63 open defect; KNOWN_BUGS section 1b "residual unfixed").
// survival::survfit treats a Kaplan-Meier value within sqrt(.Machine$double.eps) (1.49e-8) of 0.5 as exactly 0.5,
// on EITHER side, and then takes the midpoint between that time and the next drop. The engine's step median entered
// a step only when S <= 0.5 + 1e-12, so a value a hair ABOVE 0.5 (S = 0.5 + 1.4e-8) was skipped and the median
// jumped to the next drop: 12 where R gives 7.
// Expected values below were produced by R 4.6.0, survival 3.8.6 with weights giving S(2) = 0.5 + delta and
// S(12) = 0 (test/fixtures/b5_median_tolerance.R); the last test recomputes them live when Rscript is available.
'use strict';
const test = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawnSync } = require('child_process');
const RIPD = require('../src/engine.js');
const _ = RIPD._;

// delta -> survfit median (R 4.6.0, survival 3.8.6)
const R_EXPECTED = [[0, 7], [1e-9, 7], [1.4e-8, 7], [1.5e-8, 12], [2e-8, 12], [1e-6, 12], [-1e-9, 7], [-1.4e-8, 7]];
const steps = (d) => [{ t: 2, S: 0.5 + d }, { t: 12, S: 0 }];

for (const [d, want] of R_EXPECTED) {
  test(`step median with S(2) = 0.5 ${d >= 0 ? '+' : '-'} ${Math.abs(d)} equals survfit (${want})`, () => {
    assert.strictEqual(_.medianFromKM(steps(d)), want);
  });
}

test('interpolated median is unchanged by the tolerance (it is not survfit\'s rule)', () => {
  // S(2) = 0.5 + 1e-9 does not reach 0.5; interpolation between (2, 0.5+1e-9) and (12, 0) crosses 0.5 just after 2
  const m = _.medianFromKM(steps(1e-9), { interpolate: true });
  assert.ok(m > 2 && m < 2 + 1e-6, 'interpolated median ' + m);
});

const probe = spawnSync(process.env.RSCRIPT || 'Rscript', ['-e', 'cat(requireNamespace("survival", quietly = TRUE))'], { encoding: 'utf8', timeout: 300000 });
const R_SKIP = probe.status === 0 && /TRUE/.test(probe.stdout || '') ? false : 'Rscript with survival not available';

test('R comparison: survfit medians recomputed live equal the engine', { skip: R_SKIP }, () => {
  const src = fs.readFileSync(path.join(__dirname, 'fixtures', 'b5_median_tolerance.R'), 'utf8');
  const f = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'ripd-med-')), 'm.R');
  fs.writeFileSync(f, src);
  const out = spawnSync(process.env.RSCRIPT || 'Rscript', ['--vanilla', f], { encoding: 'utf8', timeout: 300000 });
  const lines = (out.stdout || '').trim().split(/\r?\n/).filter(l => /^delta /.test(l));
  assert.strictEqual(lines.length, R_EXPECTED.length, 'R output: ' + out.stdout + out.stderr);
  for (const l of lines) {
    const [, d, m] = l.match(/^delta (\S+) median (\S+)$/);
    assert.strictEqual(_.medianFromKM(steps(Number(d))), Number(m), l);
  }
});
