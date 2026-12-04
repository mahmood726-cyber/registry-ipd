// Three-engine check of the step-median tolerance fix (B5 / P63) on the online page (index.html, which loads
// src/engine.js) and the offline page (dist/registry-ipd.html, engine inlined by build.js).
//   node test/engines_b5.js <baseUrl> [playwright-core path]
// Needs a static server for the repository root; Firefox and WebKit from PLAYWRIGHT_BROWSERS_PATH.
'use strict';
const [base, pwPath] = process.argv.slice(2);
const { chromium, firefox, webkit } = require(pwPath || 'playwright-core');
// delta -> survfit median, R 4.6.0 / survival 3.8.6 (test/fixtures/b5_median_tolerance.R)
const R_EXPECTED = [[0, 7], [1e-9, 7], [1.4e-8, 7], [1.5e-8, 12], [2e-8, 12], [1e-6, 12], [-1e-9, 7], [-1.4e-8, 7]];
// existing exact-plateau cases from test/p63_fixes.spec.js (time, events, censored) -> survfit median
const PLATEAU = [[[[1, 13, 0], [12, 8, 5]], 6.5], [[[2, 1, 0], [4, 1, 0]], 3], [[[1, 3, 0], [3, 0, 1], [5, 0, 1], [10, 1, 0]], 5.5]];
(async () => {
  let bad = 0;
  for (const [name, bt, opts] of [
    ['chrome', chromium, { executablePath: 'C:/Program Files/Google/Chrome/Application/chrome.exe' }],
    ['firefox', firefox, {}], ['webkit', webkit, {}]]) {
    if (process.env.ENGINES && !process.env.ENGINES.split(',').includes(name)) continue;
    const browser = await bt.launch({ headless: true, timeout: 900000, ...opts });
    const res = { engine: name, version: browser.version(), checks: 0, pass: 0, fails: [] };
    for (const pagePath of ['index.html', 'dist/registry-ipd.html']) {
      const page = await browser.newPage();
      page.setDefaultTimeout(900000); page.setDefaultNavigationTimeout(900000);
      await page.goto(base.replace(/\/+$/, '') + '/' + pagePath);
      await page.waitForFunction(() => window.RIPD && window.RIPD._ && window.RIPD._.medianFromKM);
      const got = await page.evaluate(([cases, plateau]) => ({
        tol: cases.map(([d]) => RIPD._.medianFromKM([{ t: 2, S: 0.5 + d }, { t: 12, S: 0 }])),
        plat: plateau.map(([spec]) => RIPD._.medianFromKM(RIPD._.kmFromIPD(spec.flatMap(([t, d, c]) =>
          [...Array(d).fill({ time: t, status: 1 }), ...Array(c).fill({ time: t, status: 0 })])))) }), [R_EXPECTED, PLATEAU]);
      R_EXPECTED.forEach(([d, want], i) => { res.checks++; if (got.tol[i] === want) res.pass++; else res.fails.push(`${pagePath} delta ${d}: ${got.tol[i]} vs ${want}`); });
      PLATEAU.forEach(([, want], i) => { res.checks++; if (got.plat[i] === want) res.pass++; else res.fails.push(`${pagePath} plateau ${i}: ${got.plat[i]} vs ${want}`); });
      await page.close();
    }
    await browser.close();
    if (res.fails.length) bad++;
    console.log(JSON.stringify(res));
  }
  process.exit(bad ? 1 : 0);
})().catch(e => { console.error(e); process.exit(2); });
