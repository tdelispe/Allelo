// Saves PNG screenshots of the main report figures.
// Usage: node scripts/screenshot_report.js <report.html> <output-dir> [scale] [region]
const { chromium } = require('playwright');
const path = require('path');

const [html, outDir, scaleArg, regionArg] = process.argv.slice(2);
const scale = Number(scaleArg || 2);

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1280, height: 900 }, deviceScaleFactor: scale });
  const errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  await page.goto('file://' + path.resolve(html));
  await page.waitForTimeout(1500);

  await page.locator('header').screenshot({ path: path.join(outDir, 'report_overview.png') });

  const tabs = await page.locator('.tab').evaluateAll(els => els.map(e => e.dataset.target));
  for (const region of tabs) {
    if (regionArg && region !== regionArg) continue;
    await page.click(`.tab[data-target="${region}"]`);
    await page.waitForTimeout(1200);
    for (const name of ['map', 'genotypes', 'imputation', 'accuracy_maf', 'accuracy_pop', 'atlas']) {
      const target = page.locator(`#${region}-${name}`);
      await target.scrollIntoViewIfNeeded();
      await page.waitForTimeout(300);
      await target.screenshot({ path: path.join(outDir, `${region}_${name}.png`) });
    }
  }
  await browser.close();
  if (errors.length) { console.error('Console errors:\n' + errors.join('\n')); process.exit(1); }
  console.log('ok');
})();
