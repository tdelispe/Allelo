// Saves one PNG per section of a personal report: introduction, each topic panel and the evidence wheel.
// Usage: node scripts/screenshot_client_report.js <client_report.html> <output-dir> [scale]
const { chromium } = require('playwright');
const path = require('path');

const [html, outDir, scaleArg] = process.argv.slice(2);

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1100, height: 900 }, deviceScaleFactor: Number(scaleArg || 1.5) });
  await page.goto('file://' + path.resolve(html));
  await page.waitForTimeout(1500);
  const boxes = await page.evaluate(() => {
    const top = el => el.getBoundingClientRect().top + window.scrollY;
    const bottom = el => el.getBoundingClientRect().bottom + window.scrollY;
    const panels = [...document.querySelectorAll('.panel')];
    const solid = [...document.querySelectorAll('h2')].find(h => /How solid/.test(h.textContent));
    const note = document.querySelector('.note');
    const out = [{ name: 'intro', y0: 0, y1: top(panels[0]) - 8 }];
    panels.forEach((p, i) => out.push({ name: 'panel' + (i + 1), y0: top(p), y1: bottom(p) }));
    out.push({ name: 'evidence', y0: top(solid) - 8, y1: bottom(note) + 16 });
    return out;
  });
  for (const b of boxes) {
    await page.screenshot({ path: path.join(outDir, `client_${b.name}.png`), fullPage: true,
      clip: { x: 0, y: b.y0, width: 1100, height: b.y1 - b.y0 } });
  }
  await browser.close();
  console.log(boxes.map(b => b.name).join(' '));
})();
