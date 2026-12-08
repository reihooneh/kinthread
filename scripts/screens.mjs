// Takes the README screenshots (run with the local server up).
import { chromium } from 'playwright';
const base = process.env.BASE || 'http://localhost:4173';
const out = process.argv[2] || 'docs';
const shots = [
  ['hub', '/#/', 1440, 900, true],
  ['carrier', '/#/t/carrier', 1440, 1100, false],
  ['sharedcm', '/#/t/sharedcm', 1440, 1300, false],
  ['threepoint', '/#/t/threepoint', 1440, 1000, false],
  ['phone-paternity', '/#/t/paternity', 390, 844, false],
];
const browser = await chromium.launch();
for (const [name, path, w, h] of shots) {
  const page = await browser.newPage({ viewport: { width: w, height: h }, deviceScaleFactor: 2 });
  await page.goto(base + path);
  await page.waitForSelector(path === '/#/' ? '#hero-3d canvas' : '.results .stats', { timeout: 30000 });
  await page.waitForTimeout(1800);
  await page.screenshot({ path: `${out}/${name}.png` });
  await page.close();
}
await browser.close();
