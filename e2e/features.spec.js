// Platform features: search, presets, shared links, exports, chains, menu, hostile URLs.
import { test, expect } from '@playwright/test';

test('search filters tools and Enter opens the first hit', async ({ page }) => {
  await page.goto('/#/');
  if (await page.locator('#menu-toggle').isVisible()) await page.click('#menu-toggle');
  await page.fill('#search', 'paternity');
  await expect(page.locator('#hub-tools .tool-card')).toHaveCount(1);
  await page.press('#search', 'Enter');
  await expect(page).toHaveURL(/#\/t\/paternity/);
});

test('a shared link restores its inputs', async ({ page }) => {
  await page.goto('/#/t/hwe');
  await expect(page.locator('.results .stats')).toBeVisible();
  await page.fill('#f-Aa', '480');
  await page.fill('#f-AA', '360');
  await page.fill('#f-aa', '160');
  await page.click('button[type=submit]');
  await expect(page.locator('.stat.accent .stat-note')).toHaveText('consistent with HWE');
  const url = page.url();
  await page.goto('/#/');
  await page.goto(url);
  await expect(page.locator('#f-Aa')).toHaveValue('480');
  await expect(page.locator('.stat.accent .stat-note')).toHaveText('consistent with HWE');
});

test('hostile shared state is rejected safely', async ({ page }) => {
  const evil = Buffer.from(JSON.stringify({ AA: '<img src=x onerror=alert(1)>', Aa: 1e308 })).toString('base64url');
  let dialog = false;
  page.on('dialog', (d) => { dialog = true; d.dismiss(); });
  await page.goto(`/#/t/hwe?s=${evil}`);
  await expect(page.locator('.toast')).toContainText('were reset');
  await expect(page.locator('#f-AA')).toHaveValue('57');
  expect(dialog).toBe(false);
  await page.goto('/#/t/carrier?s=%%%garbage');
  await expect(page.locator('.results .stats')).toBeVisible();
  expect(await page.locator('img').count()).toBe(0);
});

test('pedigree text cannot inject markup', async ({ page }) => {
  await page.goto('/#/t/carrier');
  await page.fill('#f-pedigree', 'x<script>alert(1)</script> - - M affected');
  await page.click('button[type=submit]');
  await expect(page.locator('.error-box')).toBeVisible();
  expect(await page.locator('.results script').count()).toBe(0);
});

test('presets run and the chain button carries values to the next tool', async ({ page }) => {
  await page.goto('/#/t/kinship');
  await page.selectOption('#preset', '1');
  await expect(page.locator('.stat.accent .stat-value')).toHaveText('1/8');
  await page.click('.btn.chain');
  await expect(page).toHaveURL(/#\/t\/liability/);
  await expect(page.locator('#f-relative')).toHaveValue('custom');
  await expect(page.locator('#f-phi')).toHaveValue('0.125');
});

test('CSV, JSON and PNG exports download', async ({ page }) => {
  await page.goto('/#/t/lod');
  await expect(page.locator('.results .stats')).toBeVisible();
  for (const [label, ext] of [['CSV', '.csv'], ['JSON', '.json'], ['PNG', '.png']]) {
    const [dl] = await Promise.all([page.waitForEvent('download'), page.getByRole('button', { name: label, exact: true }).click()]);
    expect(dl.suggestedFilename()).toBe(`kinthread-lod${ext}`);
  }
});

test('hub renders the 3D karyotype and switches relationships', async ({ page }) => {
  await page.goto('/#/');
  await expect(page.locator('#hero-3d canvas')).toBeVisible({ timeout: 20000 });
  await page.getByRole('button', { name: 'Sibling' }).click();
  await expect(page.locator('#hero-caption')).toContainText('sibling pair shares');
});

test('the tools menu opens on small screens and navigates', async ({ page }) => {
  await page.goto('/#/');
  const toggle = page.locator('#menu-toggle');
  if (!(await toggle.isVisible())) test.skip();
  await toggle.click();
  await expect(toggle).toHaveAttribute('aria-expanded', 'true');
  await page.locator('#nav-tools a', { hasText: 'Coalescent explorer' }).click();
  await expect(page).toHaveURL(/#\/t\/coalescent/);
  await expect(toggle).toHaveAttribute('aria-expanded', 'false');
});
