// Layout and safety checks for the hub, the docs pages and every tool page at
// phone, tablet and desktop widths.
import { test, expect } from '@playwright/test';
import { TOOLS } from '../site/js/tools/index.js';

const PAGES = [
  { name: 'hub', path: '/#/' },
  { name: 'methods', path: '/#/methods' },
  { name: 'workflows', path: '/#/workflows' },
  { name: 'about', path: '/#/about' },
  ...TOOLS.map((t) => ({ name: t.id, path: `/#/t/${t.id}`, tool: true })),
];

async function audit(page) {
  return page.evaluate(() => {
    const vw = document.documentElement.clientWidth;
    const out = { hscroll: document.documentElement.scrollWidth > vw + 1, overlaps: [], svgText: [] };
    const visible = (el) => {
      const cs = getComputedStyle(el);
      if (cs.visibility === 'hidden' || cs.display === 'none' || Number(cs.opacity) === 0) return false;
      const r = el.getBoundingClientRect();
      return r.width > 0.5 && r.height > 0.5;
    };
    // elements carrying their own text, plus controls
    const items = [];
    for (const el of document.querySelectorAll('body *:not(svg *):not(script):not(style)')) {
      if (el.closest('svg') || el.closest('.sidebar') && document.body.classList.contains('nav-open') === false && getComputedStyle(el.closest('.sidebar')).visibility === 'hidden') continue;
      if (!visible(el)) continue;
      const isControl = /^(INPUT|SELECT|TEXTAREA|BUTTON)$/.test(el.tagName);
      const ownText = [...el.childNodes].some((n) => n.nodeType === 3 && n.textContent.trim());
      if (!isControl && !ownText) continue;
      // clip to scroll containers: skip parts hidden by overflow
      let r = el.getBoundingClientRect();
      let clipped = false;
      for (let p = el.parentElement; p; p = p.parentElement) {
        const cs = getComputedStyle(p);
        if (/(auto|scroll|hidden)/.test(cs.overflowX + cs.overflowY)) {
          const pr = p.getBoundingClientRect();
          const l = Math.max(r.left, pr.left), t = Math.max(r.top, pr.top), rr = Math.min(r.right, pr.right), b = Math.min(r.bottom, pr.bottom);
          if (rr - l < 1 || b - t < 1) { clipped = true; break; }
          r = { left: l, top: t, right: rr, bottom: b };
        }
      }
      if (clipped) continue;
      items.push({ el, r });
    }
    for (let i = 0; i < items.length; i++) {
      for (let j = i + 1; j < items.length; j++) {
        const a = items[i], b = items[j];
        if (a.el.contains(b.el) || b.el.contains(a.el)) continue;
        const w = Math.min(a.r.right, b.r.right) - Math.max(a.r.left, b.r.left);
        const hgt = Math.min(a.r.bottom, b.r.bottom) - Math.max(a.r.top, b.r.top);
        if (w > 2 && hgt > 2) {
          const d = (e) => `${e.tagName.toLowerCase()}.${String(e.className).split(' ')[0]}:${(e.textContent || e.value || '').trim().slice(0, 24)}`;
          out.overlaps.push(`${d(a.el)} × ${d(b.el)}`);
          if (out.overlaps.length > 8) break;
        }
      }
    }
    for (const svg of document.querySelectorAll('svg.chart')) {
      if (!visible(svg)) continue;
      const sr = svg.getBoundingClientRect();
      for (const t of svg.querySelectorAll('text')) {
        const r = t.getBoundingClientRect();
        if (r.width === 0) continue;
        if (r.left < sr.left - 1 || r.right > sr.right + 1 || r.top < sr.top - 1 || r.bottom > sr.bottom + 1) out.svgText.push(t.textContent.slice(0, 30));
      }
    }
    return out;
  });
}

for (const pg of PAGES) {
  test(`${pg.name}: no overlap, no sideways scroll, SVG text inside, CSP, no errors, no external requests`, async ({ page, baseURL }) => {
    const errors = [];
    const external = [];
    page.on('console', (m) => { if (m.type() === 'error') errors.push(m.text()); });
    page.on('pageerror', (e) => errors.push(String(e)));
    page.on('request', (r) => { if (!r.url().startsWith(baseURL) && !r.url().startsWith('data:') && !r.url().startsWith('blob:')) external.push(r.url()); });
    await page.goto(pg.path);
    if (pg.tool) {
      await expect(page.locator('.results .stats').first()).toBeVisible({ timeout: 30000 });
      await expect(page.locator('.steps li').first()).toBeVisible();
    } else {
      await expect(page.locator('main h1').first()).toBeVisible();
    }
    await page.waitForTimeout(300);
    const csp = await page.locator('meta[http-equiv="Content-Security-Policy"]').getAttribute('content');
    expect(csp).toContain("default-src 'none'");
    expect(csp).toContain("script-src 'self'");
    expect(csp).not.toContain('unsafe-inline');
    const a = await audit(page);
    expect(a.hscroll, 'sideways scroll').toBe(false);
    expect(a.overlaps, 'overlapping text or controls').toEqual([]);
    expect(a.svgText, 'SVG text outside its chart').toEqual([]);
    expect(errors, 'console errors').toEqual([]);
    expect(external, 'external requests').toEqual([]);
  });
}
