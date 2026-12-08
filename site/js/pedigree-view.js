// Draws a pedigree with standard symbols: squares for males, circles for
// females, filled when affected, a coloured wedge for the posterior risk.
import { s, fit } from './charts.js';

/** Assign each person a generation and an x slot. Pure, so it can be tested. */
export function layoutPedigree(people) {
  const n = people.length;
  const idx = new Map(people.map((p, i) => [p.id, i]));
  const fa = people.map((p) => (p.father === null ? -1 : idx.get(p.father) ?? -1));
  const mo = people.map((p) => (p.mother === null ? -1 : idx.get(p.mother) ?? -1));
  const gen = new Array(n).fill(0);
  // children below parents; founders who married in sit beside their spouse
  for (let pass = 0; pass < 2 * n + 2; pass++) {
    let changed = false;
    for (let i = 0; i < n; i++) {
      if (fa[i] >= 0) {
        const g = Math.max(gen[fa[i]], gen[mo[i]]) + 1;
        if (g > gen[i]) { gen[i] = g; changed = true; }
      }
    }
    for (let i = 0; i < n; i++) {
      if (fa[i] >= 0) {
        for (const p of [fa[i], mo[i]]) {
          if (fa[p] < 0 && gen[p] < gen[i] - 1) { gen[p] = gen[i] - 1; changed = true; }
        }
      }
    }
    if (!changed) break;
  }
  const spouses = Array.from({ length: n }, () => new Set());
  for (let i = 0; i < n; i++) if (fa[i] >= 0) { spouses[fa[i]].add(mo[i]); spouses[mo[i]].add(fa[i]); }
  const maxGen = Math.max(0, ...gen);
  const x = new Array(n).fill(0);
  const rows = [];
  for (let g = 0; g <= maxGen; g++) {
    const members = [];
    for (let i = 0; i < n; i++) if (gen[i] === g) members.push(i);
    const key = (i) => (fa[i] >= 0 ? (x[fa[i]] + x[mo[i]]) / 2 : Infinity);
    // people with parents ordered under them; married-in founders placed next to a spouse
    const withParents = members.filter((i) => fa[i] >= 0).sort((a, b) => key(a) - key(b) || a - b);
    const placed = [];
    const used = new Set();
    const place = (i) => {
      if (used.has(i)) return;
      used.add(i); placed.push(i);
      for (const sp of spouses[i]) if (gen[sp] === g && fa[sp] < 0 && !used.has(sp)) { used.add(sp); placed.push(sp); }
    };
    if (g === 0) {
      for (const i of members) place(i);
    } else {
      for (const i of withParents) place(i);
      for (const i of members) place(i);
    }
    placed.forEach((i, k) => { x[i] = k; });
    // centre children under their parents where the row is short
    rows.push(placed);
  }
  return { gen, x, rows, fa, mo, maxGen };
}

export function pedigreeFigure(people, { label = () => '', shade = () => 0, title = 'Pedigree' } = {}) {
  const L = layoutPedigree(people);
  const widest = Math.max(1, ...L.rows.map((r) => r.length));
  const SP = 92, ROW = 112, PAD = 50, SZ = 28;
  const W = Math.max(320, widest * SP + 2 * PAD), H = (L.maxGen + 1) * ROW + 40;
  const pos = people.map((_, i) => {
    const row = L.rows[L.gen[i]];
    const offset = (widest - row.length) * SP / 2;
    return { cx: PAD + offset + L.x[i] * SP + SP / 2, cy: 34 + L.gen[i] * ROW };
  });
  const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart pedigree', role: 'img', 'aria-label': title });
  const lines = s('g', { class: 'ped-lines' });
  // couples and sibships
  const couples = new Map();
  people.forEach((_, i) => {
    if (L.fa[i] < 0) return;
    const k = `${L.fa[i]}-${L.mo[i]}`;
    if (!couples.has(k)) couples.set(k, { f: L.fa[i], m: L.mo[i], kids: [] });
    couples.get(k).kids.push(i);
  });
  for (const { f, m, kids } of couples.values()) {
    const a = pos[f], b = pos[m];
    const y = Math.max(a.cy, b.cy);
    lines.append(s('path', { d: `M${a.cx},${a.cy}L${a.cx},${y}L${b.cx},${y}L${b.cx},${b.cy}`, class: 'ped-line' }));
    const mx = (a.cx + b.cx) / 2;
    const barY = y + ROW / 2 + 2;
    const xs = kids.map((k) => pos[k].cx);
    lines.append(s('path', { d: `M${mx},${y}V${barY}`, class: 'ped-line' }));
    lines.append(s('path', { d: `M${Math.min(mx, ...xs)},${barY}H${Math.max(mx, ...xs)}`, class: 'ped-line' }));
    for (const k of kids) lines.append(s('path', { d: `M${pos[k].cx},${barY}V${pos[k].cy - SZ / 2}`, class: 'ped-line' }));
  }
  svg.append(lines);
  const nodes = s('g');
  people.forEach((p, i) => {
    const { cx, cy } = pos[i];
    const sh = Math.max(0, Math.min(1, shade(p)));
    const g = s('g', { class: 'ped-node' });
    const clipId = `pc-${i}-${Math.random().toString(36).slice(2, 8)}`;
    const shape = p.sex === 1
      ? (attrs) => s('rect', { x: cx - SZ / 2, y: cy - SZ / 2, width: SZ, height: SZ, rx: 3, ...attrs })
      : (attrs) => s('circle', { cx, cy, r: SZ / 2, ...attrs });
    const clip = s('clipPath', { id: clipId }, shape({}));
    g.append(clip);
    g.append(shape({ class: 'ped-sym' }));
    if (p.status === 2) g.append(shape({ class: 'ped-affected' }));
    else if (sh > 0.0005) {
      const hgt = SZ * sh;
      g.append(s('rect', { x: cx - SZ / 2, y: cy + SZ / 2 - hgt, width: SZ, height: hgt, class: 'ped-risk', 'clip-path': `url(#${clipId})` }));
    }
    if (p.status === 0) g.append(s('text', { x: cx, y: cy + 4, 'text-anchor': 'middle', 'font-size': 12, class: 'ped-q' }, '?'));
    g.append(shape({ class: 'ped-outline' }));
    const name = s('text', { x: cx, y: cy + SZ / 2 + 15, 'text-anchor': 'middle', 'font-size': 12, class: 'ped-name' });
    name.textContent = fit(p.id, SP - 8, 12);
    const val = s('text', { x: cx, y: cy + SZ / 2 + 29, 'text-anchor': 'middle', 'font-size': 10.5, class: 'ped-val' });
    val.textContent = fit(label(p), SP - 6, 10.5);
    g.append(name, val, s('title', {}, `${p.id}: ${label(p)}`));
    nodes.append(g);
  });
  svg.append(nodes);
  const fig = document.createElement('figure');
  fig.className = 'chart-fig';
  fig.dataset.export = 'chart';
  const cap = document.createElement('figcaption');
  const t = document.createElement('span');
  t.className = 'chart-title';
  t.textContent = title;
  const lg = document.createElement('span');
  lg.className = 'legend';
  for (const [name, cls] of [['affected', 'ped-affected'], ['posterior risk (fill height)', 'ped-risk']]) {
    const it = document.createElement('span'); it.className = 'legend-item';
    const sw = document.createElement('i'); sw.className = `swatch ${cls}`;
    it.append(sw, document.createTextNode(name)); lg.append(it);
  }
  cap.append(t, lg);
  const scroller = document.createElement('div');
  scroller.className = 'ped-scroll';
  svg.style.minWidth = `${Math.min(W, 140 + widest * 70)}px`;
  svg.style.maxWidth = `${Math.round(W * 1.35)}px`;
  svg.style.marginInline = 'auto';
  scroller.append(svg);
  fig.append(cap, scroller);
  return fig;
}
