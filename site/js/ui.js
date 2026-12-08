// DOM building blocks shared by every page. Text always goes in via
// textContent, never innerHTML, so user input cannot become markup.
import * as charts from './charts.js';
import { pedigreeFigure } from './pedigree-view.js';

export function h(tag, attrs = {}, ...kids) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === undefined || v === null || v === false) continue;
    if (k === 'class') el.className = v;
    else if (k === 'text') el.textContent = v;
    else if (k.startsWith('on') && typeof v === 'function') el.addEventListener(k.slice(2), v);
    else if (k === 'dataset') Object.assign(el.dataset, v);
    else el.setAttribute(k, v === true ? '' : String(v));
  }
  for (const k of kids.flat()) {
    if (k === null || k === undefined || k === false) continue;
    el.append(k instanceof Node ? k : document.createTextNode(String(k)));
  }
  return el;
}

export function stats(tiles) {
  return h('div', { class: 'stats' }, tiles.map((t) =>
    h('div', { class: `stat ${t.tone || ''}` },
      h('span', { class: 'stat-label', text: t.label }),
      h('span', { class: 'stat-value', text: t.value }),
      t.note ? h('span', { class: 'stat-note', text: t.note }) : null)));
}

export function table({ caption, columns, rows }) {
  return h('div', { class: 'table-wrap' },
    h('table', {},
      caption ? h('caption', { text: caption }) : null,
      h('thead', {}, h('tr', {}, columns.map((c) => h('th', { scope: 'col', text: c })))),
      h('tbody', {}, rows.map((r) => h('tr', {}, r.map((c, i) => (i === 0 ? h('th', { scope: 'row', text: String(c ?? '') }) : h('td', { text: String(c ?? '') }))))))));
}

let chromLengths = null;
export function setChromosomeLengths(l) { chromLengths = l; }

export const kit = {
  h, stats, table, charts,
  pedigree: (people, opts) => pedigreeFigure(people, opts),
  karyotype: (segments, title) => (chromLengths ? charts.karyotype(segments, title, chromLengths) : null),
};

// ---- export helpers ----
function download(name, blob) {
  const url = URL.createObjectURL(blob);
  const a = h('a', { href: url, download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

function csvCell(v) {
  let s = typeof v === 'number' ? (Number.isFinite(v) ? String(v) : '') : String(v ?? '');
  if (/^[=+\-@\t\r]/.test(s) && typeof v !== 'number') s = `'${s}`;  // neutralise spreadsheet formulas
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}

export function exportCSV(name, { columns, rows }) {
  const text = [columns, ...rows].map((r) => r.map(csvCell).join(',')).join('\n');
  download(`${name}.csv`, new Blob([text], { type: 'text/csv' }));
}

export function exportJSON(name, data) {
  download(`${name}.json`, new Blob([JSON.stringify(data, (k, v) => (typeof v === 'number' && !Number.isFinite(v) ? String(v) : v), 2)], { type: 'application/json' }));
}

const STYLE_PROPS = ['fill', 'stroke', 'stroke-width', 'stroke-dasharray', 'opacity', 'fill-opacity', 'stroke-opacity', 'font-family', 'font-weight'];
export async function exportPNG(name, svg) {
  const clone = svg.cloneNode(true);
  const src = svg.querySelectorAll('*'), dst = clone.querySelectorAll('*');
  src.forEach((el, i) => {
    const cs = getComputedStyle(el);
    for (const p of STYLE_PROPS) dst[i].setAttribute(p, cs.getPropertyValue(p));
  });
  const vb = svg.viewBox.baseVal;
  const scale = 2;
  clone.setAttribute('width', vb.width);
  clone.setAttribute('height', vb.height);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  const bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
  bg.setAttribute('width', '100%'); bg.setAttribute('height', '100%');
  bg.setAttribute('fill', getComputedStyle(document.body).backgroundColor);
  clone.insertBefore(bg, clone.firstChild);
  const blob = new Blob([new XMLSerializer().serializeToString(clone)], { type: 'image/svg+xml' });
  const url = URL.createObjectURL(blob);
  try {
    const img = new Image();
    await new Promise((ok, fail) => { img.onload = ok; img.onerror = fail; img.src = url; });
    const c = document.createElement('canvas');
    c.width = vb.width * scale; c.height = vb.height * scale;
    const ctx = c.getContext('2d');
    ctx.scale(scale, scale);
    ctx.drawImage(img, 0, 0);
    const png = await new Promise((ok) => c.toBlob(ok, 'image/png'));
    if (png) download(`${name}.png`, png);
  } finally {
    URL.revokeObjectURL(url);
  }
}

export function toast(msg) {
  const t = h('div', { class: 'toast', role: 'status', text: msg });
  document.body.append(t);
  setTimeout(() => t.remove(), 2600);
}
