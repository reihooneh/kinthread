// Hand-rolled SVG charts. Colours come from CSS classes (so dark mode works);
// export inlines the computed styles. Every text element is laid out inside the
// viewBox with truncation, so nothing spills out of a chart.

const NS = 'http://www.w3.org/2000/svg';
const CHAR_W = 0.58;  // average glyph width as a fraction of font size

export function s(tag, attrs = {}, ...kids) {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) el.setAttribute(k, String(v));
  for (const k of kids.flat()) if (k !== null && k !== undefined) el.append(k);
  return el;
}

export function fit(text, maxPx, size = 11) {
  const str = String(text);
  const max = Math.max(1, Math.floor(maxPx / (size * CHAR_W)));
  return str.length <= max ? str : `${str.slice(0, Math.max(1, max - 1))}…`;
}

function txt(x, y, str, { size = 11, anchor = 'middle', cls = 'ch-label', rotate = null, maxPx = 200, title = null } = {}) {
  const t = s('text', { x, y, 'font-size': size, 'text-anchor': anchor, class: cls, transform: rotate !== null ? `rotate(${rotate} ${x} ${y})` : null });
  t.textContent = fit(str, maxPx, size);
  if (title && t.textContent !== String(str)) t.append(s('title', {}, String(str)));
  return t;
}

function niceTicks(lo, hi, count = 5) {
  if (!(hi > lo)) { hi = lo + 1; }
  const span = hi - lo, raw = span / count, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((st) => span / st <= count) || 10 * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Number(v.toPrecision(12)));
  return out;
}

function frame(W, H, label) {
  return s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'chart', role: 'img', 'aria-label': label, preserveAspectRatio: 'xMidYMid meet' });
}

function figure(svg, title, legend = []) {
  const fig = document.createElement('figure');
  fig.className = 'chart-fig';
  const cap = document.createElement('figcaption');
  const h = document.createElement('span');
  h.className = 'chart-title';
  h.textContent = title;
  cap.append(h);
  if (legend.length) {
    const lg = document.createElement('span');
    lg.className = 'legend';
    for (const [name, cls] of legend) {
      const item = document.createElement('span');
      item.className = 'legend-item';
      const sw = document.createElement('i');
      sw.className = `swatch ${cls}`;
      item.append(sw, document.createTextNode(name));
      lg.append(item);
    }
    cap.append(lg);
  }
  fig.append(cap, svg);
  fig.dataset.export = 'chart';
  return fig;
}

function yAxis(g, { l, t, w, h, lo, hi, fmt, label }) {
  const ticks = niceTicks(lo, hi, 5);
  const y = (v) => t + h - ((v - lo) / (hi - lo || 1)) * h;
  for (const v of ticks) {
    if (v < lo - 1e-12 || v > hi + 1e-12) continue;
    g.append(s('line', { x1: l, x2: l + w, y1: y(v), y2: y(v), class: 'ch-grid' }));
    g.append(txt(l - 6, y(v) + 4, fmt(v), { anchor: 'end', maxPx: l - 10 }));
  }
  if (label) g.append(txt(12, t + h / 2, label, { rotate: -90, cls: 'ch-axis', maxPx: h }));
  return y;
}

/** Vertical bars, optionally with a comparison series and highlighted bars. */
export function bars({ title, labels, values, compare = null, compareLabel = 'compare', highlight = null, xLabel = '', yLabel = '', yFormat = (v) => String(v), signed = false, rotate = false }) {
  const W = 640, H = rotate ? 320 : 280;
  const l = 58, r = 14, t = 14, b = rotate ? 92 : 46;
  const w = W - l - r, h = H - t - b;
  const all = values.concat(compare || []).filter(Number.isFinite);
  let lo = signed ? Math.min(0, ...all) : 0;
  let hi = Math.max(...all, signed ? 0 : 1e-12);
  if (hi === lo) hi = lo + 1;
  hi += (hi - lo) * 0.06;
  const svg = frame(W, H, title);
  const g = s('g');
  const y = yAxis(g, { l, t, w, h, lo, hi, fmt: yFormat, label: yLabel });
  const n = values.length, band = w / Math.max(1, n);
  const bw = Math.max(1, band * (compare ? 0.38 : 0.7));
  values.forEach((v, i) => {
    const x0 = l + i * band + (band - (compare ? 2 * bw : bw)) / 2;
    const y0 = y(Math.max(0, v)), y1 = y(Math.min(0, v));
    const rect = s('rect', { x: x0, y: Math.min(y0, y1), width: bw, height: Math.max(0.5, Math.abs(y1 - y0)), class: highlight && highlight(i) ? 'ch-bar hi' : 'ch-bar', rx: Math.min(3, bw / 3) });
    rect.append(s('title', {}, `${labels[i]}: ${yFormat(v)}`));
    g.append(rect);
    if (compare && Number.isFinite(compare[i])) {
      const c = compare[i], cy0 = y(Math.max(0, c)), cy1 = y(Math.min(0, c));
      g.append(s('rect', { x: x0 + bw, y: Math.min(cy0, cy1), width: bw, height: Math.max(0.5, Math.abs(cy1 - cy0)), class: 'ch-bar alt', rx: Math.min(3, bw / 3) }));
    }
  });
  if (signed) g.append(s('line', { x1: l, x2: l + w, y1: y(0), y2: y(0), class: 'ch-axisline' }));
  // x labels: thin out when crowded
  const every = Math.max(1, Math.ceil(n / (rotate ? 24 : Math.floor(w / 46))));
  labels.forEach((lab, i) => {
    if (i % every) return;
    const cx = l + i * band + band / 2;
    if (rotate) g.append(txt(cx + 3, t + h + 12, lab, { anchor: 'end', rotate: -50, maxPx: b - 14, title: true }));
    else g.append(txt(cx, t + h + 16, lab, { maxPx: band * every - 4, title: true }));
  });
  if (xLabel && !rotate) g.append(txt(l + w / 2, H - 8, xLabel, { cls: 'ch-axis', maxPx: w }));
  svg.append(g);
  return figure(svg, title, compare ? [['expected', 'ch-bar'], [compareLabel, 'ch-bar alt']] : []);
}

/** Line chart with optional markers and a horizontal reference line. */
export function line({ title, series, markers = [], baseline = null, xLabel = '', yLabel = '', xFormat = (v) => String(v), yFormat = (v) => String(v), yMin = null, yMax = null }) {
  const W = 640, H = 280, l = 58, r = 18, t = 16, b = 46, w = W - l - r, h = H - t - b;
  const xs = series.flatMap((se) => se.points.map((p) => p[0]));
  const ys = series.flatMap((se) => se.points.map((p) => p[1])).concat(markers.map((m) => m.y), baseline ? [baseline.y] : []).filter(Number.isFinite);
  const x0 = Math.min(...xs), x1 = Math.max(...xs);
  let lo = yMin ?? Math.min(...ys), hi = yMax ?? Math.max(...ys);
  if (yMin === null && lo > 0 && lo < hi * 0.3) lo = 0;
  if (hi === lo) hi = lo + 1;
  if (yMax === null) hi += (hi - lo) * 0.08;
  const svg = frame(W, H, title);
  const g = s('g');
  const y = yAxis(g, { l, t, w, h, lo, hi, fmt: yFormat, label: yLabel });
  const x = (v) => l + ((v - x0) / (x1 - x0 || 1)) * w;
  for (const v of niceTicks(x0, x1, 6)) {
    if (v < x0 - 1e-9 || v > x1 + 1e-9) continue;
    g.append(s('line', { x1: x(v), x2: x(v), y1: t + h, y2: t + h + 4, class: 'ch-axisline' }));
    g.append(txt(Math.min(Math.max(x(v), l + 14), l + w - 14), t + h + 17, xFormat(v), { maxPx: 70 }));
  }
  if (baseline && baseline.y >= lo && baseline.y <= hi) {
    g.append(s('line', { x1: l, x2: l + w, y1: y(baseline.y), y2: y(baseline.y), class: 'ch-ref' }));
    g.append(txt(l + w - 4, y(baseline.y) - 5, baseline.label, { anchor: 'end', cls: 'ch-reflabel', maxPx: 140 }));
  }
  series.forEach((se, i) => {
    const d = se.points.filter((p) => Number.isFinite(p[1])).map((p, k) => `${k ? 'L' : 'M'}${x(p[0]).toFixed(1)},${y(Math.min(hi, Math.max(lo, p[1]))).toFixed(1)}`).join('');
    g.append(s('path', { d, class: se.faint ? `ch-line faint c${i % 6}` : 'ch-line' }));
  });
  for (const m of markers) {
    if (!Number.isFinite(m.x) || !Number.isFinite(m.y)) continue;
    const mx = x(m.x), my = y(Math.min(hi, Math.max(lo, m.y)));
    g.append(s('circle', { cx: mx, cy: my, r: 5, class: 'ch-marker' }));
    const right = mx < l + w - 90;
    g.append(txt(right ? mx + 9 : mx - 9, Math.max(t + 12, my - 8), m.label, { anchor: right ? 'start' : 'end', cls: 'ch-markerlabel', maxPx: 90 }));
  }
  if (xLabel) g.append(txt(l + w / 2, H - 8, xLabel, { cls: 'ch-axis', maxPx: w }));
  svg.append(g);
  return figure(svg, title);
}

/** Symmetric matrix as a heat map. */
export function heatmap({ title, labels, matrix, format = (v) => String(v) }) {
  const n = labels.length;
  const showText = n <= 12, showLabels = n <= 32;
  const lab = showLabels ? 70 : 8;
  const cell = Math.max(6, Math.min(44, Math.floor((560 - lab) / n)));
  const W = lab + n * cell + 10, H = lab + n * cell + 10;
  const svg = frame(W, H, title);
  const g = s('g');
  const max = Math.max(1e-12, ...matrix.flat());
  for (let i = 0; i < n; i++) {
    if (showLabels) {
      g.append(txt(lab - 5, lab + i * cell + cell / 2 + 4, labels[i], { anchor: 'end', size: 10, maxPx: lab - 8, title: true }));
      g.append(txt(lab + i * cell + cell / 2 + 3, lab - 5, labels[i], { anchor: 'start', size: 10, rotate: -60, maxPx: lab - 6, title: true }));
    }
    for (let j = 0; j < n; j++) {
      const v = matrix[i][j];
      const level = Math.min(5, Math.ceil((v / max) * 5));
      const rect = s('rect', { x: lab + j * cell, y: lab + i * cell, width: cell - 1, height: cell - 1, class: `hm l${v > 0 ? level : 0}` });
      rect.append(s('title', {}, `${labels[i]} – ${labels[j]}: ${format(v) || '0'}`));
      g.append(rect);
      const f = showText ? format(v) : '';
      if (f) g.append(txt(lab + j * cell + cell / 2, lab + i * cell + cell / 2 + 4, f, { size: 9, cls: level >= 3 ? 'hm-text inv' : 'hm-text', maxPx: cell - 3 }));
    }
  }
  svg.append(g);
  return figure(svg, title);
}

/** A coalescent genealogy: leaves along the bottom, merge heights by time. */
export function tree({ title, merges, n, yLabel = '' }) {
  const W = 640, H = 300, l = 58, r = 14, t = 14, b = 30, w = W - l - r, h = H - t - b;
  const tmax = merges.length ? merges[merges.length - 1][2] : 1;
  // order leaves by a depth-first walk from the root so branches don't cross
  const kids = new Map();
  merges.forEach(([a, c], k) => kids.set(n + k, [a, c]));
  const order = [];
  const walk = (node) => { if (node < n) { order.push(node); return; } const [a, c] = kids.get(node); walk(a); walk(c); };
  if (merges.length) walk(n + merges.length - 1); else order.push(0);
  const xpos = new Map(order.map((leaf, i) => [leaf, l + (i + 0.5) * (w / n)]));
  const tpos = new Map();
  for (let i = 0; i < n; i++) tpos.set(i, 0);
  const svg = frame(W, H, title);
  const g = s('g');
  const y = yAxis(g, { l, t, w, h, lo: 0, hi: tmax * 1.04, fmt: (v) => (v >= 10000 ? `${Math.round(v / 1000)}k` : String(Math.round(v))), label: yLabel });
  merges.forEach(([a, c, time], k) => {
    const node = n + k;
    const xa = xpos.get(a), xc = xpos.get(c);
    xpos.set(node, (xa + xc) / 2); tpos.set(node, time);
    g.append(s('path', { d: `M${xa},${y(tpos.get(a))}V${y(time)}H${xc}V${y(tpos.get(c))}`, class: 'tree-branch' }));
  });
  for (const leaf of order) g.append(s('circle', { cx: xpos.get(leaf), cy: y(0), r: n > 60 ? 1.5 : 3, class: 'tree-leaf' }));
  svg.append(g);
  return figure(svg, title);
}

/** Horizontal linkage map. */
export function map({ title, loci, unit = 'cM' }) {
  const W = 640, H = 120, l = 40, r = 40, w = W - l - r;
  const max = Math.max(1e-9, ...loci.map((x) => x.pos));
  const svg = frame(W, H, title);
  const g = s('g');
  g.append(s('rect', { x: l - 6, y: 52, width: w + 12, height: 16, rx: 8, class: 'chromo-body' }));
  const xs = loci.map((x) => l + (x.pos / max) * w);
  loci.forEach((x, i) => {
    g.append(s('line', { x1: xs[i], x2: xs[i], y1: 44, y2: 76, class: 'map-tick' }));
    g.append(txt(xs[i], 34, x.name, { size: 14, cls: 'map-name', maxPx: 60 }));
  });
  for (let i = 1; i < loci.length; i++) {
    const mid = (xs[i - 1] + xs[i]) / 2;
    g.append(txt(mid, 96, `${(loci[i].pos - loci[i - 1].pos).toFixed(1)} ${unit}`, { maxPx: Math.max(40, xs[i] - xs[i - 1] - 4) }));
  }
  svg.append(g);
  return figure(svg, title);
}

/** Stacked distributions (ridgeline) on a shared x axis. */
export function ridges({ title, series, binWidth, marker = null, xLabel = '' }) {
  const rowH = 46, l = 170, r = 16, t = 10, b = 40;
  const nb = series[0]?.values.length || 1;
  const W = 640, w = W - l - r, H = t + series.length * rowH + b;
  // trim the x range to where any series has mass
  let last = 0;
  series.forEach((se) => se.values.forEach((v, i) => { if (v > 0.002) last = Math.max(last, i); }));
  if (marker !== null) last = Math.max(last, Math.ceil(marker / binWidth));
  const bins = Math.min(nb, last + 2);
  const xmax = bins * binWidth;
  const x = (v) => l + (v / xmax) * w;
  const svg = frame(W, H, title);
  const g = s('g');
  series.forEach((se, k) => {
    const base = t + (k + 1) * rowH;
    const peak = Math.max(1e-12, ...se.values.slice(0, bins));
    let d = `M${l},${base}`;
    for (let i = 0; i < bins; i++) d += `L${x((i + 0.5) * binWidth).toFixed(1)},${(base - (se.values[i] / peak) * (rowH - 8)).toFixed(1)}`;
    d += `L${x(xmax)},${base}Z`;
    g.append(s('path', { d, class: `ridge c${k % 6}` }));
    g.append(s('line', { x1: l, x2: l + w, y1: base, y2: base, class: 'ch-grid' }));
    g.append(txt(l - 8, base - 6, se.name, { anchor: 'end', maxPx: l - 12 }));
  });
  const yb = t + series.length * rowH;
  for (const v of niceTicks(0, xmax, 6)) {
    if (v > xmax) continue;
    g.append(txt(Math.min(Math.max(x(v), l + 12), l + w - 16), yb + 16, String(Math.round(v)), { maxPx: 60 }));
  }
  if (marker !== null) {
    g.append(s('line', { x1: x(marker), x2: x(marker), y1: t, y2: yb, class: 'ch-ref strong' }));
  }
  if (xLabel) g.append(txt(l + w / 2, H - 6, xLabel, { cls: 'ch-axis', maxPx: w }));
  svg.append(g);
  return figure(svg, title, marker !== null ? [['your match', 'ref']] : []);
}

/** 22 autosomes with shared segments painted on. */
export function karyotype(segments, title, lengths) {
  const W = 640, rowH = 30, l = 36, r = 12, t = 8;
  const H = t + 11 * rowH + 14;
  const max = Math.max(...lengths);
  const colW = (W - l - r - 20) / 2;
  const svg = frame(W, H, title);
  const g = s('g');
  for (let c = 0; c < 22; c++) {
    const col = c < 11 ? 0 : 1, row = c % 11;
    const x0 = l + col * (colW + 20), y0 = t + row * rowH + 8;
    const len = (lengths[c] / max) * (colW - 30);
    const xs = x0 + 4;
    g.append(txt(xs - 8, y0 + 9, String(c + 1), { anchor: 'end', size: 10, maxPx: 24 }));
    g.append(s('rect', { x: xs, y: y0, width: len, height: 12, rx: 6, class: 'chromo-body' }));
    for (const seg of segments.filter((sg) => sg.chrom === c + 1)) {
      const a = xs + (seg.start / lengths[c]) * len, bb = xs + (seg.end / lengths[c]) * len;
      const rect = s('rect', { x: a, y: y0, width: Math.max(1.5, bb - a), height: 12, rx: 3, class: seg.full ? 'seg full' : 'seg' });
      rect.append(s('title', {}, `chr ${c + 1}: ${seg.start.toFixed(1)}–${seg.end.toFixed(1)} cM${seg.full ? ' (fully identical)' : ''}`));
      g.append(rect);
    }
  }
  svg.append(g);
  return figure(svg, title, [['half identical', 'seg'], ['fully identical', 'seg full']]);
}
