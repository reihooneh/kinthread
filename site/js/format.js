// Number formatting shared by every tool (pure; used in tests too).

export function num(x, digits = 3) {
  if (x === Infinity) return '∞';
  if (x === -Infinity) return '−∞';
  if (!Number.isFinite(x)) return '—';
  if (x !== 0 && (Math.abs(x) < 1e-3 || Math.abs(x) >= 1e6)) return sci(x, digits);
  const s = x.toFixed(digits);
  return s.includes('.') ? s.replace(/0+$/, '').replace(/\.$/, '') : s;
}

export function sci(x, digits = 3) {
  if (!Number.isFinite(x)) return num(x);
  if (x === 0) return '0';
  const e = Math.floor(Math.log10(Math.abs(x)));
  const m = x / 10 ** e;
  return `${m.toFixed(Math.max(0, digits - 1))} × 10^${e}`;
}

export function pct(x, digits = 1) {
  if (!Number.isFinite(x)) return '—';
  const v = x * 100;
  if (v > 0 && v < 0.1) return `${v.toPrecision(2)}%`;
  if (v < 100 && v > 99.9) return `${v.toFixed(3).replace(/0+$/, '')}%`;
  return `${v.toFixed(digits)}%`;
}

/** "1 in N" for small probabilities. */
export function oneIn(p) {
  if (!(p > 0)) return 'never';
  if (p >= 0.5) return pct(p);
  const n = 1 / p;
  if (n >= 1e6) return `1 in ${sci(n, 3)}`;
  return `1 in ${Math.round(n).toLocaleString('en-AU')}`;
}

/** p-value with sensible precision. */
export function pval(p) {
  if (!Number.isFinite(p)) return '—';
  if (p < 1e-4) return `< 10^${Math.ceil(Math.log10(Math.max(p, 1e-300)))}`;
  return p.toFixed(4);
}

/** Simple fraction for familiar textbook values (2/3, 1/4, 1/16 ...). */
export function fraction(x, maxDen = 1024, tol = 1e-9) {
  if (!Number.isFinite(x)) return null;
  for (let d = 1; d <= maxDen; d++) {
    const n = Math.round(x * d);
    if (Math.abs(n / d - x) < tol) return n === 0 ? '0' : d === 1 ? String(n) : `${n}/${d}`;
  }
  return null;
}
