// Input schemas: one validator for form input and for values decoded from a
// shared URL, so nothing reaches the engine without being bounded first.

const CONTROL = /[\u0000-\u0008\u000B\u000C\u000E-\u001F\u007F]/g;

/**
 * Validate raw values against a tool's field list.
 * Returns { values, errors } where errors maps field key -> message.
 * Unknown keys are dropped; missing keys take the field default.
 */
export function coerce(fields, raw = {}) {
  const values = {};
  const errors = {};
  const src = raw && typeof raw === 'object' && !Array.isArray(raw) ? raw : {};
  for (const f of fields) {
    const has = Object.prototype.hasOwnProperty.call(src, f.key);
    const v = has ? src[f.key] : f.default;
    if (f.type === 'number' || f.type === 'int') {
      if (typeof v !== 'number' && typeof v !== 'string') { errors[f.key] = 'Enter a number.'; values[f.key] = f.default; continue; }
      const s = typeof v === 'string' ? v.trim() : v;
      const n = typeof s === 'number' ? s : s === '' || s.length > 40 ? NaN : Number(s);
      if (!Number.isFinite(n)) { errors[f.key] = 'Enter a number.'; values[f.key] = f.default; continue; }
      if (f.type === 'int' && !Number.isInteger(n)) { errors[f.key] = 'Enter a whole number.'; values[f.key] = f.default; continue; }
      if (n < f.min || n > f.max) { errors[f.key] = `Use a value from ${f.min} to ${f.max}.`; values[f.key] = f.default; continue; }
      values[f.key] = n;
    } else if (f.type === 'select') {
      const ok = typeof v === 'string' && f.options.some((o) => o.value === v);
      if (!ok) { errors[f.key] = 'Choose one of the options.'; values[f.key] = f.default; continue; }
      values[f.key] = v;
    } else {
      // text / textarea
      if (typeof v !== 'string') { errors[f.key] = 'Enter text.'; values[f.key] = f.default; continue; }
      const max = f.maxLength ?? 4000;
      if (v.length > max) { errors[f.key] = `Keep this under ${max} characters.`; values[f.key] = f.default; continue; }
      values[f.key] = v.replace(CONTROL, '');
    }
  }
  return { values, errors };
}

// ---- shareable URL state: base64url(JSON) in the hash ----
const MAX_STATE = 24000;

function toB64url(str) {
  const bytes = new TextEncoder().encode(str);
  let bin = '';
  for (const b of bytes) bin += String.fromCharCode(b);
  return btoa(bin).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
}
function fromB64url(s) {
  if (!/^[A-Za-z0-9_-]*$/.test(s)) throw new Error('bad state');
  const b64 = s.replace(/-/g, '+').replace(/_/g, '/') + '==='.slice((s.length + 3) % 4);
  const bin = atob(b64);
  const bytes = Uint8Array.from(bin, (c) => c.charCodeAt(0));
  return new TextDecoder('utf-8', { fatal: true }).decode(bytes);
}

export function encodeState(values) {
  return toB64url(JSON.stringify(values));
}

/** Decode untrusted state. Returns a plain object or null. */
export function decodeState(s) {
  if (typeof s !== 'string' || s.length === 0 || s.length > MAX_STATE) return null;
  try {
    const obj = JSON.parse(fromB64url(s));
    if (!obj || typeof obj !== 'object' || Array.isArray(obj)) return null;
    // strip prototype tricks
    const clean = {};
    for (const [k, v] of Object.entries(obj)) {
      if (k === '__proto__' || k === 'constructor' || k === 'prototype') continue;
      if (typeof v === 'string' || typeof v === 'number') clean[k] = v;
    }
    return clean;
  } catch {
    return null;
  }
}

/** Parse a location hash like #/t/carrier?s=... into { route, id, state }. */
export function parseHash(hash) {
  const h = typeof hash === 'string' ? hash.replace(/^#/, '') : '';
  const [path, query = ''] = h.split('?');
  const parts = path.split('/').filter(Boolean);
  const params = new URLSearchParams(query);
  const s = params.get('s');
  if (parts[0] === 't' && parts[1] && /^[a-z0-9-]{1,24}$/.test(parts[1])) return { route: 'tool', id: parts[1], state: s };
  if (parts[0] === 'methods') return { route: 'methods' };
  if (parts[0] === 'workflows') return { route: 'workflows' };
  if (parts[0] === 'about') return { route: 'about' };
  return { route: 'hub' };
}
