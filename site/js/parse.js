// Text formats the tools accept. Every parser is bounded (lines, lengths, counts)
// and returns { value, errors: [{ line, message }] } instead of throwing.

const ID = /^[A-Za-z0-9_.-]{1,16}$/;
export const LIMITS = { people: 64, lines: 300, loci: 40, alleles: 80, families: 200, numbers: 500 };

function lines(text, max = LIMITS.lines) {
  const out = [];
  const all = String(text ?? '').split(/\r?\n/);
  for (let i = 0; i < all.length; i++) {
    const t = all[i].replace(/#.*/, '').trim();
    if (t) out.push({ n: i + 1, t });
  }
  return { rows: out.slice(0, max), truncated: out.length > max };
}

const STATUS = { affected: 2, a: 2, '2': 2, unaffected: 1, u: 1, '1': 1, unknown: 0, '?': 0, '0': 0 };
const TEST = { none: 0, '-': 0, neg: 1, negative: 1, pos: 2, positive: 2 };

/**
 * Pedigree: one person per line: id father mother sex [status] [test]
 * father/mother are ids or "-" for founders; sex M/F; status affected/unaffected/unknown.
 */
export function parsePedigree(text, { needStatus = true } = {}) {
  const errors = [];
  const people = [];
  const { rows, truncated } = lines(text);
  if (truncated) errors.push({ line: 0, message: `Only the first ${LIMITS.lines} lines are read.` });
  const seen = new Map();
  for (const { n, t } of rows) {
    const f = t.split(/[\s,]+/);
    if (f.length < 4) { errors.push({ line: n, message: 'Expected: id father mother sex status' }); continue; }
    const [id, fa, mo, sx] = f;
    if (!ID.test(id)) { errors.push({ line: n, message: `Name "${id.slice(0, 20)}" must be 1-16 letters, digits, _ . or -` }); continue; }
    if (seen.has(id)) { errors.push({ line: n, message: `${id} is listed twice` }); continue; }
    const sex = /^m(ale)?$/i.test(sx) ? 1 : /^f(emale)?$/i.test(sx) ? 2 : 0;
    if (!sex) { errors.push({ line: n, message: 'Sex must be M or F' }); continue; }
    const st = (f[4] ?? (needStatus ? '' : 'unknown')).toLowerCase();
    const status = STATUS[st];
    if (status === undefined) { errors.push({ line: n, message: 'Status must be affected, unaffected or unknown' }); continue; }
    const tt = (f[5] ?? 'none').toLowerCase();
    const test = TEST[tt];
    if (test === undefined) { errors.push({ line: n, message: 'Test must be neg, pos or none' }); continue; }
    const founder = (x) => x === '-' || x === '0';
    if (founder(fa) !== founder(mo)) { errors.push({ line: n, message: 'Give both parents or neither (use -)' }); continue; }
    seen.set(id, people.length);
    people.push({ id, father: founder(fa) ? null : fa, mother: founder(mo) ? null : mo, sex, status, test, line: n });
  }
  if (people.length > LIMITS.people) {
    errors.push({ line: 0, message: `At most ${LIMITS.people} people.` });
    people.length = LIMITS.people;
  }
  for (const p of people) {
    for (const role of ['father', 'mother']) {
      const id = p[role];
      if (id === null) continue;
      if (!seen.has(id) || seen.get(id) >= people.length) { errors.push({ line: p.line, message: `${role} "${id}" is not in the list` }); continue; }
      const parent = people[seen.get(id)];
      if (role === 'father' && parent.sex !== 1) errors.push({ line: p.line, message: `father ${id} is not male` });
      if (role === 'mother' && parent.sex !== 2) errors.push({ line: p.line, message: `mother ${id} is not female` });
      if (id === p.id) errors.push({ line: p.line, message: `${id} cannot be their own parent` });
    }
  }
  const index = (id) => (id === null ? -1 : seen.get(id));
  return { value: { people, index }, errors };
}

/** Allele list like "13:0.33 14:0.2 9.3:0.1". */
function parseFreqs(s, n, errors) {
  const out = [];
  for (const tok of s.split(/[\s,;]+/).filter(Boolean)) {
    const m = /^(\d{1,3}(?:\.\d)?)[:=](\d*\.?\d+(?:e-?\d+)?)$/i.exec(tok);
    if (!m) { errors.push({ line: n, message: `Frequency "${tok.slice(0, 20)}" should look like 14:0.2` }); return null; }
    const a = Number(m[1]), f = Number(m[2]);
    if (!(f >= 0 && f <= 1)) { errors.push({ line: n, message: `Frequency for ${a} must be between 0 and 1` }); return null; }
    out.push([a, f]);
  }
  if (out.length > LIMITS.alleles) { errors.push({ line: n, message: `At most ${LIMITS.alleles} alleles per locus` }); return null; }
  if (out.reduce((s, x) => s + x[1], 0) > 1.0001) { errors.push({ line: n, message: 'Frequencies add up to more than 1' }); return null; }
  return out;
}

function parseGenotype(s, n, errors, label) {
  const t = s.trim();
  if (t === '-' || t === '') return null;
  const parts = t.split(/[\s,/]+/).filter(Boolean);
  if (parts.length !== 2 || !parts.every((p) => /^\d{1,3}(\.\d)?$/.test(p))) {
    errors.push({ line: n, message: `${label} should be two alleles like 14 16` });
    return undefined;
  }
  return parts.map(Number);
}

/** Paternity loci: "name | child | mother (or -) | alleged father | freqs" */
export function parseTrio(text) {
  const errors = [];
  const loci = [];
  const { rows } = lines(text, LIMITS.loci);
  for (const { n, t } of rows) {
    const f = t.split('|');
    if (f.length !== 5) { errors.push({ line: n, message: 'Expected: locus | child | mother | father | allele:freq ...' }); continue; }
    const name = f[0].trim().slice(0, 16) || `locus ${n}`;
    const child = parseGenotype(f[1], n, errors, 'Child');
    const mother = parseGenotype(f[2], n, errors, 'Mother');
    const father = parseGenotype(f[3], n, errors, 'Father');
    const freqs = parseFreqs(f[4], n, errors);
    if (!child || mother === undefined || !father || !freqs) {
      if (child === null || father === null) errors.push({ line: n, message: 'Child and alleged father are required' });
      continue;
    }
    loci.push({ name, child, mother, father, freqs });
  }
  if (!loci.length && !errors.length) errors.push({ line: 0, message: 'Add at least one locus.' });
  return { value: loci, errors };
}

/** Match-probability loci: "name | a b | allele:freq ..." */
export function parseProfile(text) {
  const errors = [];
  const loci = [];
  const { rows } = lines(text, 60);
  for (const { n, t } of rows) {
    const f = t.split('|');
    if (f.length !== 3) { errors.push({ line: n, message: 'Expected: locus | a b | a:freq b:freq' }); continue; }
    const g = parseGenotype(f[1], n, errors, 'Genotype');
    const freqs = parseFreqs(f[2], n, errors);
    if (!g || !freqs) continue;
    const fr = new Map(freqs);
    if (!fr.has(g[0]) || !fr.has(g[1])) { errors.push({ line: n, message: 'Give a frequency for each allele in the genotype' }); continue; }
    if (fr.get(g[0]) <= 0 || fr.get(g[1]) <= 0) { errors.push({ line: n, message: 'Frequencies must be above zero' }); continue; }
    loci.push({ name: f[0].trim().slice(0, 16) || `locus ${n}`, a: g[0], b: g[1], p: fr.get(g[0]), q: fr.get(g[1]) });
  }
  if (!loci.length && !errors.length) errors.push({ line: 0, message: 'Add at least one locus.' });
  return { value: loci, errors };
}

/** A list of numbers in [min, max]. */
export function parseNumbers(text, { min = -Infinity, max = Infinity, maxCount = LIMITS.numbers } = {}) {
  const errors = [];
  const toks = String(text ?? '').split(/[\s,;]+/).filter(Boolean);
  if (toks.length > maxCount) errors.push({ line: 0, message: `At most ${maxCount} values.` });
  const value = [];
  for (const t of toks.slice(0, maxCount)) {
    const v = Number(t);
    if (!Number.isFinite(v) || v < min || v > max) { errors.push({ line: 0, message: `"${t.slice(0, 20)}" is not a number from ${min} to ${max}` }); continue; }
    value.push(v);
  }
  return { value, errors };
}

/** LOD families: "recombinants meioses known|unknown" per line. */
export function parseFamilies(text) {
  const errors = [];
  const fams = [];
  const { rows } = lines(text, LIMITS.families);
  for (const { n, t } of rows) {
    const f = t.split(/[\s,]+/);
    const k = Number(f[0]), m = Number(f[1]);
    const ph = (f[2] || 'known').toLowerCase();
    if (!Number.isInteger(k) || !Number.isInteger(m) || m < 1 || m > 1000 || k < 0 || k > m) {
      errors.push({ line: n, message: 'Expected: recombinants meioses (0 <= recombinants <= meioses <= 1000)' }); continue;
    }
    if (ph !== 'known' && ph !== 'unknown') { errors.push({ line: n, message: 'Phase must be known or unknown' }); continue; }
    fams.push({ k, m, known: ph === 'known' });
  }
  if (!fams.length && !errors.length) errors.push({ line: 0, message: 'Add at least one family.' });
  return { value: fams, errors };
}

/** Three-point classes: eight lines "AbC 27" with one letter per locus. */
export function parseTestcross(text) {
  const errors = [];
  const counts = new Array(8).fill(0);
  const seen = new Array(8).fill(false);
  let letters = null;
  const { rows } = lines(text, 16);
  for (const { n, t } of rows) {
    const m = /^([A-Za-z])\s*([A-Za-z])\s*([A-Za-z])\s*[:=]?\s+(\d{1,7})$/.exec(t);
    if (!m) { errors.push({ line: n, message: 'Expected a class like AbC followed by its count' }); continue; }
    const ls = [m[1], m[2], m[3]];
    const key = ls.map((c) => c.toUpperCase());
    if (!letters) letters = key;
    if (key.some((c, i) => c !== letters[i])) { errors.push({ line: n, message: `Use the loci ${letters.join('')} in the same order on every line` }); continue; }
    if (new Set(key).size !== 3) { errors.push({ line: n, message: 'Use three different letters' }); continue; }
    const idx = ls.reduce((acc, c) => acc * 2 + (c === c.toUpperCase() ? 1 : 0), 0);
    if (seen[idx]) { errors.push({ line: n, message: 'This class is listed twice' }); continue; }
    seen[idx] = true;
    counts[idx] = Number(m[4]);
  }
  if (!letters && !errors.length) errors.push({ line: 0, message: 'Add the eight progeny classes.' });
  return { value: { counts, letters: letters || ['A', 'B', 'C'] }, errors };
}

/** Parent haplotypes "AbC/aBc" -> { letters, haps:[bits,bits] } */
export function parseParent(s, label) {
  const errors = [];
  const m = /^\s*([A-Za-z]{1,6})\s*\/\s*([A-Za-z]{1,6})\s*$/.exec(String(s ?? ''));
  if (!m || m[1].length !== m[2].length) return { value: null, errors: [{ line: 0, message: `${label}: write two haplotypes like AbC/aBc` }] };
  const a = m[1], b = m[2];
  const letters = [...a].map((c) => c.toUpperCase());
  if ([...b].some((c, i) => c.toUpperCase() !== letters[i])) errors.push({ line: 0, message: `${label}: both haplotypes need the same loci in the same order` });
  if (new Set(letters).size !== letters.length) errors.push({ line: 0, message: `${label}: each locus letter once` });
  const bits = (h) => [...h].map((c) => (c === c.toUpperCase() ? 1 : 0));
  return { value: errors.length ? null : { letters, haps: [bits(a), bits(b)] }, errors };
}

/** Observed offspring: "A bb Cc 315" tokens per locus then a count. */
export function parseObserved(text, letters, dom) {
  const errors = [];
  const obs = [];
  const { rows } = lines(text, 729);
  for (const { n, t } of rows) {
    const f = t.split(/[\s,:]+/).filter(Boolean);
    const count = Number(f.pop());
    if (!Number.isInteger(count) || count < 0 || count > 1e7) { errors.push({ line: n, message: 'End each line with a count' }); continue; }
    if (f.length !== letters.length) { errors.push({ line: n, message: `Give one phenotype per locus (${letters.join(' ')})` }); continue; }
    let code = 0, mul = 1, ok = true;
    f.forEach((tok, i) => {
      const L = letters[i], up = tok.toUpperCase();
      let digit;
      if (dom[i] === 0) {
        if (tok.length === 1 && up === L) digit = tok === L ? 1 : 0;
        else if (tok.length === 2 && up === L + L) digit = tok === L + L ? 1 : tok[0] === L ? 1 : 0;
        else if (tok === L + '_') digit = 1;
      } else if (tok.length === 2 && up === L + L) {
        digit = (tok[0] === L ? 1 : 0) + (tok[1] === L ? 1 : 0);
      }
      if (digit === undefined) ok = false;
      else { code += digit * mul; mul *= 3; }
    });
    if (!ok) { errors.push({ line: n, message: 'Phenotype tokens look like A, a (complete dominance) or AA, Aa, aa (incomplete)' }); continue; }
    obs.push([code, count]);
  }
  return { value: obs, errors };
}
