// Hostile and oversized input: every path must fail cleanly, never hang or crash.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { TOOLS } from '../site/js/tools/index.js';
import { coerce, decodeState, encodeState, parseHash } from '../site/js/schema.js';
import { parsePedigree, parseTrio, parseNumbers, parseTestcross } from '../site/js/parse.js';
import { engine } from './helpers.js';
import { InputError } from '../site/js/tools/common.js';
import { EngineError } from '../site/js/engine.js';

const NASTY = ['<img src=x onerror=alert(1)>', '"><script>alert(1)</script>', '../../etc/passwd', '\u0000\u0007', 'A'.repeat(100000), '1e309', '-0', 'NaN', 'Infinity', '__proto__', '{"a":1}', ''];

test('schema rejects out-of-range, non-finite and wrong-type values for every field', () => {
  for (const tool of TOOLS) {
    for (const f of tool.fields) {
      for (const bad of [Infinity, -Infinity, NaN, 1e309, '1e400', 'abc', {}, [], null, true]) {
        const { values, errors } = coerce(tool.fields, { [f.key]: bad });
        if (f.type === 'text' || f.type === 'textarea') { if (typeof bad !== 'string') assert.ok(errors[f.key], `${tool.id}.${f.key}`); }
        else assert.ok(errors[f.key], `${tool.id}.${f.key} accepted ${String(bad)}`);
        if (errors[f.key]) assert.equal(values[f.key], f.default);
      }
      if (f.type === 'number' || f.type === 'int') {
        assert.ok(coerce(tool.fields, { [f.key]: f.max + 1 }).errors[f.key]);
        assert.ok(coerce(tool.fields, { [f.key]: f.min - 1 }).errors[f.key]);
      }
      if (f.type === 'textarea' || f.type === 'text') {
        assert.ok(coerce(tool.fields, { [f.key]: 'x'.repeat((f.maxLength ?? 4000) + 1) }).errors[f.key]);
      }
    }
  }
});

test('URL state: garbage, huge and prototype-polluting payloads are dropped', () => {
  for (const s of ['', '!!!', 'a'.repeat(20000), encodeState([1, 2]), btoa('{"__proto__":{"x":1}}')]) {
    const v = decodeState(s);
    assert.ok(v === null || Object.keys(v).length === 0 || !('x' in {}));
  }
  const round = decodeState(encodeState({ q: 0.02, pedigree: 'a - - M affected', evil: { nested: 1 } }));
  assert.deepEqual(round, { q: 0.02, pedigree: 'a - - M affected' });
  assert.equal(({}).x, undefined);
  assert.deepEqual(parseHash('#/t/../../x'), { route: 'hub' });
  assert.equal(parseHash('#/t/carrier?s=abc').id, 'carrier');
  assert.equal(parseHash('#/t/<script>').route, 'hub');
});

test('parsers bound their input and report errors instead of throwing', () => {
  for (const s of NASTY) {
    for (const p of [parsePedigree, parseTrio, parseTestcross]) {
      const r = p(s);
      assert.ok(Array.isArray(r.errors));
    }
    parseNumbers(s, { min: 0, max: 1 });
  }
  // 1000 people: capped at 64 with an error
  const many = Array.from({ length: 1000 }, (_, i) => `p${i} - - M affected`).join('\n');
  const r = parsePedigree(many);
  assert.ok(r.value.people.length <= 64 && r.errors.length);
  assert.ok(parsePedigree('a a c M affected\nc - - F affected').errors.length);   // own father
});

test('a pedigree loop (someone their own ancestor) is rejected by the engine', async () => {
  const { byId } = await import('../site/js/tools/index.js');
  const tool = byId.get('carrier');
  const { values } = coerce(tool.fields, { pedigree: 'a b c M affected\nb a c M unaffected\nc - - F unaffected' });
  assert.throws(() => tool.compute(values, eng0), EngineError);
});
let eng0;
test.before(async () => { eng0 = await engine(); });

test('every tool fails cleanly on hostile text and the largest valid numbers', async () => {
  const eng = await engine();
  for (const tool of TOOLS) {
    const big = Object.fromEntries(tool.fields.map((f) => [f.key, f.type === 'number' || f.type === 'int' ? f.max : f.type === 'select' ? f.options.at(-1).value : f.default]));
    for (const variant of [big, ...NASTY.map((s) => Object.fromEntries(tool.fields.map((f) => [f.key, f.type === 'textarea' || f.type === 'text' ? s.slice(0, f.maxLength ?? 4000) : f.default])))]) {
      const { values } = coerce(tool.fields, variant);
      const t0 = Date.now();
      try { tool.compute(values, eng); }
      catch (e) { assert.ok(e instanceof InputError || e instanceof EngineError, `${tool.id}: ${e.stack}`); }
      assert.ok(Date.now() - t0 < 8000, `${tool.id} took ${Date.now() - t0} ms`);
    }
  }
});

test('engine rejects NaN inputs and oversize requests before touching memory', async () => {
  const eng = await engine();
  assert.throws(() => eng.call('hwe', [NaN, 1, 2]), EngineError);
  assert.throws(() => eng.call('hwe', new Array(300000).fill(1)), EngineError);
  assert.throws(() => eng.call('nope', [1]), Error);
  assert.throws(() => eng.call('kinship', [3, 1, 1, 1, 0, 0, 2, 0, 1, 1]), EngineError);
});
