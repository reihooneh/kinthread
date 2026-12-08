// Every tool, through the real WebAssembly engine, against known answers.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { TOOLS, byId, WORKFLOWS, CATEGORIES } from '../site/js/tools/index.js';
import { run, close } from './helpers.js';

const t = (id) => byId.get(id);
const near = (a, b, tol, msg) => assert.ok(close(a, b, tol), `${msg ?? ''} got ${a}, want ${b} ± ${tol}`);

test('registry: 15 tools in 4 categories, unique ids, presets and docs everywhere', () => {
  assert.equal(TOOLS.length, 15);
  assert.equal(new Set(TOOLS.map((x) => x.id)).size, 15);
  for (const tool of TOOLS) {
    assert.ok(CATEGORIES.some((c) => c.id === tool.category), tool.id);
    assert.ok(tool.presets.length >= 3, `${tool.id} presets`);
    assert.ok(tool.method.length && tool.refs.length && tool.limits.length, `${tool.id} docs`);
  }
  for (const w of WORKFLOWS) for (const s of w.steps) assert.ok(byId.has(s));
});

test('every preset of every tool runs, renders steps and exports a table', async () => {
  for (const tool of TOOLS) {
    for (const p of tool.presets) {
      const r = await run(tool, p.values);
      const steps = tool.steps(r, { ...Object.fromEntries(tool.fields.map((f) => [f.key, f.default])), ...p.values });
      assert.ok(steps.length >= 3, `${tool.id}/${p.label} steps`);
      const ex = tool.exportRows(r);
      assert.ok(ex.columns.length && ex.rows.length, `${tool.id}/${p.label} export`);
      for (const row of ex.rows) assert.equal(row.length, ex.columns.length, `${tool.id} row width`);
    }
  }
});

test('carrier: CF sibling is a carrier with 2/3; next baby risk = 2/3 x 2q(1-q)/(...)', async () => {
  const r = await run(t('carrier'), t('carrier').presets[0].values);
  const sara = r.people.find((p) => p.id === 'sara');
  near(sara.g[1], 2 / 3, 0.002);
  const q = 0.02, partner = 2 * q * (1 - q) / (1 - q * q);
  const baby = r.people.find((p) => p.id === 'baby');
  // sara carrier (≈2/3, slightly above because q > 0) x partner carrier x 1/4
  near(baby.affected, sara.g[1] * partner * 0.25 + 0, 0.0005);
});

test('carrier: classic X-linked Bayes gives 1/5 for the mother', async () => {
  const r = await run(t('carrier'), t('carrier').presets[1].values);
  near(r.people.find((p) => p.id === 'mother').g[1], 0.2, 1e-4);
});

test('kinship: cousins 1/16, their child F = 1/16; double first cousins 1/8', async () => {
  const a = await run(t('kinship'), t('kinship').presets[0].values);
  near(a.phi, 1 / 16, 1e-12);
  near(a.F[a.people.findIndex((p) => p.id === 'kid')], 1 / 16, 1e-12);
  const b = await run(t('kinship'), t('kinship').presets[1].values);
  near(b.phi, 1 / 8, 1e-12);
});

test('liability: zero heritability gives back the prevalence; inverse recovers h2', async () => {
  const r = await run(t('liability'), { K: 0.02, h2: 0, relative: 'first', direction: 'risk' });
  near(r.risk, 0.02, 1e-9);
  const f = await run(t('liability'), { K: 0.01, h2: 0.7, relative: 'second', direction: 'risk' });
  const i = await run(t('liability'), { K: 0.01, h2: 0.1, relative: 'second', direction: 'h2', observed: f.risk });
  near(i.h2, 0.7, 1e-6);
});

test('mito: mean preserved and variance = h(1-h)/N after one round', async () => {
  const r = await run(t('mito'), { h0: 0.4, N: 25, t: 1, threshold: 0.6, observed: '' });
  near(r.mean, 0.4, 1e-12);
  near(r.variance, 0.4 * 0.6 / 25, 1e-12);
  near(r.dist.reduce((a, b) => a + b, 0), 1, 1e-12);
});

test('hwe: equilibrium sample is not rejected; heterozygote deficit is', async () => {
  const ok = await run(t('hwe'), { AA: 360, Aa: 480, aa: 160 });
  assert.ok(ok.p > 0.9);
  const bad = await run(t('hwe'), { AA: 57, Aa: 14, aa: 50 });
  assert.ok(bad.p < 1e-10 && bad.F > 0.7);
});

test('abo: frequencies sum to one and fit is reported', async () => {
  const r = await run(t('abo'), t('abo').presets[0].values);
  near(r.p + r.q + r.r, 1, 1e-12);
  assert.ok(r.r > 0.7);
});

test('ld: complete LD preset gives D\' = 1 and r2 = 1', async () => {
  const r = await run(t('ld'), t('ld').presets[2].values);
  near(r.Dp, 1, 1e-6); near(r.r2, 1, 1e-6);
});

test('drift: neutral fixation close to the starting frequency', async () => {
  const r = await run(t('drift'), { N: 60, p0: 0.25, s: 0, reps: 2000, gens: 3000, seed: 5 });
  near(r.fixed, 0.25, 4 * r.se + 0.002);
  near(r.kimura, 0.25, 1e-12);
});

test('coalescent: two sequences meet after 2N generations on average', async () => {
  const r = await run(t('coalescent'), { n: 2, N: 5000, mu: 0, reps: 40000, seed: 4 });
  near(r.tmrca / 10000, 1, 0.02);
  assert.equal(r.tree.length, 1);
});

test('cross: Mendel peas fit 9:3:3:1', async () => {
  const r = await run(t('cross'), t('cross').presets[0].values);
  assert.deepEqual(r.ratio, [9, 3, 3, 1]);
  assert.ok(r.p > 0.9);   // Mendel's famous too-good fit
});

test('cross: testcross with r = 0.17 gives 41.5 / 8.5 classes', async () => {
  const r = await run(t('cross'), t('cross').presets[1].values);
  near(r.classes[0].p, 0.415, 1e-12);
  near(r.classes[3].p, 0.085, 1e-12);
});

test('threepoint: finds P as the middle gene for v-p-b data', async () => {
  const r = await run(t('threepoint'), t('threepoint').presets[1].values);
  assert.equal(r.order[1], 'P');
  const a = await run(t('threepoint'), t('threepoint').presets[0].values);
  assert.deepEqual(a.order, ['A', 'B', 'C']);
  near(a.left.rf, 66 / 990, 1e-12);
});

test('lod: phase-known families peak at theta = 2/30', async () => {
  const r = await run(t('lod'), t('lod').presets[0].values);
  near(r.theta, 2 / 30, 1e-5);
  assert.ok(r.max > 3);
  const u = await run(t('lod'), t('lod').presets[1].values);
  assert.ok(u.max < r.max);
});

test('sharedcm: 2,600 cM looks like full siblings', async () => {
  const r = await run(t('sharedcm'), t('sharedcm').presets[2].values);
  assert.equal(r.ranked[0].name, 'Full siblings');
});

test('paternity: classic 1/(2p) and 1/p loci, exclusion flagged', async () => {
  const r = await run(t('paternity'), { prior: 0.5, mu: 0, minf: 0.005, loci: 'L1 | 11 14 | 11 11 | 14 16 | 11:0.3 14:0.1 16:0.05\nL2 | 8 9 | 8 10 | 9 9 | 8:0.2 9:0.25 10:0.3' });
  near(r.loci[0].pi, 5, 1e-12); near(r.loci[1].pi, 4, 1e-12);
  const m = await run(t('paternity'), t('paternity').presets[1].values);
  assert.equal(m.excl, 1);
});

test('rmp: sibling far likelier to match than a stranger', async () => {
  const a = await run(t('rmp'), t('rmp').presets[0].values);
  const b = await run(t('rmp'), t('rmp').presets[1].values);
  assert.ok(b.p > 100 * a.p);
  assert.ok(a.p > a.naive);  // theta makes the stranger match likelier than the naive product
});

test('chains produce values the target tool accepts', async () => {
  const { coerce } = await import('../site/js/schema.js');
  for (const tool of TOOLS) {
    for (const ch of tool.chains || []) {
      for (const p of tool.presets) {
        const r = await run(tool, p.values);
        if (ch.when && !ch.when(r)) continue;
        const target = byId.get(ch.to);
        const merged = { ...Object.fromEntries(target.fields.map((f) => [f.key, f.default])), ...ch.values(r, p.values) };
        const { errors } = coerce(target.fields, merged);
        assert.deepEqual(errors, {}, `${tool.id} -> ${ch.to}`);
        await run(target, merged).catch((e) => { if (!/Add|Enter/.test(e.message)) throw e; });
      }
    }
  }
});
