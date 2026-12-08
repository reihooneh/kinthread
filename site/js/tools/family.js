// Family risk tools: carrier risk, kinship, recurrence risk, heteroplasmy.
import { need, InputError, RELATIVES } from './common.js';
import { parsePedigree, parseNumbers } from '../parse.js';
import { num, pct, fraction, oneIn } from '../format.js';

const STATUS_WORD = ['unknown', 'unaffected', 'affected'];

// ---------------------------------------------------------------------------
export const carrier = {
  id: 'carrier',
  name: 'Pedigree carrier risk',
  category: 'family',
  summary: 'Exact chance that each relative carries a variant, from a family tree.',
  problem:
    'Genetic counsellors work out carrier risks by hand with Bayes tables, which gets error-prone with several generations, negative test results or reduced penetrance.',
  technique: 'Bayesian network over genotypes, solved exactly by variable elimination',
  keywords: ['bayes', 'genetic counselling', 'recessive', 'dominant', 'x-linked', 'cystic fibrosis', 'duchenne', 'penetrance'],
  fields: [
    { key: 'mode', label: 'Inheritance', type: 'select', default: 'recessive', options: [
      { value: 'recessive', label: 'Autosomal recessive' },
      { value: 'dominant', label: 'Autosomal dominant' },
      { value: 'xlinked', label: 'X-linked recessive' },
    ] },
    { key: 'q', label: 'Variant allele frequency', type: 'number', min: 0.000001, max: 0.5, step: 'any', default: 0.02, help: 'Chance that a random allele in the population carries the variant.' },
    { key: 'pen', label: 'Penetrance', type: 'number', min: 0.01, max: 1, step: 0.01, default: 1, help: 'Chance that someone with the disease genotype is affected.' },
    { key: 'phenocopy', label: 'Phenocopy rate', type: 'number', min: 0, max: 0.2, step: 'any', default: 0, help: 'Chance of being affected without the variant.' },
    { key: 'sens', label: 'Carrier test sensitivity', type: 'number', min: 0, max: 1, step: 0.01, default: 0.9, help: 'Used for people marked neg or pos.' },
    { key: 'pedigree', label: 'Family (id father mother sex status [test])', type: 'textarea', maxLength: 6000, rows: 9, default: '' },
  ],
  presets: [
    { label: 'Cystic fibrosis: sister of an affected child', values: { mode: 'recessive', q: 0.02, pen: 1, phenocopy: 0, sens: 0.9, pedigree:
`# id     father  mother  sex  status       test
dad       -       -       M    unaffected
mum       -       -       F    unaffected
liam      dad     mum     M    affected
sara      dad     mum     F    unaffected
partner   -       -       M    unaffected
baby      partner sara    F    unknown` } },
    { label: 'Duchenne (X-linked): two healthy sons lower the risk', values: { mode: 'xlinked', q: 0.0001, pen: 1, phenocopy: 0, sens: 0.9, pedigree:
`grandma   -        -       F  unaffected
grandpa   -        -       M  unaffected
uncle     grandpa  grandma M  affected
mother    grandpa  grandma F  unaffected
father    -        -       M  unaffected
son1      father   mother  M  unaffected
son2      father   mother  M  unaffected` } },
    { label: 'Dominant with 80% penetrance', values: { mode: 'dominant', q: 0.001, pen: 0.8, phenocopy: 0, sens: 0.9, pedigree:
`gran   -     -     F  affected
gramps -     -     M  unaffected
ann    gramps gran F  unaffected
ben    gramps gran M  affected
cal    -     -     M  unaffected
dee    cal   ann   F  unknown` } },
    { label: 'First-cousin parents, rare recessive', values: { mode: 'recessive', q: 0.005, pen: 1, phenocopy: 0, sens: 0.9, pedigree:
`gf   -   -   M unaffected
gm   -   -   F unaffected
a    gf  gm  M unaffected
b    gf  gm  F unaffected
wa   -   -   F unaffected
hb   -   -   M unaffected
c1   a   wa  M unaffected
c2   hb  b   F unaffected
kid  c1  c2  M unknown` } },
  ],
  compute(v, eng) {
    const ped = need(parsePedigree(v.pedigree));
    if (!ped.people.length) throw new InputError('Add at least one person.');
    const pen = v.mode === 'dominant' ? [v.phenocopy, v.pen, v.pen] : [v.phenocopy, v.phenocopy, v.pen];
    const input = [v.mode === 'xlinked' ? 1 : 0, v.q, ...pen, v.sens, ped.people.length];
    for (const p of ped.people) input.push(ped.index(p.father), ped.index(p.mother), p.sex, p.status, p.test);
    const out = eng.call('carrier', input, 1 + 4 * ped.people.length);
    const people = ped.people.map((p, i) => {
      const g = [out[1 + 4 * i], out[2 + 4 * i], out[3 + 4 * i]];
      return { ...p, g, carrier: v.mode === 'dominant' ? g[1] + g[2] : g[1] + g[2], affected: out[4 + 4 * i] };
    });
    return { log10lik: out[0], people, mode: v.mode, pen };
  },
  view(r, v, kit) {
    const focus = [...r.people].reverse().find((p) => p.status === 0) || r.people[r.people.length - 1];
    const word = r.mode === 'dominant' ? 'carries the variant' : 'is a carrier';
    const carrierOf = (p) => (r.mode === 'xlinked' && p.sex === 1 ? p.g[2] : r.mode === 'recessive' ? p.g[1] : p.carrier);
    const tiles = [
      { label: `${focus.id} affected`, value: pct(focus.affected), note: oneIn(focus.affected), tone: 'accent' },
      { label: `${focus.id} ${r.mode === 'xlinked' && focus.sex === 1 ? 'has the variant' : word}`, value: pct(r.mode === 'xlinked' && focus.sex === 1 ? focus.g[2] : focus.carrier), note: fraction(focus.carrier, 64, 2e-4) ? `≈ ${fraction(focus.carrier, 64, 2e-4)}` : '' },
      { label: 'Likelihood of the family', value: `10^${num(r.log10lik, 2)}`, note: 'P(all observations)' },
    ];
    return [
      kit.stats(tiles),
      kit.pedigree(r.people, {
        label: (p) => (p.status === 2 ? 'affected' : `${pct(carrierOf(p), 0)} ${r.mode === 'dominant' ? 'var' : 'carrier'}`),
        shade: (p) => carrierOf(p),
        title: 'Family tree with posterior risks',
      }),
      kit.table({
        caption: 'Genotype posteriors (number of variant copies)',
        columns: ['Person', 'Status', 'Test', 'P(0)', 'P(1)', 'P(2)', 'P(affected)'],
        rows: r.people.map((p) => [p.id, STATUS_WORD[p.status], ['—', 'neg', 'pos'][p.test], pct(p.g[0]), pct(p.g[1]), pct(p.g[2]), pct(p.affected)]),
      }),
    ];
  },
  steps(r, v) {
    const n = r.people.length;
    const founders = r.people.filter((p) => p.father === null).length;
    return [
      `Every person gets a genotype variable: 0, 1 or 2 copies of the variant (${n} variables, ${founders} founders).`,
      `Founders draw genotypes from Hardy–Weinberg with q = ${num(v.q, 6)}: P(1 copy) = 2q(1−q) = ${pct(2 * v.q * (1 - v.q), 2)}.`,
      `Each child's genotype depends on its parents through Mendelian transmission${v.mode === 'xlinked' ? ' (sons inherit their X from their mother only)' : ''}.`,
      `Statuses add evidence: P(affected | genotype) = (${r.pen.map((x) => num(x, 3)).join(', ')}); a negative test multiplies carriers by 1 − sensitivity = ${num(1 - v.sens, 2)}.`,
      'Variable elimination sums the variables out one at a time in a min-width order, rescaling each new factor so long pedigrees do not underflow.',
      `The product of everything left is the probability of the whole family: 10^${num(r.log10lik, 3)}; dividing each person's remaining factor by it gives their posterior.`,
    ];
  },
  method: [
    'P(g₁…gₙ | evidence) ∝ Π founders P(gᵢ) · Π children P(gᵢ | g_father, g_mother) · Π P(phenotypeᵢ | gᵢ)',
    'Marginal for person k: Σ over all other genotypes, done by variable elimination (exact).',
  ],
  refs: ['Lauritzen & Sheehan (2003) Graphical models for genetic analyses. Statistical Science 18:489–514.', 'Young (2006) Introduction to Risk Calculation in Genetic Counseling, 3rd ed.'],
  limits: ['No new mutations, so an isolated case in a family with no history makes the mother an obligate carrier.', 'Carrier tests are assumed to have specificity 1 (no false positives).', 'Up to 64 people; pedigrees with many marriages between relatives may exceed the exact-computation budget.', 'For education and checking hand calculations, not a clinical risk assessment.'],
  exportRows(r) {
    return { columns: ['person', 'sex', 'status', 'test', 'p0', 'p1', 'p2', 'p_affected'], rows: r.people.map((p) => [p.id, p.sex === 1 ? 'M' : 'F', STATUS_WORD[p.status], p.test, p.g[0], p.g[1], p.g[2], p.affected]) };
  },
};

// ---------------------------------------------------------------------------
export const kinship = {
  id: 'kinship',
  name: 'Kinship & inbreeding',
  category: 'family',
  summary: 'How related any two people in a family tree are, and how inbred each person is.',
  problem: 'Consanguinity raises recessive risk and genetic studies need relatedness, but path counting by hand misses loops and double relationships.',
  technique: 'Tabular (recursive) kinship method over a topologically sorted pedigree',
  keywords: ['consanguinity', 'relatedness', 'coefficient of relationship', 'inbreeding', 'cousins'],
  fields: [
    { key: 'pedigree', label: 'Family (id father mother sex)', type: 'textarea', maxLength: 6000, rows: 9, default: '' },
    { key: 'a', label: 'Person A (to compare)', type: 'text', maxLength: 16, default: '' },
    { key: 'b', label: 'Person B', type: 'text', maxLength: 16, default: '' },
  ],
  presets: [
    { label: 'First cousins and their child', values: { a: 'c1', b: 'c2', pedigree:
`gf  -  -  M
gm  -  -  F
a   gf gm M
b   gf gm F
wa  -  -  F
hb  -  -  M
c1  a  wa M
c2  hb b  F
kid c1 c2 M` } },
    { label: 'Double first cousins', values: { a: 'x', b: 'y', pedigree:
`g1 - - M
g2 - - F
g3 - - M
g4 - - F
b1 g1 g2 M
b2 g1 g2 F
s1 g3 g4 F
s2 g3 g4 M
x  b1 s1 M
y  s2 b2 F` } },
    { label: 'Uncle–niece and three generations', values: { a: 'u', b: 'n', pedigree:
`p1 - - M
p2 - - F
u  p1 p2 M
s  p1 p2 F
h  -  -  M
n  h  s  F
w  -  -  F
k  u  n  M` } },
  ],
  compute(v, eng) {
    const ped = need(parsePedigree(v.pedigree, { needStatus: false }));
    const n = ped.people.length;
    if (!n) throw new InputError('Add at least one person.');
    const input = [n];
    for (const p of ped.people) input.push(ped.index(p.father), ped.index(p.mother), p.sex);
    const out = eng.call('kinship', input, n * n + n);
    const K = [];
    for (let i = 0; i < n; i++) K.push(Array.from(out.slice(i * n, i * n + n)));
    const F = Array.from(out.slice(n * n));
    const ia = ped.people.findIndex((p) => p.id === v.a.trim());
    const ib = ped.people.findIndex((p) => p.id === v.b.trim());
    const pairs = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (K[i][j] > 0) pairs.push([i, j, K[i][j]]);
    pairs.sort((x, y) => y[2] - x[2]);
    return { people: ped.people, K, F, ia, ib, phi: ia >= 0 && ib >= 0 ? K[ia][ib] : null, pairs };
  },
  view(r, v, kit) {
    const tiles = [];
    if (r.phi !== null) {
      tiles.push({ label: `Kinship φ(${r.people[r.ia].id}, ${r.people[r.ib].id})`, value: fraction(r.phi) || num(r.phi, 5), note: `relationship r = 2φ = ${pct(2 * r.phi)}`, tone: 'accent' });
    }
    const inbred = r.F.map((f, i) => [f, i]).filter((x) => x[0] > 0).sort((a, b) => b[0] - a[0]);
    tiles.push({ label: 'Most inbred person', value: inbred.length ? `${r.people[inbred[0][1]].id}: F = ${fraction(inbred[0][0]) || num(inbred[0][0], 4)}` : 'none', note: inbred.length ? 'parents are related' : 'no related parents' });
    return [
      kit.stats(tiles),
      kit.charts.heatmap({ labels: r.people.map((p) => p.id), matrix: r.K.map((row) => row.map((x) => 2 * x)), title: 'Coefficient of relationship (2φ)', format: (x) => (x > 0 ? (fraction(x / 2) ? fraction(x) || num(x, 2) : num(x, 2)) : '') }),
      kit.table({ caption: 'Closest pairs', columns: ['Pair', 'Kinship φ', 'Relationship 2φ'], rows: r.pairs.slice(0, 12).map(([i, j, k]) => [`${r.people[i].id} – ${r.people[j].id}`, fraction(k) || num(k, 5), pct(2 * k)]) }),
    ];
  },
  steps(r) {
    const s = ['Sort the people so parents come before children (Kahn\'s algorithm; a loop would be an error).', 'Founders: φ(i,i) = ½ and φ(i,j) = 0 with other founders.', 'Each new person i with parents f, m: φ(i,i) = ½(1 + φ(f,m)) and φ(i,j) = ½(φ(f,j) + φ(m,j)) for everyone listed earlier.', 'Inbreeding F(i) = φ(father, mother).'];
    if (r.phi !== null) s.push(`Result: φ(${r.people[r.ia].id}, ${r.people[r.ib].id}) = ${fraction(r.phi) || num(r.phi, 6)}.`);
    return s;
  },
  method: ['φ(i,i) = ½ (1 + F_i),   φ(i,j) = ½ [φ(f_i, j) + φ(m_i, j)]   (j not a descendant of i)', 'F_i = φ(f_i, m_i)'],
  refs: ['Lange (2002) Mathematical and Statistical Methods for Genetic Analysis, ch. 5.', 'Karigl (1981) A recursive algorithm for the calculation of identity coefficients. Ann Hum Genet 45:299–305.'],
  limits: ['Founders are assumed unrelated and not inbred.', 'Up to 64 people.'],
  exportRows(r) {
    return { columns: ['person', ...r.people.map((p) => p.id), 'F'], rows: r.people.map((p, i) => [p.id, ...r.K[i], r.F[i]]) };
  },
  chains: [{ to: 'liability', label: 'Use this kinship for recurrence risk', when: (r) => r.phi !== null && r.phi >= 0.001, values: (r) => ({ relative: 'custom', phi: Math.min(0.5, Number(r.phi.toFixed(6))) }) }],
};

// ---------------------------------------------------------------------------
export const liability = {
  id: 'liability',
  name: 'Recurrence risk (liability threshold)',
  category: 'family',
  summary: 'Risk to relatives for common conditions with many genetic and environmental causes.',
  problem: 'For conditions like cleft lip or type 1 diabetes, families ask about recurrence, which depends on both how common the condition is and how heritable it is.',
  technique: "Falconer's liability-threshold model; bivariate normal integration and bisection",
  keywords: ['heritability', 'falconer', 'multifactorial', 'recurrence', 'polygenic', 'lambda', 'sibling risk'],
  fields: [
    { key: 'K', label: 'Population prevalence K', type: 'number', min: 0.00001, max: 0.5, step: 'any', default: 0.01 },
    { key: 'h2', label: 'Heritability of liability h²', type: 'number', min: 0, max: 1, step: 0.01, default: 0.6 },
    { key: 'relative', label: 'Relative of an affected person', type: 'select', default: 'first', options: RELATIVES.map(({ value, label }) => ({ value, label })) },
    { key: 'phi', label: 'Custom kinship φ', type: 'number', min: 0.001, max: 0.5, step: 'any', default: 0.25 },
    { key: 'direction', label: 'Solve for', type: 'select', default: 'risk', options: [{ value: 'risk', label: 'Risk to the relative' }, { value: 'h2', label: 'Heritability from an observed risk' }] },
    { key: 'observed', label: 'Observed risk to relatives', type: 'number', min: 0.00001, max: 1, step: 'any', default: 0.05 },
  ],
  presets: [
    { label: 'Common condition (1%), h² = 0.6, sibling', values: { K: 0.01, h2: 0.6, relative: 'first', phi: 0.25, direction: 'risk', observed: 0.05 } },
    { label: 'Rare condition (0.1%), h² = 0.8, cousin', values: { K: 0.001, h2: 0.8, relative: 'third', phi: 0.0625, direction: 'risk', observed: 0.05 } },
    { label: 'Infer h² from a 10% sibling risk at 1% prevalence', values: { K: 0.01, h2: 0.5, relative: 'first', phi: 0.25, direction: 'h2', observed: 0.1 } },
  ],
  compute(v, eng) {
    const rel = RELATIVES.find((x) => x.value === v.relative);
    const phi = rel.phi ?? v.phi;
    if (v.direction === 'h2' && v.observed < v.K) throw new InputError('The observed risk must be at least the prevalence.');
    const out = eng.call('liability', [v.K, v.h2, phi, v.direction === 'h2' ? 1 : 0, v.observed], 64);
    return { T: out[0], rho: out[1], risk: out[2], lambda: out[3], h2: out[4], meanAffected: out[5], curve: Array.from(out.slice(6, 27)), phi, K: v.K, direction: v.direction, capped: v.direction === 'h2' && out[4] >= 1 };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Risk to the relative', value: pct(r.risk), note: oneIn(r.risk), tone: 'accent' },
        { label: 'Relative risk λ', value: `${num(r.lambda, 2)}×`, note: `vs ${pct(r.K, 2)} in the population` },
        { label: r.direction === 'h2' ? 'Heritability needed' : 'Liability correlation ρ', value: r.direction === 'h2' ? (r.capped ? '≥ 1 (not reachable)' : num(r.h2, 3)) : num(r.rho, 3), note: `ρ = 2φh² with φ = ${fraction(r.phi) || num(r.phi, 4)}` },
      ]),
      kit.charts.line({
        title: 'Risk to the relative as heritability changes',
        xLabel: 'heritability h²', yLabel: 'risk',
        series: [{ name: 'risk', points: r.curve.map((y, i) => [i / 20, y]) }],
        markers: [{ x: r.h2, y: r.risk, label: pct(r.risk) }],
        yFormat: (y) => pct(y, 0), xFormat: (x) => num(x, 1),
        baseline: { y: r.K, label: 'prevalence' },
      }),
    ];
  },
  steps(r) {
    return [
      `Liability is standard normal; people above the threshold T are affected. T = Φ⁻¹(1 − K) = ${num(r.T, 4)}.`,
      `A relative's liability correlates with the affected person's by ρ = 2φ·h² = 2 × ${num(r.phi, 4)} × ${num(r.h2, 3)} = ${num(r.rho, 4)}.`,
      `Risk = P(both above T) / P(first above T) = Φ₂(T, T; ρ) / K, integrated numerically (Gauss–Legendre) = ${pct(r.risk, 3)}.`,
      `Mean liability of affected people = φ(T)/K = ${num(r.meanAffected, 3)} (Falconer's "a").`,
      r.direction === 'h2' ? 'For the inverse problem, bisection on h² finds the heritability whose predicted risk equals the observed one.' : 'λ = risk / K compares the relative with the general population.',
    ];
  },
  method: ['Affected ⇔ liability L > T,  T = Φ⁻¹(1 − K)', 'corr(L₁, L₂) = 2φh²,   risk = P(L₂ > T | L₁ > T) = Φ₂(T, T; 2φh²) / K'],
  refs: ['Falconer (1965) The inheritance of liability to certain diseases. Ann Hum Genet 29:51–76.', 'Reich, James & Morris (1972) The use of multiple thresholds in determining the mode of transmission. Ann Hum Genet 36:163.'],
  limits: ['Assumes one threshold, normal liability and only additive genetic sharing (no shared environment or dominance).', 'Uses one affected relative; more affected relatives would raise the risk further.'],
  exportRows(r) {
    return { columns: ['h2', 'risk_to_relative'], rows: r.curve.map((y, i) => [i / 20, y]) };
  },
};

// ---------------------------------------------------------------------------
export const mito = {
  id: 'mito',
  name: 'Mitochondrial bottleneck',
  category: 'family',
  summary: 'How a mother\'s heteroplasmy level spreads among her children.',
  problem: 'A mother with a mitochondrial DNA variant can have children with very different levels of it, and families want the chance that a child passes a disease threshold.',
  technique: 'Exact Wright–Fisher Markov chain through a bottleneck; method-of-moments estimate of its size',
  keywords: ['heteroplasmy', 'mtdna', 'mitochondria', 'bottleneck', 'melas', 'kimura distribution'],
  fields: [
    { key: 'h0', label: "Mother's heteroplasmy (fraction)", type: 'number', min: 0, max: 1, step: 0.01, default: 0.3 },
    { key: 'N', label: 'Bottleneck size (segregating units)', type: 'int', min: 1, max: 600, step: 1, default: 30 },
    { key: 't', label: 'Sampling rounds', type: 'int', min: 1, max: 40, step: 1, default: 1 },
    { key: 'threshold', label: 'Disease threshold', type: 'number', min: 0, max: 1, step: 0.01, default: 0.6 },
    { key: 'observed', label: 'Levels in existing children (optional, 0–1)', type: 'textarea', maxLength: 3000, rows: 3, default: '' },
  ],
  presets: [
    { label: 'Mother at 30%, threshold 60%', values: { h0: 0.3, N: 30, t: 1, threshold: 0.6, observed: '' } },
    { label: 'Estimate the bottleneck from siblings', values: { h0: 0.45, N: 30, t: 1, threshold: 0.7, observed: '0.12 0.55 0.38 0.71 0.29 0.62 0.48 0.20' } },
    { label: 'Tight bottleneck (N = 8)', values: { h0: 0.2, N: 8, t: 1, threshold: 0.8, observed: '' } },
  ],
  compute(v, eng) {
    const obs = need(parseNumbers(v.observed, { min: 0, max: 1, maxCount: 500 }));
    const out = eng.call('mito', [v.h0, v.N, v.t, v.threshold, obs.length, ...obs], 20 + v.N);
    const dist = Array.from(out.slice(10, 10 + out[9]));
    return { mean: out[0], variance: out[1], kimura: out[2], pAbove: out[3], p0: out[4], p1: out[5], Nhat: out[6], Nlo: out[7], Nhi: out[8], dist, obs, N: v.N };
  },
  view(r, v, kit) {
    const tiles = [
      { label: `Child at or above ${pct(v.threshold, 0)}`, value: pct(r.pAbove), note: oneIn(r.pAbove), tone: 'accent' },
      { label: 'Child with none', value: pct(r.p0), note: 'variant lost' },
      { label: 'Spread (SD of level)', value: pct(Math.sqrt(r.variance)), note: `mean stays ${pct(r.mean, 0)}` },
    ];
    if (r.obs.length >= 2) tiles.push({ label: 'Bottleneck estimated from children', value: Number.isFinite(r.Nhat) ? num(r.Nhat, 1) : '∞', note: `95% CI ${num(r.Nlo, 1)} – ${Number.isFinite(r.Nhi) ? num(r.Nhi, 1) : '∞'}` });
    const step = Math.max(1, Math.ceil(r.dist.length / 60));
    const labels = [], values = [];
    for (let i = 0; i < r.dist.length; i += step) {
      let s = 0; for (let j = i; j < Math.min(r.dist.length, i + step); j++) s += r.dist[j];
      labels.push(num(i / r.N, 2)); values.push(s);
    }
    return [
      kit.stats(tiles),
      kit.charts.bars({ title: "Children's heteroplasmy levels", labels, values, xLabel: 'heteroplasmy level', yLabel: 'probability', highlight: (i) => i * step / r.N >= v.threshold - 1e-9, yFormat: (y) => pct(y, 0) }),
    ];
  },
  steps(r, v) {
    const s = [
      `The egg's mitochondria pass through a bottleneck of N = ${v.N} units: the child's count is Binomial(N, ${num(v.h0, 3)}).`,
      v.t > 1 ? `Each of the ${v.t} rounds resamples N units from the current fraction (a Wright–Fisher chain, solved exactly by ${v.t - 1} matrix–vector products).` : 'One sampling round gives the distribution directly.',
      `Mean = h₀ = ${num(r.mean, 4)}; variance = h₀(1 − h₀)(1 − (1 − 1/N)^t) = ${num(r.kimura, 5)} (exact: ${num(r.variance, 5)}).`,
      `P(level ≥ ${num(v.threshold, 2)}) sums the distribution above the threshold = ${pct(r.pAbove, 2)}.`,
    ];
    if (r.obs.length >= 2) s.push(`From ${r.obs.length} children: solve the variance formula for N using their sample variance → N̂ = ${num(r.Nhat, 1)}, with a χ² interval on the variance.`);
    return s;
  },
  method: ['k₁ ~ Binomial(N, h₀),  k_{r+1} | k_r ~ Binomial(N, k_r / N)', 'Var(h_t) = h₀(1 − h₀)[1 − (1 − 1/N)^t]'],
  refs: ['Wonnapinij, Chinnery & Samuels (2008) The distribution of mitochondrial DNA heteroplasmy due to random genetic drift. Am J Hum Genet 83:582–593.', 'Kimura (1955) Solution of a process of random genetic drift with a continuous model. PNAS 41:144–150.'],
  limits: ['Pure drift: no selection for or against the variant within the germline.', 'Real bottleneck sizes vary between women and variants; the estimate needs several children measured in the same tissue.'],
  exportRows(r) {
    return { columns: ['level', 'probability'], rows: r.dist.map((p, i) => [i / r.N, p]) };
  },
};
