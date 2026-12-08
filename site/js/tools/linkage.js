// Linkage and cross tools.
import { need, InputError } from './common.js';
import { parseTestcross, parseFamilies, parseParent, parseObserved } from '../parse.js';
import { num, pct, pval, fraction } from '../format.js';

function phenoLabel(code, letters, dom) {
  const parts = [];
  for (let i = 0; i < letters.length; i++) {
    const d = code % 3; code = Math.floor(code / 3);
    const L = letters[i], l = L.toLowerCase();
    parts.push(dom[i] === 0 ? (d ? `${L}_` : `${l}${l}`) : [`${l}${l}`, `${L}${l}`, `${L}${L}`][d]);
  }
  return parts.join(' ');
}

// ---------------------------------------------------------------------------
export const cross = {
  id: 'cross',
  name: 'Cross predictor',
  category: 'linkage',
  summary: 'Exact offspring ratios for any cross of up to six genes, linked or not, with a χ² check.',
  problem: 'Punnett squares stop being practical beyond two genes, and they ignore linkage, which is exactly where real crosses get interesting.',
  technique: 'Exact gamete enumeration along the chromosome (no interference) and convolution of the two parents',
  keywords: ['punnett', 'mendel', 'dihybrid', 'trihybrid', 'chi-square', 'testcross', 'linkage', 'ratio'],
  fields: [
    { key: 'p1', label: 'Parent 1 haplotypes', type: 'text', maxLength: 13, default: 'AB/ab', help: 'Uppercase = dominant allele, e.g. AbC/aBc' },
    { key: 'p2', label: 'Parent 2 haplotypes', type: 'text', maxLength: 13, default: 'AB/ab' },
    { key: 'dominance', label: 'Dominance per gene (C complete, I incomplete)', type: 'text', maxLength: 6, default: 'CC' },
    { key: 'r', label: 'Recombination fractions between neighbours', type: 'text', maxLength: 60, default: '0.5', help: '0.5 = unlinked; one value per gap, e.g. 0.1 0.5' },
    { key: 'observed', label: 'Observed offspring (optional): phenotype then count', type: 'textarea', maxLength: 6000, rows: 5, default: '' },
  ],
  presets: [
    { label: "Mendel's dihybrid (9:3:3:1) with his peas", values: { p1: 'RY/ry', p2: 'RY/ry', dominance: 'CC', r: '0.5', observed: 'R Y 315\nR y 108\nr Y 101\nr y 32' } },
    { label: 'Linked testcross (r = 0.17)', values: { p1: 'PL/pl', p2: 'pl/pl', dominance: 'CC', r: '0.17', observed: 'P L 284\nP l 21\np L 21\np l 55' } },
    { label: 'Snapdragon colour (incomplete) × height', values: { p1: 'RT/rt', p2: 'RT/rt', dominance: 'IC', r: '0.5', observed: '' } },
    { label: 'Three linked genes', values: { p1: 'ABC/abc', p2: 'abc/abc', dominance: 'CCC', r: '0.1 0.2', observed: '' } },
  ],
  parse(v) {
    const a = need(parseParent(v.p1, 'Parent 1'));
    const b = need(parseParent(v.p2, 'Parent 2'));
    if (a.letters.join('') !== b.letters.join('')) throw new InputError('Both parents need the same genes in the same order.');
    const L = a.letters.length;
    const dom = [...v.dominance.trim().toUpperCase()].map((c) => (c === 'C' ? 0 : c === 'I' ? 1 : -1));
    if (dom.length !== L || dom.includes(-1)) throw new InputError(`Give one dominance letter (C or I) per gene: ${L} needed.`);
    const r = L === 1 ? [] : v.r.trim().split(/[\s,;]+/).map(Number);
    if (L > 1 && (r.length !== L - 1 || r.some((x) => !(x >= 0 && x <= 0.5)))) throw new InputError(`Give ${L - 1} recombination fraction(s) between 0 and 0.5.`);
    const obs = need(parseObserved(v.observed, a.letters, dom));
    return { a, b, L, dom, r, obs };
  },
  compute(v, eng) {
    const { a, b, L, dom, r, obs } = cross.parse(v);
    const input = [L, ...dom, ...r, ...a.haps[0], ...a.haps[1], ...b.haps[0], ...b.haps[1], obs.length, ...obs.flat()];
    const o = eng.call('cross', input, 2 * 729 + 8);
    const nc = o[0];
    const classes = [];
    for (let i = 0; i < nc; i++) classes.push({ code: o[1 + 2 * i], p: o[2 + 2 * i], label: phenoLabel(o[1 + 2 * i], a.letters, dom) });
    classes.sort((x, y) => y.p - x.p);
    const total = obs.reduce((s, x) => s + x[1], 0);
    const obsMap = new Map(); for (const [c, n] of obs) obsMap.set(c, (obsMap.get(c) || 0) + n);
    for (const c of classes) c.observed = obsMap.get(c.code) ?? (obs.length ? 0 : null);
    const minP = Math.min(...classes.map((c) => c.p));
    const ratio = classes.map((c) => c.p / minP);
    const clean = ratio.every((x) => Math.abs(x - Math.round(x)) < 1e-6) ? ratio.map(Math.round) : null;
    return { classes, chi2: o[1 + 2 * nc], df: o[2 + 2 * nc], p: o[3 + 2 * nc], total, ratio: clean, letters: a.letters };
  },
  view(r, v, kit) {
    const tiles = [
      { label: 'Phenotype classes', value: String(r.classes.length), tone: 'accent' },
      { label: 'Ratio', value: r.ratio && r.ratio.length <= 8 ? r.ratio.join(' : ') : 'see table', note: r.ratio ? 'whole-number ratio' : 'linkage breaks simple ratios' },
    ];
    if (r.chi2 >= 0) tiles.push({ label: 'χ² goodness of fit', value: r.chi2 === Infinity ? 'impossible class seen' : `p = ${pval(r.p)}`, note: r.chi2 === Infinity ? '' : `χ² = ${num(r.chi2, 3)}, ${r.df} df` });
    const show = r.classes.slice(0, 24);
    return [
      kit.stats(tiles),
      kit.charts.bars({ title: 'Expected offspring phenotypes', labels: show.map((c) => c.label), values: show.map((c) => c.p), compare: r.total ? show.map((c) => (c.observed ?? 0) / r.total) : null, compareLabel: 'observed', xLabel: 'phenotype', yLabel: 'proportion', yFormat: (y) => pct(y, 0), rotate: show.length > 6 }),
      kit.table({ caption: 'All classes', columns: ['Phenotype', 'Probability', 'As fraction', ...(r.total ? ['Expected', 'Observed'] : [])], rows: r.classes.map((c) => [c.label, pct(c.p, 2), fraction(c.p, 4096) || '—', ...(r.total ? [num(c.p * r.total, 1), c.observed] : [])]) }),
    ];
  },
  steps(r, v) {
    return [
      'Each parent makes gametes by walking along its chromosome: start on either haplotype (½ each), switch at each gap with probability r.',
      `That gives every gamete's probability exactly (2^${r.letters.length} paths per parent).`,
      'Every pair of gametes makes a zygote; its phenotype follows the dominance of each gene.',
      'Probabilities of equal phenotypes are added up; whole-number ratios appear when genes are unlinked.',
      r.chi2 >= 0 ? `χ² = Σ(O − E)²/E = ${num(r.chi2, 3)} with ${r.df} df gives p = ${pval(r.p)}.` : 'Add observed counts to test a real cross against the prediction.',
    ];
  },
  method: ['P(gamete) = ½ Π_i [r_i if the path switches at gap i, else 1 − r_i]', 'P(phenotype) = Σ_{gametes g, h giving it} P₁(g) P₂(h)'],
  refs: ['Mendel (1866) Versuche über Pflanzen-Hybriden.', 'Griffiths et al. Introduction to Genetic Analysis, ch. 3–4.'],
  limits: ['No crossover interference (independent gaps); no sex linkage or lethality.', 'Up to six genes.'],
  exportRows(r) { return { columns: ['phenotype', 'probability', 'observed'], rows: r.classes.map((c) => [c.label, c.p, c.observed ?? '']) }; },
};

// ---------------------------------------------------------------------------
export const threepoint = {
  id: 'threepoint',
  name: 'Three-point mapping',
  category: 'linkage',
  summary: 'Gene order, map distances and interference from a three-point testcross.',
  problem: 'The classic way to map genes on a chromosome is error-prone by hand: you must spot the parental and double-crossover classes, find the middle gene and count recombinants per interval.',
  technique: 'Reciprocal-class pairing, recombinant counting and Haldane/Kosambi map functions',
  keywords: ['gene mapping', 'testcross', 'double crossover', 'interference', 'coefficient of coincidence', 'centimorgan', 'drosophila'],
  fields: [
    { key: 'classes', label: 'Progeny classes (one per line)', type: 'textarea', maxLength: 600, rows: 8, default: '' },
  ],
  presets: [
    { label: 'Textbook cross (A-B-C)', values: { classes: 'ABC 390\nabc 374\naBC 27\nAbc 30\nABc 81\nabC 79\nAbC 5\naBc 4' } },
    { label: 'Middle gene hidden (order is not alphabetical)', values: { classes: 'VPB 1779\nvpb 1654\nVpb 252\nvPB 241\nVPb 131\nvpB 118\nVpB 13\nvPb 9' } },
    { label: 'Strong interference', values: { classes: 'XYZ 420\nxyz 410\nXyz 60\nxYZ 55\nXYz 30\nxyZ 24\nXyZ 1\nxYz 0' } },
  ],
  compute(v, eng) {
    const { counts, letters } = need(parseTestcross(v.classes));
    if (counts.reduce((a, b) => a + b, 0) < 1) throw new InputError('Enter some progeny.');
    const o = eng.call('threepoint', counts, 32);
    const bits = (i) => letters.map((L, k) => (((i >> (2 - k)) & 1) ? L : L.toLowerCase())).join('');
    const mid = o[2];
    const outer = [0, 1, 2].filter((k) => k !== mid);
    const order = [letters[outer[0]], letters[mid], letters[outer[1]]];
    // positional pairs (0,1), (0,2), (1,2) -> RF and its standard error
    const rf = { '01': o[3], '02': o[4], '12': o[5] }, se = { '01': o[6], '02': o[7], '12': o[8] };
    const key = (x, y) => [x, y].sort().join('');
    const leftKey = key(outer[0], mid), rightKey = key(mid, outer[1]);
    return { letters, counts, parental: bits(o[0]), dco: bits(o[1]), order,
      left: { rf: rf[leftKey], se: se[leftKey], h: o[9], k: o[10] }, right: { rf: rf[rightKey], se: se[rightKey], h: o[11], k: o[12] },
      expDco: o[13], obsDco: o[14], coc: o[15], interference: o[16], n: o[17] };
  },
  view(r, v, kit) {
    const { left, right } = r;
    return [
      kit.stats([
        { label: 'Gene order', value: r.order.join(' — '), note: `${r.order[1]} is in the middle`, tone: 'accent' },
        { label: `${r.order[0]}–${r.order[1]}`, value: `${num(left.rf * 100, 1)} cM`, note: `RF ${num(left.rf, 3)} ± ${num(left.se, 3)}` },
        { label: `${r.order[1]}–${r.order[2]}`, value: `${num(right.rf * 100, 1)} cM`, note: `RF ${num(right.rf, 3)} ± ${num(right.se, 3)}` },
        { label: 'Interference', value: num(r.interference, 2), note: `coincidence ${num(r.coc, 2)}` },
      ]),
      kit.charts.map({ title: 'Linkage map', loci: [{ name: r.order[0], pos: 0 }, { name: r.order[1], pos: left.rf * 100 }, { name: r.order[2], pos: (left.rf + right.rf) * 100 }], unit: 'cM' }),
      kit.table({ caption: 'Map distances by map function', columns: ['Interval', 'RF', 'Raw cM (100·RF)', 'Haldane cM', 'Kosambi cM'], rows: [
        [`${r.order[0]}–${r.order[1]}`, num(left.rf, 4), num(left.rf * 100, 2), num(r.left.h, 2), num(r.left.k, 2)],
        [`${r.order[1]}–${r.order[2]}`, num(right.rf, 4), num(right.rf * 100, 2), num(r.right.h, 2), num(r.right.k, 2)],
      ] }),
    ];
  },
  steps(r) {
    return [
      'Pair each class with its reciprocal (all three alleles switched).',
      `The biggest pair is parental (${r.parental} and its reciprocal); the smallest is the double crossovers (${r.dco} and its reciprocal).`,
      `Comparing them, only one gene has switched: ${r.order[1]}, which must sit in the middle.`,
      'For each pair of genes, recombinants are the progeny whose two alleles are not in a parental combination; RF = recombinants / total.',
      `Double crossovers expected if crossovers were independent: RF₁ × RF₂ × n = ${num(r.expDco, 1)}; observed ${r.obsDco}.`,
      `Coefficient of coincidence = ${num(r.coc, 3)}; interference = 1 − c = ${num(r.interference, 3)}.`,
    ];
  },
  method: ['RF(x,y) = (# progeny recombinant between x and y) / n', 'c = observed DCO / (RF₁ RF₂ n),   I = 1 − c', 'Haldane d = −½ ln(1 − 2r) M,   Kosambi d = ¼ ln[(1 + 2r)/(1 − 2r)] M'],
  refs: ['Sturtevant (1913) The linear arrangement of six sex-linked factors in Drosophila. J Exp Zool 14:43–59.', 'Kosambi (1944) The estimation of map distances from recombination values. Ann Eugen 12:172–175.'],
  limits: ['Needs all eight classes from a testcross to a full recessive; very small counts make the order uncertain.'],
  exportRows(r) {
    return { columns: ['interval', 'rf', 'se', 'haldane_cM', 'kosambi_cM'], rows: [
      [`${r.order[0]}-${r.order[1]}`, r.left.rf, r.left.se, r.left.h, r.left.k],
      [`${r.order[1]}-${r.order[2]}`, r.right.rf, r.right.se, r.right.h, r.right.k]] };
  },
  chains: [{ to: 'cross', label: 'Predict a cross with these distances', values: (r) => {
    const r1 = r.left.rf, r2 = r.right.rf;
    const up = r.order.join(''), low = up.toLowerCase();
    return { p1: `${up}/${low}`, p2: `${low}/${low}`, dominance: 'CCC', r: `${Math.min(0.5, Number(r1.toFixed(4)))} ${Math.min(0.5, Number(r2.toFixed(4)))}`, observed: '' };
  } }],
};

// ---------------------------------------------------------------------------
export const lod = {
  id: 'lod',
  name: 'LOD score linkage',
  category: 'linkage',
  summary: 'Is a disease gene linked to a marker? Combine families into a LOD curve with a support interval.',
  problem: 'Linkage evidence from separate families has to be combined on one scale, and families where the phase is unknown contribute less; doing this by hand is slow.',
  technique: 'Likelihood ratio in log₁₀ units, golden-section maximisation and a 1-LOD support interval',
  keywords: ['linkage analysis', 'morton', 'lod 3', 'recombination fraction', 'theta', 'phase', 'family study'],
  fields: [
    { key: 'families', label: 'Families: recombinants meioses known|unknown', type: 'textarea', maxLength: 6000, rows: 6, default: '' },
  ],
  presets: [
    { label: 'Five phase-known families', values: { families: '0 6 known\n1 8 known\n0 5 known\n1 7 known\n0 4 known' } },
    { label: 'Phase unknown: same counts, weaker evidence', values: { families: '0 6 unknown\n1 8 unknown\n0 5 unknown\n1 7 unknown\n0 4 unknown' } },
    { label: 'Unlinked marker', values: { families: '4 9 known\n5 8 known\n3 7 known' } },
  ],
  compute(v, eng) {
    const fams = need(parseFamilies(v.families));
    const o = eng.call('lod', [fams.length, ...fams.flatMap((f) => [f.k, f.m, f.known ? 1 : 0])], 64 + fams.length);
    return { theta: o[0], max: o[1], lo: o[2], hi: o[3], haldane: o[4], kosambi: o[5], curve: Array.from(o.slice(6, 57)), perFamily: Array.from(o.slice(57, 57 + fams.length)), fams };
  },
  view(r, v, kit) {
    const verdict = r.max >= 3 ? 'significant linkage (≥ 3)' : r.max <= -2 ? 'linkage excluded here' : 'inconclusive';
    return [
      kit.stats([
        { label: 'Maximum LOD', value: num(r.max, 2), note: verdict, tone: 'accent' },
        { label: 'Best θ', value: num(r.theta, 3), note: `≈ ${num(r.kosambi, 1)} cM (Kosambi)` },
        { label: '1-LOD support interval', value: `${num(r.lo, 3)} – ${num(r.hi, 3)}` },
      ]),
      kit.charts.line({ title: 'LOD score curve', xLabel: 'recombination fraction θ', yLabel: 'LOD', series: [{ name: 'LOD', points: r.curve.map((y, i) => [i / 100, y]).filter(([, y]) => y > -6) }], markers: [{ x: r.theta, y: r.max, label: num(r.max, 2) }], baseline: { y: 3, label: 'LOD 3' }, xFormat: (x) => num(x, 2), yFormat: (y) => num(y, 1) }),
      kit.table({ caption: 'Families at the best θ', columns: ['Family', 'Recombinants', 'Meioses', 'Phase', 'LOD'], rows: r.fams.map((f, i) => [i + 1, f.k, f.m, f.known ? 'known' : 'unknown', num(r.perFamily[i], 3)]) }),
    ];
  },
  steps(r) {
    return [
      'For a phase-known family with k recombinants in m meioses: L(θ) = θ^k (1 − θ)^{m−k}.',
      'Phase unknown: average both phases, L(θ) = ½[θ^k(1−θ)^{m−k} + θ^{m−k}(1−θ)^k].',
      'LOD(θ) = log₁₀ L(θ) − log₁₀ L(½), summed over families (independent evidence adds).',
      `Grid search then golden-section refinement: θ̂ = ${num(r.theta, 4)}, LOD = ${num(r.max, 3)}.`,
      `The 1-LOD drop either side gives the support interval ${num(r.lo, 3)}–${num(r.hi, 3)}.`,
    ];
  },
  method: ['LOD(θ) = Σ_families log₁₀ [ L_f(θ) / L_f(½) ]', 'LOD ≥ 3 ⇒ odds 1000 : 1 for linkage (Morton 1955)'],
  refs: ['Morton (1955) Sequential tests for the detection of linkage. Am J Hum Genet 7:277–318.', 'Ott (1999) Analysis of Human Genetic Linkage, 3rd ed.'],
  limits: ['Fully informative meioses; real families need full pedigree likelihoods (e.g. Elston–Stewart).'],
  exportRows(r) { return { columns: ['theta', 'lod'], rows: r.curve.map((y, i) => [i / 100, y]) }; },
};
