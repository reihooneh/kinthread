// DNA identity tools: relationship from shared DNA, paternity, match probability.
import { need, InputError } from './common.js';
import { parseTrio, parseProfile } from '../parse.js';
import { num, pct, oneIn, sci } from '../format.js';

export const REL_NAMES = [
  'Parent / child', 'Full siblings', 'Half siblings', 'Grandparent', 'Aunt / uncle', 'First cousins', 'Half aunt / uncle',
  'Great-grandparent', 'First cousins once removed', 'Half first cousins', 'Second cousins', 'Second cousins once removed',
  'Third cousins', 'Fourth cousins', 'Unrelated',
];

// ---------------------------------------------------------------------------
export const sharedcm = {
  id: 'sharedcm',
  name: 'Relationship from shared DNA',
  category: 'identity',
  summary: 'How are two people related, given the centimorgans and segments a DNA test says they share?',
  problem: 'Consumer DNA tests report "shared cM", but the same amount fits several relationships; people searching for family need honest probabilities, not one guess.',
  technique: 'Simulated meiosis (Haldane crossovers on 22 autosomes) and a 2-D kernel-density posterior',
  keywords: ['centimorgan', 'shared cm', 'ibd', 'dna match', 'genealogy', 'ancestry', 'segments', 'half sibling'],
  fields: [
    { key: 'cm', label: 'Shared DNA (cM)', type: 'number', min: 0, max: 4000, step: 'any', default: 880 },
    { key: 'segments', label: 'Number of segments (0 = unknown)', type: 'int', min: 0, max: 400, step: 1, default: 31 },
    { key: 'minseg', label: 'Smallest segment counted (cM)', type: 'number', min: 0, max: 30, step: 0.5, default: 7 },
    { key: 'reps', label: 'Simulated pairs per relationship', type: 'int', min: 50, max: 5000, step: 50, default: 600 },
    { key: 'seed', label: 'Random seed', type: 'int', min: 0, max: 2147483647, step: 1, default: 2026 },
  ],
  presets: [
    { label: '880 cM in 31 segments (cousin or half-aunt?)', values: { cm: 880, segments: 31, minseg: 7, reps: 600, seed: 2026 } },
    { label: '1,750 cM: half sibling, grandparent or aunt', values: { cm: 1750, segments: 52, minseg: 7, reps: 600, seed: 7 } },
    { label: '2,600 cM: full siblings', values: { cm: 2600, segments: 42, minseg: 7, reps: 600, seed: 8 } },
    { label: '95 cM in 4 segments: distant', values: { cm: 95, segments: 4, minseg: 7, reps: 600, seed: 9 } },
  ],
  compute(v, eng) {
    const o = eng.call('sharedcm', [v.cm, v.segments > 0 ? v.segments : -1, v.minseg, v.reps, v.seed, -1], 4096);
    const nrel = o[0], nb = o[1], bw = o[2];
    const rels = [];
    for (let r = 0; r < nrel; r++) {
      const b = 3 + 8 * r;
      rels.push({ name: REL_NAMES[r], post: o[b], mean: o[b + 1], lo: o[b + 2], hi: o[b + 3], segs: o[b + 4], kinship: o[b + 5], hist: Array.from(o.slice(3 + 8 * nrel + nb * r, 3 + 8 * nrel + nb * (r + 1))) });
    }
    const base = 3 + 8 * nrel + nb * nrel;
    const ns = o[base];
    const example = [];
    for (let i = 0; i < ns; i++) { const s = base + 2 + 4 * i; example.push({ chrom: o[s], start: o[s + 1], end: o[s + 2], full: o[s + 3] === 1 }); }
    const ranked = rels.map((x, i) => ({ ...x, i })).sort((a, b) => b.post - a.post);
    return { rels, ranked, nb, bw, example, exampleRel: o[base + 1], cm: v.cm };
  },
  view(r, v, kit) {
    const top = r.ranked.slice(0, 3);
    const cands = r.ranked.filter((x) => x.post > 0.01).slice(0, 6);
    return [
      kit.stats(top.map((x, i) => ({ label: i === 0 ? 'Most likely' : `Next ${i}`, value: x.name, note: pct(x.post), tone: i === 0 ? 'accent' : '' }))),
      kit.karyotype ? kit.karyotype(r.example, `Example: DNA a ${REL_NAMES[r.exampleRel].toLowerCase()} pair could share`) : null,
      kit.charts.ridges({ title: 'Simulated shared cM for the likely relationships', xLabel: 'shared cM', series: cands.map((x) => ({ name: x.name, values: x.hist })), binWidth: r.bw, marker: r.cm }),
      kit.table({ caption: 'Every relationship', columns: ['Relationship', 'Probability', 'Typical range (95%)', 'Mean cM', 'Mean segments'], rows: r.ranked.map((x) => [x.name, pct(x.post), `${num(x.lo, 0)} – ${num(x.hi, 0)}`, num(x.mean, 0), num(x.segs, 1)]) }),
    ].filter(Boolean);
  },
  steps(r, v) {
    const best = r.ranked[0];
    return [
      'For each relationship, build the family path: meioses up from one person to the common ancestor(s) and down to the other.',
      `Simulate ${v.reps} pairs per relationship: in every meiosis each autosome gets Poisson(length/100 cM) crossovers at uniform places (Haldane).`,
      `Track where both people inherited the same ancestral chromosome; keep runs of at least ${v.minseg} cM like a testing company does.`,
      'Smooth each relationship\'s cloud of (total cM, segments) with a Gaussian kernel and read off the likelihood of your numbers.',
      `Equal prior odds for every relationship; normalising gives the posterior. Top: ${best.name} at ${pct(best.post)}.`,
    ];
  },
  method: ['crossovers per chromosome ~ Poisson(L / 100 cM), positions uniform (no interference)', 'P(rel | cM, segs) ∝ KDE_rel(cM, segs)'],
  refs: ['Huff et al. (2011) Maximum-likelihood estimation of recent shared ancestry (ERSA). Genome Res 21:768–774.', 'Bettinger, The Shared cM Project (crowd-sourced ranges).', 'Haldane (1919) The combination of linkage values. J Genet 8:299–309.'],
  limits: ['Approximate sex-averaged genetic map; no crossover interference and no sex-specific maps.', 'Assumes one path of relationship and no background sharing from endogamy.', 'X-chromosome sharing is not used.'],
  exportRows(r) { return { columns: ['relationship', 'posterior', 'mean_cM', 'lo95', 'hi95', 'mean_segments', 'kinship'], rows: r.ranked.map((x) => [x.name, x.post, x.mean, x.lo, x.hi, x.segs, x.kinship]) }; },
  chains: [{ to: 'liability', label: 'Use the most likely relationship for recurrence risk', when: (r) => r.ranked[0].kinship > 0.001, values: (r) => ({ relative: 'custom', phi: r.ranked[0].kinship }) }],
};

// ---------------------------------------------------------------------------
export const paternity = {
  id: 'paternity',
  name: 'Paternity index',
  category: 'identity',
  summary: 'Weigh STR profiles for and against a claimed father, locus by locus.',
  problem: 'Parentage reports quote a combined paternity index; checking one needs the right formula for every combination of genotypes and a fair way to treat a possible mutation.',
  technique: 'Likelihood ratios per locus from Mendelian transmission, with a mutation allowance',
  keywords: ['parentage', 'str', 'forensic', 'likelihood ratio', 'cpi', 'probability of paternity', 'duo', 'trio'],
  fields: [
    { key: 'loci', label: 'Loci: name | child | mother (or -) | alleged father | allele:freq …', type: 'textarea', maxLength: 8000, rows: 7, default: '' },
    { key: 'prior', label: 'Prior probability of paternity', type: 'number', min: 0.001, max: 0.999, step: 'any', default: 0.5 },
    { key: 'mu', label: 'Mutation allowance per locus', type: 'number', min: 0, max: 0.05, step: 'any', default: 0.002 },
    { key: 'minf', label: 'Minimum allele frequency', type: 'number', min: 0.00001, max: 0.2, step: 'any', default: 0.005 },
  ],
  presets: [
    { label: 'Trio, all loci consistent (illustrative frequencies)', values: { prior: 0.5, mu: 0.002, minf: 0.005, loci:
`D3S1358 | 15 16 | 15 17 | 16 18 | 14:0.10 15:0.26 16:0.25 17:0.21 18:0.15
vWA     | 17 19 | 17 17 | 18 19 | 16:0.20 17:0.27 18:0.21 19:0.11
FGA     | 21 24 | 22 24 | 21 23 | 21:0.17 22:0.19 23:0.14 24:0.14
D8S1179 | 13 14 | 13 13 | 12 14 | 12:0.14 13:0.31 14:0.20
TH01    | 6 9.3 | 9.3 9.3 | 6 7 | 6:0.22 7:0.19 9.3:0.30` } },
    { label: 'One mismatch: exclusion or mutation?', values: { prior: 0.5, mu: 0.002, minf: 0.005, loci:
`D3S1358 | 15 16 | 15 17 | 16 18 | 15:0.26 16:0.25 17:0.21 18:0.15
vWA     | 17 19 | 17 17 | 18 19 | 17:0.27 18:0.21 19:0.11
FGA     | 21 24 | 22 24 | 20 23 | 20:0.13 21:0.17 22:0.19 23:0.14 24:0.14
TH01    | 6 9.3 | 9.3 9.3 | 6 7 | 6:0.22 7:0.19 9.3:0.30` } },
    { label: 'Duo (mother not tested)', values: { prior: 0.5, mu: 0.002, minf: 0.005, loci:
`D3S1358 | 15 16 | - | 16 18 | 15:0.26 16:0.25 18:0.15
vWA     | 17 19 | - | 18 19 | 17:0.27 18:0.21 19:0.11
D8S1179 | 13 14 | - | 12 14 | 12:0.14 13:0.31 14:0.20` } },
  ],
  compute(v, eng) {
    const loci = need(parseTrio(v.loci));
    const input = [v.prior, v.mu, v.minf, loci.length];
    for (const L of loci) {
      input.push(L.mother ? 1 : 0, L.child[0], L.child[1], ...(L.mother || [0, 0]), L.father[0], L.father[1], L.freqs.length, ...L.freqs.flat());
    }
    const o = eng.call('paternity', input, 8 + 2 * loci.length);
    return { cpi: o[0], W: o[1], excl: o[2], log10cpi: o[3], loci: loci.map((L, i) => ({ ...L, pi: o[4 + 2 * i], mutation: o[5 + 2 * i] === 1 })) };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Combined paternity index', value: r.cpi === Infinity || r.cpi > 1e6 ? `10^${num(r.log10cpi, 1)}` : num(r.cpi, 2), note: 'odds for vs against, from DNA', tone: 'accent' },
        { label: 'Probability of paternity', value: r.W > 0.9999 ? '> 99.99%' : pct(r.W, 2), note: `prior ${pct(v.prior, 0)}` },
        { label: 'Loci needing a mutation', value: String(r.excl), note: r.excl >= 2 ? 'usually reported as an exclusion' : r.excl === 1 ? 'check for a one-step mutation' : 'all consistent' },
      ]),
      kit.charts.bars({ title: 'Evidence per locus (log₁₀ PI)', labels: r.loci.map((L) => L.name), values: r.loci.map((L) => (L.pi > 0 ? Math.log10(L.pi) : -4)), xLabel: 'locus', yLabel: 'log₁₀ PI', signed: true, yFormat: (y) => num(y, 1) }),
      kit.table({ caption: 'Loci', columns: ['Locus', 'Child', 'Mother', 'Alleged father', 'PI', 'Note'], rows: r.loci.map((L) => [L.name, L.child.join(' '), L.mother ? L.mother.join(' ') : '—', L.father.join(' '), num(L.pi, 3), L.mutation ? 'needs a mutation' : '']) }),
    ];
  },
  steps(r, v) {
    return [
      'Find the allele the child must have from the father: the one the mother could not have given (either one in a duo).',
      'X = P(child | mother, alleged father): he passes each of his alleles with probability (1 − μ)/2, or a random allele with probability μ.',
      'Y = P(child | mother, random man): the paternal allele is drawn from the population frequencies.',
      'PI = X / Y per locus, e.g. 1/(2p) when he is heterozygous for the obligate allele and 1/p when homozygous.',
      `Combined PI = product over loci = ${r.cpi > 1e6 ? `10^${num(r.log10cpi, 2)}` : num(r.cpi, 3)}.`,
      `Probability of paternity W = CPI·prior / (CPI·prior + 1 − prior) = ${pct(r.W, 3)} with prior ${pct(v.prior, 0)}.`,
    ];
  },
  method: ['PI = P(C | M, AF) / P(C | M, random man)', 'W = CPI·π / [CPI·π + (1 − π)]'],
  refs: ['Evett & Weir (1998) Interpreting DNA Evidence.', 'AABB Standards for Relationship Testing Laboratories (formulae for PI).'],
  limits: ['The preset allele frequencies are illustrative, not from a population database.', 'The mutation model is a simple allowance, not a step-wise mutation model; one mismatch should be reviewed by a laboratory.', 'Educational; real casework needs accredited laboratories and validated databases.'],
  exportRows(r) { return { columns: ['locus', 'child', 'mother', 'father', 'pi', 'needs_mutation'], rows: r.loci.map((L) => [L.name, L.child.join('/'), L.mother ? L.mother.join('/') : '', L.father.join('/'), L.pi, L.mutation ? 1 : 0]) }; },
};

// ---------------------------------------------------------------------------
export const rmp = {
  id: 'rmp',
  name: 'Random match probability',
  category: 'identity',
  summary: 'How rare is a DNA profile, for a stranger or for a brother? With the NRC II θ correction.',
  problem: '"One in a billion" claims ignore population structure and relatives; a sibling is far more likely to match than a stranger.',
  technique: 'NRC II recommendation 4.2 (Balding–Nichols θ) mixed over relatives\' IBD states',
  keywords: ['forensic', 'dna profile', 'theta', 'fst', 'nrc ii', 'sibling', 'match probability', 'balding nichols'],
  fields: [
    { key: 'profile', label: 'Profile: locus | allele allele | allele:freq …', type: 'textarea', maxLength: 6000, rows: 7, default: '' },
    { key: 'theta', label: 'θ (population structure, FST)', type: 'number', min: 0, max: 0.25, step: 'any', default: 0.01 },
    { key: 'relative', label: 'Who else might match', type: 'select', default: '0', options: [
      { value: '0', label: 'Unrelated person' }, { value: '1', label: 'Full sibling' }, { value: '2', label: 'Parent or child' },
      { value: '3', label: 'Half sibling, grandparent, uncle' }, { value: '4', label: 'First cousin' },
    ] },
  ],
  presets: [
    { label: 'Five-locus profile vs a stranger', values: { theta: 0.01, relative: '0', profile:
`D3S1358 | 15 16 | 15:0.26 16:0.25
vWA     | 17 17 | 17:0.27
FGA     | 21 24 | 21:0.17 24:0.14
D8S1179 | 13 14 | 13:0.31 14:0.20
TH01    | 6 9.3 | 6:0.22 9.3:0.30` } },
    { label: 'Same profile vs a full sibling', values: { theta: 0.01, relative: '1', profile:
`D3S1358 | 15 16 | 15:0.26 16:0.25
vWA     | 17 17 | 17:0.27
FGA     | 21 24 | 21:0.17 24:0.14
D8S1179 | 13 14 | 13:0.31 14:0.20
TH01    | 6 9.3 | 6:0.22 9.3:0.30` } },
    { label: 'Isolated population (θ = 0.03)', values: { theta: 0.03, relative: '0', profile:
`D3S1358 | 15 15 | 15:0.26
vWA     | 17 18 | 17:0.27 18:0.21
FGA     | 22 24 | 22:0.19 24:0.14` } },
  ],
  compute(v, eng) {
    const loci = need(parseProfile(v.profile));
    const input = [v.theta, Number(v.relative), loci.length];
    for (const L of loci) input.push(L.p, L.q, L.a === L.b ? 1 : 0);
    const o = eng.call('rmp', input, 4 + loci.length);
    // also the theta = 0, unrelated value for comparison
    const naive = eng.call('rmp', [0, 0, loci.length, ...input.slice(3)], 4 + loci.length);
    return { p: o[0], log10: o[1], per: Array.from(o.slice(2)), naive: naive[0], loci, relative: Number(v.relative) };
  },
  view(r, v, kit) {
    const who = ['a stranger', 'a full sibling', 'a parent or child', 'a half sibling', 'a first cousin'][r.relative];
    return [
      kit.stats([
        { label: `Chance ${who} matches`, value: oneIn(r.p), note: `p = ${sci(r.p, 3)}`, tone: 'accent' },
        { label: 'Naive product (θ = 0, stranger)', value: oneIn(r.naive), note: `${num(r.p / r.naive, 1)}× more likely here` },
        { label: 'Loci', value: String(r.loci.length) },
      ]),
      kit.charts.bars({ title: 'Match probability per locus', labels: r.loci.map((L) => L.name), values: r.per, xLabel: 'locus', yLabel: 'match probability', yFormat: (y) => num(y, 2) }),
      kit.table({ caption: 'Loci', columns: ['Locus', 'Genotype', 'Frequencies', 'Match probability'], rows: r.loci.map((L, i) => [L.name, `${L.a} ${L.b}`, L.a === L.b ? num(L.p, 3) : `${num(L.p, 3)}, ${num(L.q, 3)}`, num(r.per[i], 4)]) }),
    ];
  },
  steps(r, v) {
    return [
      'Unrelated, heterozygote: 2[θ + (1−θ)p][θ + (1−θ)q] / [(1+θ)(1+2θ)]; homozygote: [2θ + (1−θ)p][3θ + (1−θ)p] / [(1+θ)(1+2θ)].',
      'A relative shares 0, 1 or 2 alleles identical by descent with probabilities k₀, k₁, k₂ (a sibling: ¼, ½, ¼).',
      'Match = k₀·(unrelated formula) + k₁·(chance the one non-shared allele matches) + k₂.',
      `Multiply across loci (independent): ${sci(r.p, 3)} = ${oneIn(r.p)}.`,
    ];
  },
  method: ['P_match = k₀ P₀ + k₁ P₁ + k₂', 'het: P₀ = 2[θ+(1−θ)p][θ+(1−θ)q] / [(1+θ)(1+2θ)]'],
  refs: ['National Research Council (1996) The Evaluation of Forensic DNA Evidence (NRC II), recommendation 4.2.', 'Balding & Nichols (1994) DNA profile match probability calculation. Forensic Sci Int 64:125–140.'],
  limits: ['The preset frequencies are illustrative.', 'Loci are treated as independent; linked loci and lab error rates are not modelled.'],
  exportRows(r) { return { columns: ['locus', 'a', 'b', 'p', 'q', 'match_probability'], rows: r.loci.map((L, i) => [L.name, L.a, L.b, L.p, L.q, r.per[i]]) }; },
};
