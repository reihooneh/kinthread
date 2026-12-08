// Population genetics tools.
import { InputError } from './common.js';
import { num, pct, pval } from '../format.js';

// ---------------------------------------------------------------------------
export const hwe = {
  id: 'hwe',
  name: 'Hardy–Weinberg exact test',
  category: 'population',
  summary: 'Are genotype counts in Hardy–Weinberg proportions? Exact p-value, not a chi-square guess.',
  problem: 'Genotyping errors and inbreeding show up as departures from Hardy–Weinberg; with rare alleles the usual chi-square test is badly wrong.',
  technique: 'Exact conditional test by the Wigginton–Cutler–Abecasis recurrence',
  keywords: ['hwe', 'genotyping qc', 'allele frequency', 'heterozygosity', 'chi-square', 'inbreeding coefficient'],
  fields: [
    { key: 'AA', label: 'AA count', type: 'int', min: 0, max: 1000000, step: 1, default: 57 },
    { key: 'Aa', label: 'Aa count', type: 'int', min: 0, max: 1000000, step: 1, default: 14 },
    { key: 'aa', label: 'aa count', type: 'int', min: 0, max: 1000000, step: 1, default: 50 },
  ],
  presets: [
    { label: 'Too few heterozygotes (inbreeding or a bad assay)', values: { AA: 57, Aa: 14, aa: 50 } },
    { label: 'In equilibrium (n = 1000)', values: { AA: 360, Aa: 480, aa: 160 } },
    { label: 'Rare allele: chi-square misleads', values: { AA: 990, Aa: 8, aa: 2 } },
  ],
  compute(v, eng) {
    const n = v.AA + v.Aa + v.aa;
    if (n < 1) throw new InputError('Enter at least one genotype.');
    if (n > 1000000) throw new InputError('At most 1,000,000 genotypes.');
    if (2 * v.aa + v.Aa === 0 || 2 * v.AA + v.Aa === 0) throw new InputError('Both alleles must be present to test.');
    const out = eng.call('hwe', [v.AA, v.Aa, v.aa], 400);
    const nh = out[9];
    const dist = [];
    for (let i = 0; i < nh; i++) dist.push([out[10 + 2 * i], out[11 + 2 * i]]);
    return { p: out[0], pmid: out[1], chi2: out[2], pchi: out[3], q: out[4], F: out[5], expected: [out[6], out[7], out[8]], dist, obs: [v.AA, v.Aa, v.aa], n };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Exact p-value', value: pval(r.p), note: r.p < 0.05 ? 'departs from HWE' : 'consistent with HWE', tone: 'accent' },
        { label: 'Chi-square p-value', value: pval(r.pchi), note: `χ² = ${num(r.chi2, 3)}, 1 df` },
        { label: 'Inbreeding F', value: num(r.F, 3), note: r.F > 0 ? 'heterozygote deficit' : r.F < 0 ? 'heterozygote excess' : 'balanced' },
        { label: 'Allele a frequency', value: num(r.q, 4), note: `n = ${r.n.toLocaleString('en-AU')}` },
      ]),
      kit.charts.bars({ title: 'Heterozygote counts possible with these allele counts', labels: r.dist.map((d) => String(d[0])), values: r.dist.map((d) => d[1]), highlight: (i) => r.dist[i][0] === v.Aa, xLabel: 'number of heterozygotes', yLabel: 'probability', yFormat: (y) => pct(y, 0) }),
      kit.table({ caption: 'Observed vs expected', columns: ['Genotype', 'Observed', 'Expected under HWE'], rows: [['AA', r.obs[0], num(r.expected[0], 1)], ['Aa', r.obs[1], num(r.expected[1], 1)], ['aa', r.obs[2], num(r.expected[2], 1)]] }),
    ];
  },
  steps(r, v) {
    const na = 2 * v.aa + v.Aa;
    return [
      `Allele counts: a = 2·${v.aa} + ${v.Aa} = ${na}, A = ${2 * r.n - na}; q = ${num(r.q, 4)}.`,
      'Holding allele counts fixed, the number of heterozygotes h has P(h) ∝ 2^h n! / (n_AA! h! n_aa!).',
      'Start near the expected h and walk outwards with P(h−2) = P(h)·h(h−1) / [4(n_aa+1)(n_AA+1)], then normalise.',
      `p-value = sum of P(h) for every h no more likely than the observed ${v.Aa} = ${pval(r.p)} (mid-p ${pval(r.pmid)}).`,
      `For comparison, χ² = Σ(O − E)²/E = ${num(r.chi2, 3)} → p = ${pval(r.pchi)}.`,
    ];
  },
  method: ['P(n_Aa = h | n, n_a) = n! n_A! n_a! 2^h / [n_AA! h! n_aa! (2n)!]', 'p = Σ_{h: P(h) ≤ P(h_obs)} P(h)'],
  refs: ['Wigginton, Cutler & Abecasis (2005) A note on exact tests of Hardy–Weinberg equilibrium. Am J Hum Genet 76:887–893.'],
  limits: ['Two alleles at one locus; sample assumed random from one population.'],
  exportRows(r) { return { columns: ['heterozygotes', 'probability'], rows: r.dist }; },
  chains: [{ to: 'carrier', label: 'Use this allele frequency in Pedigree carrier risk', values: (r) => ({ q: Math.min(0.5, Math.max(0.000001, Number(r.q.toPrecision(4)))) }) }],
};

// ---------------------------------------------------------------------------
export const abo = {
  id: 'abo',
  name: 'ABO allele frequencies',
  category: 'population',
  summary: 'Recover A, B and O allele frequencies from blood-group counts, where O is hidden.',
  problem: 'Blood groups show phenotypes, not genotypes: an A person may be AA or AO, so allele frequencies cannot simply be counted.',
  technique: 'Expectation–maximisation (gene counting) with a goodness-of-fit test',
  keywords: ['em algorithm', 'blood group', 'gene counting', 'missing data', 'maximum likelihood'],
  fields: [
    { key: 'A', label: 'Group A', type: 'int', min: 0, max: 10000000, step: 1, default: 186 },
    { key: 'B', label: 'Group B', type: 'int', min: 0, max: 10000000, step: 1, default: 38 },
    { key: 'AB', label: 'Group AB', type: 'int', min: 0, max: 10000000, step: 1, default: 13 },
    { key: 'O', label: 'Group O', type: 'int', min: 0, max: 10000000, step: 1, default: 284 },
  ],
  presets: [
    { label: 'Small survey (n = 521)', values: { A: 186, B: 38, AB: 13, O: 284 } },
    { label: 'Many group B', values: { A: 300, B: 280, AB: 90, O: 330 } },
    { label: 'Mostly O', values: { A: 50, B: 20, AB: 2, O: 900 } },
  ],
  compute(v, eng) {
    if (v.A + v.B + v.AB + v.O < 1) throw new InputError('Enter at least one person.');
    const out = eng.call('abo', [v.A, v.B, v.AB, v.O], 400);
    const nt = out[11];
    return { p: out[0], q: out[1], r: out[2], iters: out[3], loglik: out[4], expected: Array.from(out.slice(5, 9)), chi2: out[9], pfit: out[10], trace: Array.from(out.slice(12, 12 + nt)), obs: [v.A, v.B, v.AB, v.O] };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Allele A', value: num(r.p, 4), tone: 'accent' },
        { label: 'Allele B', value: num(r.q, 4) },
        { label: 'Allele O', value: num(r.r, 4) },
        { label: 'Fit to HWE', value: `p = ${pval(r.pfit)}`, note: `χ² = ${num(r.chi2, 3)}, 1 df` },
      ]),
      kit.charts.line({ title: 'EM climbing the likelihood', xLabel: 'iteration', yLabel: 'log-likelihood', series: [{ name: 'log L', points: r.trace.map((y, i) => [i + 1, y]) }], xFormat: (x) => num(x, 0), yFormat: (y) => num(y, 1) }),
      kit.table({ caption: 'Observed vs fitted', columns: ['Group', 'Observed', 'Expected'], rows: ['A', 'B', 'AB', 'O'].map((g, i) => [g, r.obs[i], num(r.expected[i], 1)]) }),
    ];
  },
  steps(r) {
    return [
      'Start from p = q = r = ⅓.',
      'E-step: split group A into AA and AO in the ratio p² : 2pr (and group B likewise).',
      'M-step: count alleles: p = (2·n_AA + n_AO + n_AB) / 2n, and so on.',
      `Repeat until nothing changes: ${r.iters} iterations, log-likelihood ${num(r.loglik, 3)} (never decreases).`,
      `Goodness of fit: χ² = ${num(r.chi2, 3)} with 4 − 1 − 2 = 1 df, p = ${pval(r.pfit)}.`,
    ];
  },
  method: ['P(A) = p² + 2pr,  P(B) = q² + 2qr,  P(AB) = 2pq,  P(O) = r²', 'E[n_AA | n_A] = n_A p²/(p² + 2pr)'],
  refs: ['Dempster, Laird & Rubin (1977) Maximum likelihood from incomplete data via the EM algorithm. JRSS B 39:1–38.', 'Ceppellini, Siniscalco & Smith (1955) The estimation of gene frequencies in a random-mating population. Ann Hum Genet 20:97–115.'],
  limits: ['Ignores subgroups such as A2 and rare alleles; assumes Hardy–Weinberg proportions.'],
  exportRows(r) { return { columns: ['iteration', 'loglik'], rows: r.trace.map((y, i) => [i + 1, y]) }; },
};

// ---------------------------------------------------------------------------
const LDG = ['AABB', 'AABb', 'AAbb', 'AaBB', 'AaBb', 'Aabb', 'aaBB', 'aaBb', 'aabb'];
export const ld = {
  id: 'ld',
  name: 'Haplotypes & linkage disequilibrium',
  category: 'population',
  summary: 'Estimate haplotype frequencies and LD (D′, r²) from unphased genotypes at two loci.',
  problem: 'Genotyping gives AaBb but not whether the chromosome carries AB/ab or Ab/aB, which hides the haplotypes that LD and association studies need.',
  technique: 'EM over the phase of double heterozygotes, likelihood-ratio test for LD',
  keywords: ['linkage disequilibrium', 'phasing', 'haplotype', 'snp', 'r squared', 'd prime', 'em algorithm'],
  fields: LDG.map((g, i) => ({ key: g, label: g, type: 'int', min: 0, max: 10000000, step: 1, default: [20, 15, 3, 12, 30, 4, 2, 6, 8][i] })),
  presets: [
    { label: 'Strong LD between two SNPs', values: { AABB: 20, AABb: 15, AAbb: 3, AaBB: 12, AaBb: 30, Aabb: 4, aaBB: 2, aaBb: 6, aabb: 8 } },
    { label: 'Independent loci', values: { AABB: 36, AABb: 48, AAbb: 16, AaBB: 48, AaBb: 64, Aabb: 21, aaBB: 16, aaBb: 21, aabb: 7 } },
    { label: 'Complete LD (only AB and ab chromosomes)', values: { AABB: 25, AABb: 0, AAbb: 0, AaBB: 0, AaBb: 50, Aabb: 0, aaBB: 0, aaBb: 0, aabb: 25 } },
  ],
  compute(v, eng) {
    const c = LDG.map((g) => v[g]);
    if (c.reduce((a, b) => a + b, 0) < 1) throw new InputError('Enter at least one genotype.');
    const o = eng.call('ld', c, 32);
    return { h: Array.from(o.slice(0, 4)), pA: o[4], pB: o[5], D: o[6], Dp: o[7], r2: o[8], G: o[9], p: o[10], iters: o[11], n: o[12] };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: "D′", value: num(r.Dp, 3), note: Math.abs(r.Dp) > 0.8 ? 'strong LD' : 'weak to moderate', tone: 'accent' },
        { label: 'r²', value: num(r.r2, 3), note: 'tagging power' },
        { label: 'LD test', value: `p = ${pval(r.p)}`, note: `G = ${num(r.G, 2)}, 1 df` },
      ]),
      kit.charts.bars({ title: 'Estimated haplotype frequencies vs no LD', labels: ['AB', 'Ab', 'aB', 'ab'], values: r.h, compare: [r.pA * r.pB, r.pA * (1 - r.pB), (1 - r.pA) * r.pB, (1 - r.pA) * (1 - r.pB)], compareLabel: 'if independent', xLabel: 'haplotype', yLabel: 'frequency', yFormat: (y) => num(y, 2) }),
    ];
  },
  steps(r) {
    return [
      'Every genotype except the double heterozygote AaBb tells us its two haplotypes exactly.',
      'E-step: split AaBb into AB/ab vs Ab/aB in the ratio p_AB·p_ab : p_Ab·p_aB.',
      `M-step: recount the four haplotypes; repeat until stable (${r.iters} iterations).`,
      `D = p_AB·p_ab − p_Ab·p_aB = ${num(r.D, 4)}; D′ = D / D_max = ${num(r.Dp, 3)}; r² = D² / (p_A p_a p_B p_b) = ${num(r.r2, 3)}.`,
      `G = 2[log L(haplotypes) − log L(independent loci)] = ${num(r.G, 3)} → p = ${pval(r.p)}.`,
    ];
  },
  method: ['D = p_AB p_ab − p_Ab p_aB', "D′ = D / D_max,  r² = D² / (p_A p_a p_B p_b)"],
  refs: ['Excoffier & Slatkin (1995) Maximum-likelihood estimation of molecular haplotype frequencies in a diploid population. Mol Biol Evol 12:921–927.', 'Lewontin (1964) The interaction of selection and linkage. Genetics 49:49–67.'],
  limits: ['Two biallelic loci; assumes Hardy–Weinberg proportions of haplotype pairs.', 'EM can stop at a local optimum in rare cases; this tool starts it away from equilibrium.'],
  exportRows(r) { return { columns: ['haplotype', 'frequency'], rows: [['AB', r.h[0]], ['Ab', r.h[1]], ['aB', r.h[2]], ['ab', r.h[3]]] }; },
};

// ---------------------------------------------------------------------------
export const drift = {
  id: 'drift',
  name: 'Drift & selection simulator',
  category: 'population',
  summary: 'Watch allele frequencies wander and see how often a new variant takes over.',
  problem: 'Whether a beneficial or neutral variant spreads in a small population is a matter of chance; intuition about how much chance is usually wrong.',
  technique: 'Wright–Fisher simulation with exact binomial sampling, checked against Kimura\'s diffusion formula',
  keywords: ['genetic drift', 'natural selection', 'fixation probability', 'kimura', 'wright-fisher', 'population size'],
  fields: [
    { key: 'N', label: 'Population size N (diploid)', type: 'int', min: 2, max: 5000, step: 1, default: 50 },
    { key: 'p0', label: 'Starting frequency', type: 'number', min: 0.0001, max: 0.9999, step: 'any', default: 0.1 },
    { key: 's', label: 'Selection coefficient s', type: 'number', min: -0.5, max: 0.5, step: 'any', default: 0.02 },
    { key: 'reps', label: 'Replicate populations', type: 'int', min: 1, max: 2000, step: 1, default: 400 },
    { key: 'gens', label: 'Generations (max)', type: 'int', min: 1, max: 40000, step: 1, default: 600 },
    { key: 'seed', label: 'Random seed', type: 'int', min: 0, max: 2147483647, step: 1, default: 7 },
  ],
  presets: [
    { label: 'Small population, mild advantage', values: { N: 50, p0: 0.1, s: 0.02, reps: 400, gens: 600, seed: 7 } },
    { label: 'Neutral drift', values: { N: 100, p0: 0.5, s: 0, reps: 300, gens: 1000, seed: 3 } },
    { label: 'One new beneficial mutation', values: { N: 200, p0: 0.0025, s: 0.05, reps: 2000, gens: 2000, seed: 11 } },
  ],
  compute(v, eng) {
    if (v.reps * v.gens > 6e6) throw new InputError('Replicates × generations is limited to 6 million to keep the page responsive.');
    const start = Math.round(v.p0 * 2 * v.N);
    if (start < 1 || start >= 2 * v.N) throw new InputError(`With N = ${v.N} the starting frequency must be between 1/${2 * v.N} and ${2 * v.N - 1}/${2 * v.N}.`);
    const ntraj = Math.min(25, v.reps);
    const o = eng.call('drift', [v.N, v.p0, v.s, v.reps, v.gens, v.seed, ntraj], 10 + ntraj * 201);
    const nt = o[6], np = o[7], step = o[8];
    const traj = [];
    for (let t = 0; t < nt; t++) traj.push(Array.from(o.slice(9 + t * np, 9 + (t + 1) * np)).map((y, i) => [i * step, y]));
    return { fixed: o[0], lost: o[1], seg: o[2], tfix: o[3], kimura: o[4], se: o[5], traj, start, N: v.N };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Fixed (simulated)', value: pct(r.fixed), note: `± ${pct(1.96 * r.se)} (95%)`, tone: 'accent' },
        { label: "Kimura's prediction", value: pct(r.kimura), note: 'diffusion approximation' },
        { label: 'Lost', value: pct(r.lost), note: r.seg > 0 ? `${pct(r.seg)} still segregating` : 'all absorbed' },
        { label: 'Mean time to fixation', value: Number.isFinite(r.tfix) ? `${num(r.tfix, 0)} gen` : '—' },
      ]),
      kit.charts.line({ title: `${r.traj.length} of the populations`, xLabel: 'generation', yLabel: 'frequency', series: r.traj.map((pts, i) => ({ name: `run ${i + 1}`, points: pts, faint: true })), yMin: 0, yMax: 1, xFormat: (x) => num(x, 0), yFormat: (y) => num(y, 1) }),
    ];
  },
  steps(r, v) {
    return [
      `Start with ${r.start} copies out of 2N = ${2 * v.N}.`,
      `Selection first: p′ = p(1 + s) / (1 + ps) with s = ${v.s}.`,
      'Drift next: the next generation\'s copies are Binomial(2N, p′), sampled exactly by inversion from the mode.',
      `Repeat until fixation, loss or ${v.gens} generations, for ${v.reps} independent populations.`,
      `Kimura: u(p) = (1 − e^{−4Nsp}) / (1 − e^{−4Ns}) = ${pct(r.kimura, 2)}; simulated ${pct(r.fixed, 2)}.`,
    ];
  },
  method: ["p′ = p(1+s)/(1+ps),   k_{t+1} ~ Binomial(2N, p′)", 'u(p) = (1 − e^{−4Nsp}) / (1 − e^{−4Ns})   (neutral: u = p)'],
  refs: ['Kimura (1962) On the probability of fixation of mutant genes in a population. Genetics 47:713–719.', 'Ewens (2004) Mathematical Population Genetics I, 2nd ed.'],
  limits: ['Genic (additive) selection, constant population size, no mutation or migration.', "Kimura's formula is a diffusion approximation; small N and large s make it slightly off."],
  exportRows(r) { return { columns: ['run', 'generation', 'frequency'], rows: r.traj.flatMap((pts, i) => pts.map(([g, y]) => [i + 1, g, y])) }; },
};

// ---------------------------------------------------------------------------
export const coalescent = {
  id: 'coalescent',
  name: 'Coalescent explorer',
  category: 'population',
  summary: 'How far back do the ancestries of a DNA sample meet? Simulated genealogies with theory alongside.',
  problem: 'Interpreting genetic diversity needs the expected depth and length of the family tree of a sample, which is far from intuitive.',
  technique: "Kingman's coalescent simulated with exponential waiting times",
  keywords: ['tmrca', 'most recent common ancestor', 'genealogy', 'watterson', 'segregating sites', 'diversity'],
  fields: [
    { key: 'n', label: 'Sample size n', type: 'int', min: 2, max: 200, step: 1, default: 12 },
    { key: 'N', label: 'Population size N (diploid)', type: 'number', min: 10, max: 10000000, step: 'any', default: 10000 },
    { key: 'mu', label: 'Mutation rate per locus per generation', type: 'number', min: 0, max: 0.01, step: 'any', default: 0.00001 },
    { key: 'reps', label: 'Genealogies', type: 'int', min: 10, max: 50000, step: 1, default: 5000 },
    { key: 'seed', label: 'Random seed', type: 'int', min: 0, max: 2147483647, step: 1, default: 1 },
  ],
  presets: [
    { label: 'Human-like (N = 10,000), 12 samples', values: { n: 12, N: 10000, mu: 0.00001, reps: 5000, seed: 1 } },
    { label: 'Two sequences', values: { n: 2, N: 10000, mu: 0.00001, reps: 20000, seed: 2 } },
    { label: 'Large sample, small population', values: { n: 150, N: 500, mu: 0.0001, reps: 2000, seed: 3 } },
  ],
  compute(v, eng) {
    if (v.n * v.reps > 4e6) throw new InputError('Sample size × genealogies is limited to 4 million.');
    const o = eng.call('coalescent', [v.n, v.N, v.reps, v.mu, v.seed], 60 + 3 * v.n);
    const nb = o[7], bw = o[8];
    const hist = Array.from(o.slice(9, 9 + nb));
    const tree = [];
    for (let i = 0; i < v.n - 1; i++) tree.push([o[9 + nb + 3 * i], o[10 + nb + 3 * i], o[11 + nb + 3 * i]]);
    return { tmrca: o[0], tmrcaTheory: o[1], sd: o[2], length: o[3], lengthTheory: o[4], segsites: o[5], pOld: o[6], hist, bw, tree, n: v.n, N: v.N };
  },
  view(r, v, kit) {
    return [
      kit.stats([
        { label: 'Mean TMRCA', value: `${num(r.tmrca, 0)} gen`, note: `theory ${num(r.tmrcaTheory, 0)}`, tone: 'accent' },
        { label: 'Total tree length', value: `${num(r.length, 0)} gen`, note: `theory ${num(r.lengthTheory, 0)}` },
        { label: 'Expected mutations seen', value: num(r.segsites, 2), note: 'segregating sites E[S]' },
      ]),
      kit.charts.tree({ title: 'One simulated genealogy', merges: r.tree, n: r.n, yLabel: 'generations ago' }),
      kit.charts.bars({ title: 'Time to the most recent common ancestor', labels: r.hist.map((_, i) => num((i + 0.5) * r.bw, 0)), values: r.hist, xLabel: 'generations', yLabel: 'probability', yFormat: (y) => pct(y, 0) }),
    ];
  },
  steps(r, v) {
    return [
      `With k lineages, any pair merges at rate k(k−1)/2 per 2N generations, so the wait is exponential with mean 4N/[k(k−1)].`,
      `Go from k = ${v.n} down to 1, adding the waits (TMRCA) and k × wait (total branch length).`,
      `Theory: E[TMRCA] = 4N(1 − 1/n) = ${num(r.tmrcaTheory, 0)}; E[L] = 4N Σ 1/i = ${num(r.lengthTheory, 0)}.`,
      `Mutations fall on branches at rate μ, so E[S] = μ·E[L] = ${num(r.segsites, 3)} (Watterson).`,
    ];
  },
  method: ['T_k ~ Exp( k(k−1) / 4N )', 'E[TMRCA] = 4N(1 − 1/n),   E[L] = 4N Σ_{i=1}^{n−1} 1/i'],
  refs: ['Kingman (1982) The coalescent. Stochastic Processes and their Applications 13:235–248.', 'Watterson (1975) On the number of segregating sites. Theor Pop Biol 7:256–276.'],
  limits: ['Constant population size, random mating, no recombination within the locus.'],
  exportRows(r) { return { columns: ['tmrca_bin_mid', 'probability'], rows: r.hist.map((p, i) => [(i + 0.5) * r.bw, p]) }; },
};
