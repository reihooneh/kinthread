# How Kinthread works

This guide walks through the design, the files and the idea behind every tool, in plain language. Start with **"Pedigree carrier risk"** below: it is the heart of the engine and the best example of exact probabilistic inference.

## 1. Architecture in one picture

```
 form / shared link ──► schema.js (validate, bound) ──► tools/<category>.js  compute()
                                                            │  packs numbers
                                                            ▼
                                     engine.js  call("carrier", [...], cap)
                                                            │  copies into wasm memory
                                                            ▼
                         kinthread.wasm (C++20, no imports): kt_carrier(in, n, out, cap)
                                                            │  flat doubles back
                                                            ▼
                          tools/<category>.js  view() → stats, SVG charts, tables, steps
```

Three layers, each with one job:

1. **Core engine (C++20 → WebAssembly).** All the maths. It has its own `exp`, `log`, `lgamma`, normal distribution, incomplete gamma, bivariate normal, a seeded random number generator and a bump-allocator arena, so the WebAssembly module imports nothing at all.
2. **Tool definitions (JavaScript).** Each tool is a plain object: input fields with bounds, presets, `compute` (pack → engine → unpack), `view` (DOM), `steps` (worked explanation), method, references, limits, export rows and chains to other tools. They are pure enough to run in Node, which is how the test suite runs every preset through the real engine.
3. **UI shell.** Router, sidebar, search, the generic tool page, charts and the three.js centrepiece. One renderer draws all fifteen tool pages from their definitions, so adding a tool means adding one object.

### The uniform ABI

Every engine function has the same signature:

```cpp
int kt_tool(const double* in, int n, double* out, int cap);  // returns count, or a negative error
```

Error codes are shared with JavaScript (`ERR_INPUT`, `ERR_CAPACITY`, `ERR_MEMORY`, `ERR_LOOPY`, `ERR_IMPOSSIBLE`) and turned into friendly messages in `engine.js`. A single ABI keeps the bridge to one function and lets the native test binary call exactly the same code as the browser.

## 2. File tour

| Path | What it does |
|---|---|
| `core/include/kt_math.hpp` | Freestanding special functions, each tested against libc or closed forms |
| `core/include/kt_core.hpp`, `core/src/core.cpp` | Arena, xoshiro256** RNG, exact binomial and Poisson samplers, heap sort, JS buffer exports |
| `core/tools/pedigree.cpp` | Pedigree validation and topological sort, kinship recursion, variable elimination |
| `core/tools/ibd.cpp` | Meiosis simulator on 22 autosomes, IBD sweep, kernel-density posterior |
| `core/tools/population.cpp` | HWE exact test, ABO EM, LD EM, Wright–Fisher drift, coalescent, heteroplasmy chain |
| `core/tools/linkage.cpp` | Map functions, three-point analysis, LOD scores, multi-locus cross |
| `core/tools/identity.cpp` | Paternity index, NRC II match probability, liability threshold |
| `core/tests/*.cpp` | 35 native tests incl. brute-force enumeration and fuzzing under ASan/UBSan |
| `site/js/engine.js` | Loads the wasm, one `call()` |
| `site/js/schema.js` | Validates form values and shared-link state; base64url state codec |
| `site/js/parse.js` | Bounded parsers for pedigrees, STR loci, testcross classes, haplotypes |
| `site/js/tools/*.js` | The fifteen tool definitions, grouped by category; `index.js` is the registry |
| `site/js/charts.js`, `pedigree-view.js` | SVG charts and the pedigree drawing |
| `site/js/karyotype3d.js` | three.js crown of 22 chromosome pairs (instanced meshes) |
| `site/js/app.js`, `ui.js` | Router, hub, search, generic tool page, export, toasts |
| `tests/*.test.js` | Node tests: every tool and preset, chains, hostile input, timing budgets |
| `e2e/*.spec.js` | Playwright: layout audit at 390/820/1440 px and platform features |

## 3. Key concepts, tool by tool

### Pedigree carrier risk (start here)
Give every person a variable *g* = number of variant copies (0, 1, 2). The joint probability of the family factorises: founders follow Hardy–Weinberg, children depend on their parents through Mendelian transmission (an X-linked son only through his mother), and each status or carrier test multiplies in a likelihood. To get one person's posterior we must sum every other variable out. Doing that naïvely is 3ⁿ terms; **variable elimination** sums variables out one at a time, always picking the variable whose neighbourhood is smallest, and multiplies only the factors that mention it. For a tree-like family the factors stay tiny, so 64 people take milliseconds. Each new factor is divided by its maximum and the scale kept in log space, so long pedigrees never underflow. The test suite checks every marginal against explicit enumeration of all 3¹⁰ genotype vectors.
*Ref:* Lauritzen & Sheehan (2003) *Statistical Science* 18:489.

### Kinship & inbreeding
The kinship coefficient φ(i, j) is the chance that an allele picked from *i* and one from *j* at the same locus are identical by descent. Sort people so parents come first; then φ(i,i) = ½(1 + F_i) and φ(i,j) = ½[φ(father_i, j) + φ(mother_i, j)]. One pass fills the whole matrix, loops and double relationships included. *Ref:* Lange, *Mathematical and Statistical Methods for Genetic Analysis*.

### Recurrence risk (liability threshold)
Imagine an invisible normal "liability"; people above a threshold T are affected, with T set so the prevalence is K. Relatives' liabilities correlate by ρ = 2φh². The risk to a relative of an affected person is P(both above T)/K, a bivariate normal integral, computed by Gauss–Legendre quadrature over the conditional normal. Bisection inverts it to estimate heritability from an observed risk. *Ref:* Falconer (1965).

### Mitochondrial bottleneck
Only a few mitochondrial DNA "units" make it into each egg. Model each bottleneck round as sampling N units binomially from the current mutant fraction: a Wright–Fisher Markov chain on 0…N, solved exactly by repeated matrix–vector products. Its variance is exactly h₀(1−h₀)[1−(1−1/N)ᵗ], which the tests confirm; inverting that formula with siblings' sample variance estimates N. *Ref:* Wonnapinij, Chinnery & Samuels (2008).

### Relationship from shared DNA
For each candidate relationship the engine builds the path through the common ancestor(s), labels the ancestors' chromosomes, and simulates every meiosis on 22 autosomes (crossovers as a Poisson process, the Haldane model). Sweeping the two descendants' four haplotypes together finds the stretches where they carry the same ancestral label: the identical-by-descent segments. Hundreds of simulated pairs per relationship give a cloud of (total cM, segments); a Gaussian kernel density turns your numbers into a likelihood for each relationship, and normalising gives the posterior. The tests check that mean sharing equals (1 − k₀) × genome length for every relationship. *Ref:* Huff et al. (2011) ERSA.

### Paternity index
PI = P(child's genotype | mother, alleged father) / P(child's genotype | mother, random man). The code computes both probabilities generically from transmission, which reproduces the textbook special cases (1/(2p), 1/p, 1/(4p) for a duo) without a lookup table, and adds a simple mutation allowance so one mismatch isn't automatically an exclusion. *Ref:* Evett & Weir (1998).

### Random match probability
NRC II recommendation 4.2 corrects genotype frequencies for population structure with θ. Relatives are a mixture over how many alleles they share by descent (k₀, k₁, k₂): a sibling matches with probability ¼·P₀ + ½·P₁ + ¼. *Ref:* NRC (1996), Balding & Nichols (1994).

### Hardy–Weinberg exact test
Holding allele counts fixed, the number of heterozygotes has an exact distribution. Starting at its mode and walking outwards with a ratio recurrence gives every probability in O(n) without factorials; the p-value sums all outcomes no likelier than the one observed. *Ref:* Wigginton, Cutler & Abecasis (2005).

### ABO allele frequencies (EM)
Group A could be AA or AO. The E-step splits it in proportion p² : 2pr; the M-step counts alleles. Repeating never lowers the likelihood (the tests check that), and converges to the maximum. *Ref:* Dempster, Laird & Rubin (1977).

### Haplotypes & LD
Only double heterozygotes have unknown phase. EM splits them between AB/ab and Ab/aB in proportion to current haplotype frequencies; D, D′ and r² follow, and a likelihood-ratio test compares against independent loci. *Ref:* Excoffier & Slatkin (1995).

### Drift & selection
Each generation: selection shifts p, then 2N copies are drawn binomially. The binomial sampler is exact (inversion searching outwards from the mode, O(√npq)). Fixation frequencies are compared with Kimura's u(p) = (1 − e^{−4Nsp})/(1 − e^{−4Ns}). *Ref:* Kimura (1962).

### Coalescent explorer
Trace a sample back in time: with k lineages the next merge comes after an exponential wait with rate k(k−1)/(4N). Summing gives the time to the most recent common ancestor and the total branch length, matched against 4N(1 − 1/n) and 4N Σ1/i. *Ref:* Kingman (1982).

### Cross predictor
A gamete is a walk along the chromosome: start on either haplotype, switch at each gap with the recombination fraction. Enumerating all 2ᴸ walks gives exact gamete probabilities; pairing both parents' gametes and applying dominance gives every phenotype class, plus a χ² test against observed counts. *Ref:* Griffiths et al., *Introduction to Genetic Analysis*.

### Three-point mapping
Pair each progeny class with its reciprocal. The largest pair is parental, the smallest is the double crossovers, and the one gene whose allele differs between them is in the middle. Counting recombinants per pair of genes gives distances; observed ÷ expected double crossovers gives the coefficient of coincidence. *Ref:* Sturtevant (1913).

### LOD score linkage
For each family, the likelihood of its recombinants at θ divided by the likelihood at θ = ½, in log₁₀ units; families add. Phase-unknown families average both phases. Golden-section search finds the peak and bisection the 1-LOD support interval. *Ref:* Morton (1955).

## 4. Trade-offs

- **Exact where it is cheap, simulation where it is not.** Pedigrees, HWE, EM, crosses and the heteroplasmy chain are exact. Shared DNA, drift and the coalescent are simulated, because their exact distributions are intractable or unhelpful; each simulation is checked against the theory it should reproduce.
- **No libc.** Writing my own `exp`/`log`/`lgamma` cost a day but makes the module tiny (≈60 KB), import-free and deterministic across browsers. The trade-off is that every special function needs its own tests.
- **One flat ABI.** Doubles in, doubles out keeps the bridge trivial and testable, at the price of manual packing in each tool definition.
- **Main thread.** The largest valid inputs take about a second (5,000 simulated pairs per relationship). A Web Worker is on the roadmap; for now the input bounds keep every tool responsive.
- **Hand-drawn SVG charts** instead of a charting library: full control over where every label goes (the layout tests demand it) and no dependencies.

## 5. Interview questions

1. **Why variable elimination rather than enumerating genotypes?** Enumeration is 3ⁿ; elimination costs about n·3^(w+1) where w is the width of the elimination order. Family trees are nearly trees, so w is 2–4 and 64 people take milliseconds. Loops from cousin marriages raise w; the engine refuses (ERR_LOOPY) rather than allocate an enormous table.
2. **How do you stop long pedigrees from underflowing?** After each elimination step the new factor is divided by its maximum and the log of that scale is accumulated; the likelihood is reported in log₁₀.
3. **How do you know the DNA-match simulator is right?** Theory says mean sharing equals P(IBD ≥ 1) × genome length: 100% for parent–child, 75% for full siblings, 25% for first cousins. Tests check each within Monte Carlo error, and parent–child exactly.
4. **Why compute the HWE p-value with a recurrence?** Factorials of a million overflow; the ratio between neighbouring heterozygote counts is a simple fraction, so walking from the mode keeps everything near 1 and is O(n).
5. **How are shared links made safe?** The state is base64url JSON; decoding rejects anything that is not a flat object of strings and numbers, then the same schema validator as the form bounds every field, and the engine validates again. Text is only ever inserted with `textContent`.

## 6. Three extension ideas

1. **Elston–Stewart LOD scores** on the existing pedigree engine: add marker genotypes as a second variable per person and compute linkage likelihoods in real families.
2. **Polygenic risk + family history:** combine a polygenic score with the liability-threshold model so a relative's risk reflects both.
3. **GEDCOM import** so genealogists can load a family tree and see kinship and expected shared cM for every pair at once.
