# Kinthread 🧬

**An open genetics lab in the browser: fifteen heredity tools on one exact-inference engine written in C++ and compiled to WebAssembly.**

[![CI](https://github.com/reihooneh/kinthread/actions/workflows/ci.yml/badge.svg)](https://github.com/reihooneh/kinthread/actions/workflows/ci.yml)
[![Live demo](https://img.shields.io/badge/demo-live-b52e66)](https://reihooneh.github.io/kinthread/)
![C++20 → WebAssembly](https://img.shields.io/badge/core-C%2B%2B20%20%E2%86%92%20WebAssembly-3a48a3)
![No imports](https://img.shields.io/badge/wasm%20imports-0-13777f)
![Tools](https://img.shields.io/badge/tools-15-c97a12)
[![MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

**Live:** https://reihooneh.github.io/kinthread/

![Kinthread hub with the 3D karyotype](docs/hub.png)

Kinthread does the maths that genetic counsellors, genetics students and family-history researchers usually do by hand or across a dozen scattered calculators: the chance that a relative carries a variant, how two DNA matches are related, whether a paternity report adds up, whether genotype counts are in Hardy–Weinberg equilibrium, where three genes sit on a chromosome. Every tool shows its inputs, the result, the method, worked steps and its limits, and every one is tested against a closed-form answer or an independent brute-force method.

## Why I built this

I study Computer Science alongside Health/Medicine. Genetics is full of calculations that are simple to state and easy to get wrong: a Bayes table for a carrier risk with a negative test and two healthy sons, a 1-LOD support interval, a three-point cross where the middle gene isn't the one you expected. The free calculators online each solve one textbook case with one formula. I wanted one lab where the *same engine* answers all of these questions exactly, where results flow from one tool into the next, and where nothing a family types ever leaves their own browser.

## The tools

| Category | Tool | Problem it solves | Technique |
|---|---|---|---|
| **Family risk** | [Pedigree carrier risk](https://reihooneh.github.io/kinthread/#/t/carrier) | Exact chance each relative carries a variant, from a family tree with statuses, carrier tests and reduced penetrance | Bayesian network over genotypes, exact **variable elimination** with rescaling |
| | [Kinship & inbreeding](https://reihooneh.github.io/kinthread/#/t/kinship) | How related any two people are, including double and inbred relationships | Tabular kinship recursion over a topologically sorted pedigree |
| | [Recurrence risk](https://reihooneh.github.io/kinthread/#/t/liability) | Risk to relatives for multifactorial conditions; or heritability from an observed risk | Falconer's liability-threshold model, bivariate-normal integration, bisection |
| | [Mitochondrial bottleneck](https://reihooneh.github.io/kinthread/#/t/mito) | Spread of a mother's heteroplasmy among her children; bottleneck size from siblings | Exact Wright–Fisher Markov chain; method-of-moments estimate with χ² interval |
| **DNA identity** | [Relationship from shared DNA](https://reihooneh.github.io/kinthread/#/t/sharedcm) | Which of 15 relationships fit a DNA match's shared cM and segment count | Simulated meiosis (Haldane crossovers, 22 autosomes) + 2-D kernel-density posterior |
| | [Paternity index](https://reihooneh.github.io/kinthread/#/t/paternity) | Checks a parentage report locus by locus, trio or duo, with a mutation allowance | Mendelian likelihood ratios, combined PI, posterior probability |
| | [Random match probability](https://reihooneh.github.io/kinthread/#/t/rmp) | How rare a profile is for a stranger vs a sibling or cousin | NRC II θ correction (Balding–Nichols) mixed over IBD states |
| **Populations** | [Hardy–Weinberg exact test](https://reihooneh.github.io/kinthread/#/t/hwe) | Genotype QC and inbreeding signals where χ² is unreliable | Wigginton–Cutler–Abecasis exact recurrence |
| | [ABO allele frequencies](https://reihooneh.github.io/kinthread/#/t/abo) | Allele frequencies when phenotypes hide genotypes | EM gene counting, goodness of fit |
| | [Haplotypes & LD](https://reihooneh.github.io/kinthread/#/t/ld) | Haplotype frequencies, D′ and r² from unphased genotypes | EM over double-heterozygote phase, likelihood-ratio test |
| | [Drift & selection](https://reihooneh.github.io/kinthread/#/t/drift) | How often a variant fixes in a small population | Wright–Fisher simulation with exact binomial sampling vs Kimura's formula |
| | [Coalescent explorer](https://reihooneh.github.io/kinthread/#/t/coalescent) | Depth and length of a sample's genealogy; expected diversity | Kingman coalescent simulation vs closed-form expectations |
| **Crosses & mapping** | [Cross predictor](https://reihooneh.github.io/kinthread/#/t/cross) | Exact offspring ratios for up to six genes, linked or not, with a χ² check | Gamete enumeration along the chromosome, convolution of parents |
| | [Three-point mapping](https://reihooneh.github.io/kinthread/#/t/threepoint) | Gene order, distances and interference from a testcross | Reciprocal-class pairing, Haldane/Kosambi map functions |
| | [LOD score linkage](https://reihooneh.github.io/kinthread/#/t/lod) | Combine families into a LOD curve and support interval | Log-likelihood ratios, golden-section search |

**Workflows** (one tool's result opens the next tool pre-filled): Hardy–Weinberg → carrier risk · shared DNA → recurrence risk · kinship → recurrence risk · three-point map → cross predictor.

**Platform:** home hub with categories, instant search across all tools, shareable links that encode every input (validated on load), CSV / JSON / PNG export, three or more presets per tool, a methods page, light and dark themes.

## Screenshots

| Pedigree carrier risk | Relationship from shared DNA |
|---|---|
| ![Carrier risk with a drawn pedigree](docs/carrier.png) | ![Shared DNA posterior with karyotype](docs/sharedcm.png) |

| Three-point mapping | Phone |
|---|---|
| ![Three-point mapping](docs/threepoint.png) | ![Paternity index on a phone](docs/phone-paternity.png) |

## Architecture

```mermaid
flowchart LR
  subgraph core["C++20 core → kinthread.wasm (no imports)"]
    M[kt_math: exp, log, lgamma,\nnormal, gamma, bivariate normal]
    A[arena + xoshiro RNG\nexact binomial / Poisson]
    P[pedigree.cpp\nkinship, variable elimination]
    I[ibd.cpp\nmeiosis simulator]
    Pop[population.cpp\nHWE, EM, drift, coalescent, mito]
    L[linkage.cpp\ncross, three-point, LOD]
    Id[identity.cpp\npaternity, RMP, liability]
    M --> P & I & Pop & L & Id
    A --> P & I & Pop
  end
  subgraph web["Browser (ES modules, strict CSP)"]
    E[engine.js\nuniform call: doubles in → doubles out]
    S[schema.js\nvalidate form + shared URL]
    T[tools/*.js\n15 definitions: fields, presets,\ncompute, view, steps]
    U[app.js + ui.js + charts.js\nhub, search, pages, export]
    K[karyotype3d.js\nthree.js centrepiece]
  end
  core --> E --> T --> U
  S --> T
  U --> K
```

Every tool uses the same ABI: `int kt_tool(const double* in, int n, double* out, int cap)` returns the number of outputs or a negative error code. The JavaScript side packs inputs, the C++ side validates and bounds them again, and the same functions are linked into the native test binary.

## Stack

- **C++20**, freestanding, compiled with clang to `wasm32` (no libc, no imports, 24 MiB arena)
- Vanilla **ES modules**, hand-written SVG charts, **three.js 0.170** (self-hosted)
- Fonts: Instrument Serif, Manrope, Space Mono (self-hosted from @fontsource)
- Tests: native C++ harness with AddressSanitizer + UBSan, Node's test runner, **Playwright 1.63**
- GitHub Actions → GitHub Pages

## Run it

```bash
npm ci
npm run build        # clang → site/kinthread.wasm, copies three.js and fonts
npm run serve        # http://localhost:4173
```

## Tests

```bash
make test            # 35 core tests: closed forms, brute-force enumeration, fuzzing (ASan + UBSan)
npm run test:js      # every tool and preset through the real WebAssembly engine, plus hostile input
npm run test:e2e     # hub, docs pages and all 15 tools at 390 / 820 / 1440 px
```

Highlights of what the tests check: carrier posteriors equal explicit enumeration over all 3¹⁰ genotype vectors; the Hardy–Weinberg p-value equals a direct multinomial sum; IBD sharing averages equal (1 − k₀) × genome length; the heteroplasmy variance equals Kimura's formula exactly; the coalescent matches 4N(1 − 1/n); LOD and paternity indices match textbook formulas. The browser tests fail on overlapping text or controls, sideways scrolling, SVG text outside its chart, console errors, any external request and a missing CSP.

## Security

Everything runs locally; the page's Content Security Policy blocks inline code and every request except its own files. All inputs, including values decoded from shared links, pass one schema validator and are bounded again inside the engine. See [SECURITY.md](SECURITY.md) for the threat model.

## Roadmap

- Web Worker for the simulators so very large runs never block the page
- Elston–Stewart likelihoods for LOD scores in full pedigrees
- Sex-specific genetic maps and X-chromosome sharing for the DNA-match tool
- Import pedigrees from PED / GEDCOM files

## Learn how it works

Read [HOW-IT-WORKS.md](HOW-IT-WORKS.md): the architecture, a file tour, one short section per tool with references, trade-offs and interview questions.

---

Educational software, not medical, legal or forensic advice. MIT licence.
