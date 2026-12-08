// Linkage and crosses:
//   kt_threepoint  gene order, map distances and interference from a three-point testcross
//   kt_lod         two-point LOD scores (phase known and unknown families)
//   kt_cross       exact offspring phenotype distribution for up to 6 loci with linkage
//   kt_mapfn       Haldane and Kosambi map functions both ways
#include "kt_core.hpp"

using namespace kt;

static double haldane_cm(double r) { return r >= 0.5 ? INF : -50.0 * log(1 - 2 * r); }
static double kosambi_cm(double r) { return r >= 0.5 ? INF : 25.0 * log((1 + 2 * r) / (1 - 2 * r)); }
static double haldane_r(double d) { return 0.5 * (1 - exp(-d / 50.0)); }
static double kosambi_r(double d) { double e = exp(d / 25.0); return 0.5 * (e - 1) / (e + 1); }

// in:  [direction (0: r -> cM, 1: cM -> r), value]
// out: [haldane, kosambi]
KT_EXPORT(kt_mapfn) int kt_mapfn(const double* in, int nin, double* out, int cap) {
  if (nin != 2 || (in[0] != 0 && in[0] != 1)) return ERR_INPUT;
  Out o(out, cap);
  if (in[0] == 0) {
    if (!in_range(in[1], 0, 0.4999)) return ERR_INPUT;
    o.put(haldane_cm(in[1])); o.put(kosambi_cm(in[1]));
  } else {
    if (!in_range(in[1], 0, 1000)) return ERR_INPUT;
    o.put(haldane_r(in[1])); o.put(kosambi_r(in[1]));
  }
  return o.done();
}

static int popcount3(int x) { return (x & 1) + ((x >> 1) & 1) + ((x >> 2) & 1); }

// Class index = 4a + 2b + c where 1 means the dominant (uppercase) allele at
// loci A, B, C.
// in:  [8 counts]
// out: [parental class, DCO class, middle locus (0 A, 1 B, 2 C),
//       RF(A,B), RF(A,C), RF(B,C), SE x3, left interval cM (Haldane, Kosambi), right interval cM (H, K),
//       expected DCO, observed DCO, coefficient of coincidence, interference, total]
KT_EXPORT(kt_threepoint) int kt_threepoint(const double* in, int nin, double* out, int cap) {
  if (nin != 8) return ERR_INPUT;
  double c[8], n = 0;
  for (int i = 0; i < 8; ++i) { if (!is_int(in[i]) || !in_range(in[i], 0, 1e7)) return ERR_INPUT; c[i] = in[i]; n += c[i]; }
  if (n < 1) return ERR_INPUT;
  // Reciprocal classes i and 7-i form pairs; the largest pair is parental and
  // the smallest the double crossovers.
  int pmax = 0, pmin = 0;
  for (int i = 0; i < 4; ++i) {
    double s = c[i] + c[7 - i];
    if (s > c[pmax] + c[7 - pmax]) pmax = i;
    if (s < c[pmin] + c[7 - pmin]) pmin = i;
  }
  if (pmax == pmin) return ERR_INPUT;
  int par = c[pmax] >= c[7 - pmax] ? pmax : 7 - pmax;
  int dco = c[pmin] >= c[7 - pmin] ? pmin : 7 - pmin;
  // The middle locus is the single locus at which a DCO differs from a parental.
  int diff = par ^ dco;
  if (popcount3(diff) == 2) diff = par ^ (7 - dco);
  if (popcount3(diff) != 1) return ERR_INPUT;  // pmin pair complementary to parental: degenerate
  int middle = diff == 4 ? 0 : diff == 2 ? 1 : 2;
  // Recombination fraction for loci x, y: classes whose (x, y) alleles differ from
  // both parental combinations.
  auto rf = [&](int bx, int by) {
    double rec = 0;
    int pc = ((par >> bx) & 1) ^ ((par >> by) & 1);  // 0: coupling (same), 1: repulsion
    for (int i = 0; i < 8; ++i) if ((((i >> bx) & 1) ^ ((i >> by) & 1)) != pc) rec += c[i];
    return rec / n;
  };
  double rAB = rf(2, 1), rAC = rf(2, 0), rBC = rf(1, 0);
  Out o(out, cap);
  o.put(par); o.put(dco); o.put(middle);
  o.put(rAB); o.put(rAC); o.put(rBC);
  o.put(sqrt(rAB * (1 - rAB) / n)); o.put(sqrt(rAC * (1 - rAC) / n)); o.put(sqrt(rBC * (1 - rBC) / n));
  // adjacent intervals in gene order: outer loci are the two that are not the middle
  double r1, r2;
  if (middle == 0) { r1 = rAB; r2 = rAC; }        // order B-A-C
  else if (middle == 1) { r1 = rAB; r2 = rBC; }   // order A-B-C
  else { r1 = rAC; r2 = rBC; }                    // order A-C-B
  o.put(haldane_cm(r1)); o.put(kosambi_cm(r1)); o.put(haldane_cm(r2)); o.put(kosambi_cm(r2));
  double obs = c[dco] + c[7 - dco], expd = r1 * r2 * n;
  double coc = expd > 0 ? obs / expd : NaN;
  o.put(expd); o.put(obs); o.put(coc); o.put(1 - coc); o.put(n);
  return o.done();
}

// in:  [families k, then per family: recombinants, meioses, phase known (1/0)]
// out: [theta hat, max LOD, support lo, support hi, Haldane cM, Kosambi cM, 51 LOD values at 0..0.5,
//       per-family LOD at theta hat]
KT_EXPORT(kt_lod) int kt_lod(const double* in, int nin, double* out, int cap) {
  if (nin < 1 || !is_int(in[0]) || !in_range(in[0], 1, 200) || nin != 1 + 3 * (int)in[0]) return ERR_INPUT;
  int k = (int)in[0];
  for (int f = 0; f < k; ++f) {
    const double* r = in + 1 + 3 * f;
    if (!is_int(r[0]) || !is_int(r[1]) || r[1] < 1 || r[1] > 1000 || r[0] < 0 || r[0] > r[1] || (r[2] != 0 && r[2] != 1))
      return ERR_INPUT;
  }
  // log10 likelihood ratio of one family against theta = 1/2.
  auto fam = [&](int f, double th) {
    const double* r = in + 1 + 3 * f;
    double rec = r[0], m = r[1];
    if (th <= 0) th = 1e-12;
    double a = rec * log10(th) + (m - rec) * log10(1 - th);
    if (r[2] == 1) return a + m * log10(2.0);
    double b = (m - rec) * log10(th) + rec * log10(1 - th);
    double mx = a > b ? a : b;
    return mx + log10(0.5 * (pow(10, a - mx) + pow(10, b - mx))) + m * log10(2.0);
  };
  auto lod = [&](double th) { double s = 0; for (int f = 0; f < k; ++f) s += fam(f, th); return s; };
  // Grid then golden-section refinement.
  double bt = 0, bl = -INF;
  for (int i = 0; i <= 500; ++i) { double th = i * 0.001; double l = lod(th); if (l > bl) { bl = l; bt = th; } }
  double a = fmax(0, bt - 0.001), b = fmin(0.5, bt + 0.001), g = 0.6180339887498949;
  for (int i = 0; i < 80; ++i) {
    double x1 = b - g * (b - a), x2 = a + g * (b - a);
    if (lod(x1) > lod(x2)) b = x2; else a = x1;
  }
  double th = (a + b) / 2, ml = lod(th);
  if (lod(0) >= ml) { th = 0; ml = lod(0); }
  // 1-LOD support interval by bisection on each side.
  auto edge = [&](double lo, double hi, bool rising) {
    for (int i = 0; i < 100; ++i) {
      double mid = (lo + hi) / 2;
      bool above = lod(mid) >= ml - 1;
      if (above == rising) hi = mid; else lo = mid;
    }
    return (lo + hi) / 2;
  };
  double slo = lod(0) >= ml - 1 ? 0 : edge(0, th, true);
  double shi = lod(0.5) >= ml - 1 ? 0.5 : edge(th, 0.5, false);
  Out o(out, cap);
  o.put(th); o.put(ml); o.put(slo); o.put(shi); o.put(haldane_cm(th)); o.put(kosambi_cm(th));
  for (int i = 0; i <= 50; ++i) o.put(lod(i * 0.01));
  for (int f = 0; f < k; ++f) o.put(fam(f, th));
  return o.done();
}

// in:  [L, dominance * L (0 complete, 1 incomplete), r * (L-1), parent1 hap0 bits * L, hap1 * L,
//       parent2 hap0 * L, hap1 * L, nobs, (phenotype code, count) * nobs]
//      bit 1 = dominant allele. Phenotype code: base-3 digits per locus (locus 0 least
//      significant): complete -> 0 recessive / 1 dominant; incomplete -> number of dominant alleles.
// out: [nclasses, (code, probability) * nclasses, chi2, df, p]  (chi2 = -1 if no observations)
KT_EXPORT(kt_cross) int kt_cross(const double* in, int nin, double* out, int cap) {
  if (nin < 1 || !is_int(in[0]) || !in_range(in[0], 1, 6)) return ERR_INPUT;
  int L = (int)in[0];
  int base = 1 + L + (L - 1) + 4 * L;
  if (nin < base + 1) return ERR_INPUT;
  int dom[6]; double r[6] = {};
  for (int i = 0; i < L; ++i) { if (in[1 + i] != 0 && in[1 + i] != 1) return ERR_INPUT; dom[i] = (int)in[1 + i]; }
  for (int i = 0; i < L - 1; ++i) { r[i] = in[1 + L + i]; if (!in_range(r[i], 0, 0.5)) return ERR_INPUT; }
  int hap[4] = {0, 0, 0, 0};
  for (int h = 0; h < 4; ++h)
    for (int i = 0; i < L; ++i) {
      double b = in[1 + L + (L - 1) + h * L + i];
      if (b != 0 && b != 1) return ERR_INPUT;
      if (b == 1) hap[h] |= 1 << i;
    }
  if (!is_int(in[base]) || !in_range(in[base], 0, 729) || nin != base + 1 + 2 * (int)in[base]) return ERR_INPUT;
  int nobs = (int)in[base];
  int G = 1 << L;
  double gam[2][64] = {};
  for (int par = 0; par < 2; ++par) {
    int h0 = hap[2 * par], h1 = hap[2 * par + 1];
    for (int path = 0; path < G; ++path) {  // bit i: which haplotype locus i comes from
      double p = 0.5;
      int g = 0;
      for (int i = 0; i < L; ++i) {
        int from = (path >> i) & 1;
        if (i > 0) p *= (from != ((path >> (i - 1)) & 1)) ? r[i - 1] : 1 - r[i - 1];
        if (((from ? h1 : h0) >> i) & 1) g |= 1 << i;
      }
      gam[par][g] += p;
    }
  }
  int ncode = 1; for (int i = 0; i < L; ++i) ncode *= 3;
  double ph[729] = {};
  for (int a = 0; a < G; ++a) {
    if (gam[0][a] == 0) continue;
    for (int b = 0; b < G; ++b) {
      if (gam[1][b] == 0) continue;
      int code = 0, mul = 1;
      for (int i = 0; i < L; ++i) {
        int d = ((a >> i) & 1) + ((b >> i) & 1);
        int digit = dom[i] == 0 ? (d > 0 ? 1 : 0) : d;
        code += digit * mul; mul *= 3;
      }
      ph[code] += gam[0][a] * gam[1][b];
    }
  }
  Out o(out, cap);
  int nc = 0; for (int c = 0; c < ncode; ++c) if (ph[c] > 1e-15) ++nc;
  o.put(nc);
  for (int c = 0; c < ncode; ++c) if (ph[c] > 1e-15) { o.put(c); o.put(ph[c]); }
  if (nobs == 0) { o.put(-1); o.put(0); o.put(NaN); return o.done(); }
  double obs[729] = {}, tot = 0;
  for (int i = 0; i < nobs; ++i) {
    double code = in[base + 1 + 2 * i], cnt = in[base + 2 + 2 * i];
    if (!is_int(code) || !in_range(code, 0, ncode - 1) || !is_int(cnt) || !in_range(cnt, 0, 1e7)) return ERR_INPUT;
    obs[(int)code] += cnt; tot += cnt;
  }
  if (tot <= 0) return ERR_INPUT;
  double chi2 = 0; int df = -1; bool impossible = false;
  for (int c = 0; c < ncode; ++c) {
    double e = ph[c] * tot;
    if (e > 1e-12) { chi2 += (obs[c] - e) * (obs[c] - e) / e; ++df; }
    else if (obs[c] > 0) impossible = true;
  }
  if (impossible) { o.put(INF); o.put(df); o.put(0); return o.done(); }
  o.put(chi2); o.put(df); o.put(df > 0 ? chisq_upper(chi2, df) : 1.0);
  return o.done();
}
