// Identity and risk tools:
//   kt_paternity  paternity index from STR profiles (trio or duo), with a mutation allowance
//   kt_rmp        random match probability with the NRC II theta correction and relatives
//   kt_liability  recurrence risk for complex traits under Falconer's liability-threshold model
#include "kt_core.hpp"

using namespace kt;

namespace {
struct Locus {
  bool mother;
  double c1, c2, m1, m2, f1, f2;
  int na;
  const double* alleles;  // (id, freq) pairs
};

double freq(const Locus& L, double a, double minf) {
  for (int i = 0; i < L.na; ++i) if (L.alleles[2 * i] == a) return fmax(L.alleles[2 * i + 1], minf);
  return minf;
}

// Probability that the alleged father transmits allele a: one of his own with
// probability (1 - mu)/2 each, or (with probability mu) an allele drawn from the
// population, a deliberately simple stand-in for a mutation.
double pf_af(const Locus& L, double a, double mu, double minf) {
  double p = mu * freq(L, a, minf);
  if (L.f1 == a) p += (1 - mu) / 2;
  if (L.f2 == a) p += (1 - mu) / 2;
  return p;
}

// P(child | mother, transmitted paternal allele distribution pf)
template <class PF> double child_prob(const Locus& L, PF pf, double minf) {
  double c1 = L.c1, c2 = L.c2;
  if (L.mother) {
    double s = 0, ms[2] = {L.m1, L.m2};
    for (double m : ms) {
      if (m == c1) s += 0.5 * pf(c2);
      if (m == c2 && c1 != c2) s += 0.5 * pf(c1);
    }
    return s;
  }
  if (c1 == c2) return freq(L, c1, minf) * pf(c1);
  return freq(L, c1, minf) * pf(c2) + freq(L, c2, minf) * pf(c1);
}
}  // namespace

// in:  [prior, mu, min freq, nloci, per locus: has mother, c1, c2, m1, m2, f1, f2, nalleles, (id, freq) * nalleles]
// out: [combined PI, posterior probability of paternity, exclusions, log10 combined PI,
//       per locus: PI, exclusion flag (only explainable by mutation)]
KT_EXPORT(kt_paternity) int kt_paternity(const double* in, int nin, double* out, int cap) {
  if (nin < 4) return ERR_INPUT;
  double prior = in[0], mu = in[1], minf = in[2];
  if (!in_range(prior, 0.001, 0.999) || !in_range(mu, 0, 0.05) || !in_range(minf, 1e-5, 0.2)) return ERR_INPUT;
  if (!is_int(in[3]) || !in_range(in[3], 1, 40)) return ERR_INPUT;
  int nl = (int)in[3], pos = 4;
  Out o(out, cap);
  double logcpi = 0; int excl = 0;
  double pis[40]; int mut[40];
  for (int l = 0; l < nl; ++l) {
    if (pos + 8 > nin) return ERR_INPUT;
    Locus L;
    if (in[pos] != 0 && in[pos] != 1) return ERR_INPUT;
    L.mother = in[pos] == 1;
    L.c1 = in[pos + 1]; L.c2 = in[pos + 2]; L.m1 = in[pos + 3]; L.m2 = in[pos + 4]; L.f1 = in[pos + 5]; L.f2 = in[pos + 6];
    for (int j = 1; j <= 6; ++j) if (!in_range(in[pos + j], 0, 1000)) return ERR_INPUT;
    if (!is_int(in[pos + 7]) || !in_range(in[pos + 7], 1, 80)) return ERR_INPUT;
    L.na = (int)in[pos + 7];
    if (pos + 8 + 2 * L.na > nin) return ERR_INPUT;
    L.alleles = in + pos + 8;
    double fs = 0;
    for (int i = 0; i < L.na; ++i) {
      if (!in_range(L.alleles[2 * i], 0, 1000) || !in_range(L.alleles[2 * i + 1], 0, 1)) return ERR_INPUT;
      fs += L.alleles[2 * i + 1];
    }
    if (fs > 1.0001) return ERR_INPUT;
    pos += 8 + 2 * L.na;
    double X = child_prob(L, [&](double a) { return pf_af(L, a, mu, minf); }, minf);
    double Y = child_prob(L, [&](double a) { return freq(L, a, minf); }, minf);
    if (!(Y > 0)) return ERR_IMPOSSIBLE;  // mother and child inconsistent at this locus
    double X0 = child_prob(L, [&](double a) { return pf_af(L, a, 0.0, minf); }, minf);
    mut[l] = X0 == 0 ? 1 : 0;
    if (mut[l]) ++excl;
    pis[l] = X / Y;
    if (!(pis[l] > 0)) { logcpi = -INF; }
    else if (logcpi != -INF) logcpi += log10(pis[l]);
  }
  if (pos != nin) return ERR_INPUT;
  double cpi = logcpi == -INF ? 0 : pow(10, logcpi);
  double W;
  if (logcpi == -INF) W = 0;
  else {
    double lo = logcpi + log10(prior / (1 - prior));  // posterior odds, log10
    W = lo > 300 ? 1.0 : 1.0 / (1.0 + pow(10, -lo));
  }
  o.put(logcpi > 300 ? INF : cpi); o.put(W); o.put(excl);
  o.put(logcpi);
  for (int l = 0; l < nl; ++l) { o.put(pis[l]); o.put(mut[l]); }
  return o.done();
}

// in:  [theta, relationship (0 unrelated, 1 full sibling, 2 parent-child, 3 half sibling / grandparent / avuncular,
//       4 first cousin), nloci, per locus: p, q, homozygous (1/0)]
// out: [combined match probability, log10, per-locus match probability]
KT_EXPORT(kt_rmp) int kt_rmp(const double* in, int nin, double* out, int cap) {
  if (nin < 3) return ERR_INPUT;
  double th = in[0];
  if (!in_range(th, 0, 0.25) || !is_int(in[1]) || !in_range(in[1], 0, 4) || !is_int(in[2]) || !in_range(in[2], 1, 60))
    return ERR_INPUT;
  int nl = (int)in[2];
  if (nin != 3 + 3 * nl) return ERR_INPUT;
  static const double K[5][3] = {{1, 0, 0}, {0.25, 0.5, 0.25}, {0, 1, 0}, {0.5, 0.5, 0}, {0.75, 0.25, 0}};
  const double* k = K[(int)in[1]];
  Out o(out, cap);
  double logp = 0;
  double per[60];
  for (int l = 0; l < nl; ++l) {
    double p = in[3 + 3 * l], q = in[4 + 3 * l], hom = in[5 + 3 * l];
    if (!in_range(p, 1e-6, 1) || !in_range(q, 1e-6, 1) || (hom != 0 && hom != 1)) return ERR_INPUT;
    if (hom == 0 && p + q > 1.0000001) return ERR_INPUT;
    double d = (1 + th) * (1 + 2 * th), m0, m1;
    if (hom == 1) {
      m0 = (2 * th + (1 - th) * p) * (3 * th + (1 - th) * p) / d;          // NRC II 4.10a
      m1 = (2 * th + (1 - th) * p) / (1 + th);
    } else {
      m0 = 2 * (th + (1 - th) * p) * (th + (1 - th) * q) / d;              // NRC II 4.10b
      m1 = ((th + (1 - th) * p) + (th + (1 - th) * q)) / (2 * (1 + th));
    }
    per[l] = k[0] * m0 + k[1] * m1 + k[2];
    logp += log10(per[l]);
  }
  o.put(pow(10, logp)); o.put(logp);
  for (int l = 0; l < nl; ++l) o.put(per[l]);
  return o.done();
}

// in:  [prevalence K, heritability h2, kinship phi, mode (0 forward, 1 inverse), observed relative risk R]
// out: [threshold T, rho, risk to relative, lambda, h2 used, mean liability of affected, 21-point risk curve over h2]
KT_EXPORT(kt_liability) int kt_liability(const double* in, int nin, double* out, int cap) {
  if (nin != 5) return ERR_INPUT;
  double K = in[0], h2 = in[1], phi = in[2], R = in[4];
  if (!in_range(K, 1e-5, 0.5) || !in_range(h2, 0, 1) || !in_range(phi, 0.001, 0.5) || (in[3] != 0 && in[3] != 1))
    return ERR_INPUT;
  double T = -ninv(K);  // P(liability > T) = K
  auto risk = [&](double rho) { return bvn_upper(T, T, rho) / K; };
  if (in[3] == 1) {
    if (!in_range(R, K, 1)) return ERR_INPUT;
    double lo = 0, hi = 1;
    if (risk(fmin(1.0, 2 * phi)) < R) h2 = 1.0;  // even h2 = 1 cannot reach R
    else {
      for (int i = 0; i < 80; ++i) { double mid = (lo + hi) / 2; if (risk(2 * phi * mid) < R) lo = mid; else hi = mid; }
      h2 = (lo + hi) / 2;
    }
  }
  double rho = 2 * phi * h2;
  double r = risk(rho);
  Out o(out, cap);
  o.put(T); o.put(rho); o.put(r); o.put(r / K); o.put(h2); o.put(npdf(T) / K);
  for (int i = 0; i <= 20; ++i) o.put(risk(2 * phi * i / 20.0));
  return o.done();
}
