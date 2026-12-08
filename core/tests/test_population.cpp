#include "check.hpp"
#include "kt_core.hpp"
extern "C" {
int kt_hwe(const double*, int, double*, int);
int kt_abo(const double*, int, double*, int);
int kt_ld(const double*, int, double*, int);
int kt_drift(const double*, int, double*, int);
int kt_coalescent(const double*, int, double*, int);
int kt_mito(const double*, int, double*, int);
}
static double out[8192];

// Reference: direct multinomial-conditional probability of each heterozygote count.
static double hwe_brute(long AA, long Aa, long aa) {
  long n = AA + Aa + aa, na = 2 * aa + Aa, nA = 2 * AA + Aa;
  auto lp = [&](long h) {
    long r = (na - h) / 2, c = n - h - r;
    return std::lgamma(n + 1.0) - std::lgamma(r + 1.0) - std::lgamma(c + 1.0) - std::lgamma(h + 1.0) + h * std::log(2.0) +
           std::lgamma(nA + 1.0) + std::lgamma(na + 1.0) - std::lgamma(2.0 * n + 1);
  };
  double pobs = std::exp(lp(Aa)), s = 0;
  long rare = na < nA ? na : nA;
  for (long h = rare % 2; h <= rare; h += 2) { double p = std::exp(lp(h)); if (p <= pobs * (1 + 1e-12)) s += p; }
  return s;
}

TEST(hwe_exact_matches_brute_force) {
  const long cases[][3] = {{57, 14, 50}, {300, 120, 10}, {5, 0, 5}, {10, 80, 10}, {980, 20, 0}, {1, 1, 0}};
  for (auto& c : cases) {
    double in[] = {(double)c[0], (double)c[1], (double)c[2]};
    kt::arena_reset();
    TRUE(kt_hwe(in, 3, out, 8192) > 0);
    NEAR(out[0], hwe_brute(c[0], c[1], c[2]), 1e-10);
    double s = 0; int nh = (int)out[9]; for (int i = 0; i < nh; ++i) s += out[11 + 2 * i];
    TRUE(s <= 1.0 + 1e-9);
  }
  double perfect[] = {250, 500, 250};
  kt::arena_reset(); kt_hwe(perfect, 3, out, 8192);
  NEAR(out[2], 0, 1e-12);      // chi-square zero at exact HWE proportions
  NEAR(out[5], 0, 1e-12);      // F = 0
  double mono[] = {100, 0, 0};
  kt::arena_reset(); TRUE(kt_hwe(mono, 3, out, 8192) < 0);
}

TEST(abo_em_matches_grid_maximum) {
  double in[] = {186, 38, 13, 284};
  kt::arena_reset();
  TRUE(kt_abo(in, 4, out, 8192) > 0);
  NEAR(out[0] + out[1] + out[2], 1.0, 1e-12);
  // brute-force maximum of the log-likelihood on a fine simplex grid
  double best = -1e300, bp = 0, bq = 0;
  for (double p = 0.10; p < 0.35; p += 0.0005)
    for (double q = 0.01; q < 0.12; q += 0.0005) {
      double r = 1 - p - q;
      double l = 186 * std::log(p * p + 2 * p * r) + 38 * std::log(q * q + 2 * q * r) + 13 * std::log(2 * p * q) + 284 * std::log(r * r);
      if (l > best) { best = l; bp = p; bq = q; }
    }
  NEAR(out[0], bp, 0.0006);
  NEAR(out[1], bq, 0.0006);
  TRUE(out[4] >= best - 1e-9);
  // the EM log-likelihood never decreases
  int nt = (int)out[11];
  for (int i = 1; i < nt; ++i) TRUE(out[12 + i] >= out[12 + i - 1] - 1e-9);
}

TEST(ld_em_known_cases) {
  // No double heterozygotes: haplotypes are counted directly.
  double in[] = {30, 0, 0, 0, 0, 0, 0, 0, 30};  // only AB/AB and ab/ab
  kt::arena_reset();
  TRUE(kt_ld(in, 9, out, 64) > 0);
  NEAR(out[0], 0.5, 1e-9); NEAR(out[3], 0.5, 1e-9);
  NEAR(out[7], 1.0, 1e-9);  // D' = 1
  NEAR(out[8], 1.0, 1e-9);  // r^2 = 1
  // Hardy-Weinberg + linkage equilibrium genotype frequencies give D = 0.
  double pA = 0.6, pB = 0.3, h[4] = {pA * pB, pA * (1 - pB), (1 - pA) * pB, (1 - pA) * (1 - pB)};
  double g[9];
  // genotype frequencies from random union of haplotypes, scaled to 1e6
  for (double& x : g) x = 0;
  for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) {
    int A = ((a < 2) ? 1 : 0) + ((b < 2) ? 1 : 0), B = ((a % 2 == 0) ? 1 : 0) + ((b % 2 == 0) ? 1 : 0);
    g[(2 - A) * 3 + (2 - B)] += h[a] * h[b] * 1e6;
  }
  for (double& x : g) x = std::round(x);
  kt::arena_reset();
  TRUE(kt_ld(g, 9, out, 64) > 0);
  NEAR(out[6], 0.0, 1e-4);
  NEAR(out[4], pA, 1e-4);
  NEAR(out[5], pB, 1e-4);
  TRUE(out[10] > 0.05);
}

TEST(drift_fixation_matches_theory) {
  double neutral[] = {50, 0.2, 0, 2000, 3000, 11, 5};
  kt::arena_reset();
  TRUE(kt_drift(neutral, 7, out, 8192) > 0);
  NEAR(out[0], 0.2, 4 * out[5] + 1e-3);           // neutral: P(fix) = p0
  NEAR(out[0] + out[1] + out[2], 1.0, 1e-12);
  double sel[] = {100, 0.05, 0.02, 2000, 3000, 12, 0};
  kt::arena_reset();
  TRUE(kt_drift(sel, 7, out, 8192) > 0);
  NEAR(out[4], (1 - std::exp(-4 * 100 * 0.02 * 0.05)) / (1 - std::exp(-8.0)), 1e-12);
  NEAR(out[0], out[4], 4 * out[5] + 0.01);
  double budget[] = {100, 0.5, 0, 2000, 40000, 1, 0};  // too much work
  kt::arena_reset(); TRUE(kt_drift(budget, 7, out, 8192) < 0);
}

TEST(coalescent_matches_kingman_expectations) {
  double in[] = {10, 1000, 20000, 1e-4, 5};
  kt::arena_reset();
  TRUE(kt_coalescent(in, 5, out, 8192) > 0);
  NEAR(out[0] / out[1], 1.0, 0.03);   // E[TMRCA] = 4N(1 - 1/n)
  NEAR(out[3] / out[4], 1.0, 0.03);   // E[total length] = 4N sum 1/i
  NEAR(out[1], 3600, 1e-9);
  int nb = (int)out[7];
  double s = 0; for (int b = 0; b < nb; ++b) s += out[9 + b];
  NEAR(s, 1.0, 1e-9);
  // tree: n - 1 merges with increasing times
  const double* t = out + 9 + nb;
  for (int i = 1; i < 9; ++i) TRUE(t[3 * i + 2] >= t[3 * (i - 1) + 2]);
}

TEST(mito_bottleneck_variance_and_estimate) {
  double in[] = {0.3, 50, 3, 0.6, 0};
  kt::arena_reset();
  TRUE(kt_mito(in, 5, out, 8192) > 0);
  NEAR(out[0], 0.3, 1e-12);           // mean preserved (martingale)
  NEAR(out[1], out[2], 1e-12);        // exact WF variance = Kimura formula
  NEAR(out[2], 0.21 * (1 - std::pow(1 - 1.0 / 50, 3)), 1e-15);
  // Moment estimate recovers N from levels with the right variance.
  double target = 0.25 * (1 - std::pow(1 - 1.0 / 20, 2));
  double sd = std::sqrt(target);
  double obs[5 + 4] = {0.5, 20, 2, 0.6, 4, 0.5 - sd * std::sqrt(1.5), 0.5 + sd * std::sqrt(1.5), 0.5, 0.5};
  kt::arena_reset();
  TRUE(kt_mito(obs, 9, out, 8192) > 0);
  NEAR(out[6], 20, 1e-6);
  TRUE(out[7] < 20 && out[8] > 20);
}
