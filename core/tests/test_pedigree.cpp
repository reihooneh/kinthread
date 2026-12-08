#include "check.hpp"
#include "kt_core.hpp"
extern "C" int kt_kinship(const double*, int, double*, int);
extern "C" int kt_carrier(const double*, int, double*, int);

// GF(0) GM(1) -> A(2), B(3); A x S1(4) -> C1(5); B x S2(6) -> C2(7); C1 x C2 -> X(8)
TEST(kinship_cousins_and_inbreeding) {
  kt::arena_reset();
  double in[] = {9, -1,-1,1,  -1,-1,2,  0,1,1,  0,1,2,  -1,-1,2,  2,4,1,  -1,-1,1,  6,3,2,  5,7,1};
  double out[90];
  int n = kt_kinship(in, sizeof in / sizeof in[0], out, 90);
  TRUE(n == 90);
  NEAR(out[2 * 9 + 3], 0.25, 1e-15);    // full siblings
  NEAR(out[5 * 9 + 7], 1.0 / 16, 1e-15); // first cousins
  NEAR(out[0 * 9 + 2], 0.25, 1e-15);    // parent-child
  NEAR(out[0 * 9 + 5], 0.125, 1e-15);   // grandparent
  NEAR(out[2 * 9 + 7], 0.125, 1e-15);   // avuncular
  NEAR(out[81 + 8], 1.0 / 16, 1e-15);   // child of first cousins
  NEAR(out[8 * 9 + 8], 0.5 * (1 + 1.0 / 16), 1e-15);
}

TEST(kinship_rejects_bad_pedigrees) {
  kt::arena_reset();
  double out[16];
  double cyc[] = {2, 1,1,1, 0,0,2};                 // own parent
  TRUE(kt_kinship(cyc, 7, out, 16) < 0);
  double sex[] = {3, -1,-1,2, -1,-1,2, 0,1,1};      // father is female
  TRUE(kt_kinship(sex, 10, out, 16) < 0);
  double loop[] = {3, -1,-1,1, 2,2,2, 0,1,1};       // child is mother of her own... and both parents same
  TRUE(kt_kinship(loop, 10, out, 16) < 0);
  double huge[] = {1e9};
  TRUE(kt_kinship(huge, 1, out, 16) < 0);
}

static int carrier(int mode, double q, double p0, double p1, double p2, double sens,
                   const double* rows, int n, double* out, int cap) {
  double in[7 + 5 * 64];
  in[0] = mode; in[1] = q; in[2] = p0; in[3] = p1; in[4] = p2; in[5] = sens; in[6] = n;
  for (int i = 0; i < 5 * n; ++i) in[7 + i] = rows[i];
  kt::arena_reset();
  return kt_carrier(in, 7 + 5 * n, out, cap);
}

TEST(carrier_recessive_unaffected_sibling_two_thirds) {
  // Parents unaffected, one affected child, one unaffected child.
  double rows[] = {-1,-1,1,1,0,  -1,-1,2,1,0,  0,1,1,2,0,  0,1,2,1,0};
  double out[1 + 16];
  TRUE(carrier(0, 1e-6, 0, 0, 1, 0.9, rows, 4, out, 17) == 17);
  const double* sib = out + 1 + 3 * 4;
  NEAR(sib[1] + sib[2], 2.0 / 3, 1e-5);
  NEAR(out[1 + 0 * 4 + 1], 1.0, 1e-5);  // father an obligate carrier
}

TEST(carrier_negative_test_updates_risk) {
  // Same family; the sibling tests negative on a test with 90% sensitivity.
  double rows[] = {-1,-1,1,1,0,  -1,-1,2,1,0,  0,1,1,2,0,  0,1,2,1,1};
  double out[17];
  TRUE(carrier(0, 1e-6, 0, 0, 1, 0.9, rows, 4, out, 17) == 17);
  // prior 2/3 -> (2/3 * 0.1) / (2/3 * 0.1 + 1/3) = 1/6
  NEAR(out[1 + 12 + 1] + out[1 + 12 + 2], 1.0 / 6, 1e-5);
}

TEST(carrier_x_linked_bayes_classic) {
  // Grandmother(0) x grandfather(1): affected son U(2), daughter M(3).
  // M has two unaffected sons (5, 6) with her husband (4). P(M carrier) = 1/5.
  double rows[] = {-1,-1,2,1,0,  -1,-1,1,1,0,  1,0,1,2,0,  1,0,2,1,0,  -1,-1,1,1,0,  4,3,1,1,0,  4,3,1,1,0};
  double out[1 + 28];
  TRUE(carrier(1, 1e-7, 0, 0, 1, 0, rows, 7, out, 29) == 29);
  NEAR(out[1 + 3 * 4 + 1], 0.2, 1e-5);
  NEAR(out[1 + 0 * 4 + 1], 1.0, 1e-5);  // grandmother an obligate carrier
}

TEST(carrier_dominant_reduced_penetrance) {
  // Affected parent with penetrance 0.8; unaffected child: P(carries) = 0.1 / 0.6 = 1/6.
  double rows[] = {-1,-1,1,2,0,  -1,-1,2,1,0,  0,1,2,1,0};
  double out[1 + 12];
  TRUE(carrier(0, 1e-7, 0, 0.8, 0.8, 0, rows, 3, out, 13) == 13);
  NEAR(out[1 + 8 + 1] + out[1 + 8 + 2], 1.0 / 6, 1e-5);
}

TEST(carrier_unknown_child_risk_and_impossible_evidence) {
  // Two obligate carriers (each has an affected child elsewhere is not needed):
  // parents of an affected child; the next child (unknown status) is affected with 1/4.
  double rows[] = {-1,-1,1,1,0,  -1,-1,2,1,0,  0,1,1,2,0,  0,1,2,0,0};
  double out[17];
  TRUE(carrier(0, 1e-6, 0, 0, 1, 0, rows, 4, out, 17) == 17);
  NEAR(out[1 + 12 + 3], 0.25, 1e-5);
  // Recessive with full penetrance: affected child of a parent who tested positive... impossible case:
  double bad[] = {-1,-1,1,2,0,  -1,-1,2,2,0,  0,1,1,1,0};  // two affected parents, unaffected child
  TRUE(carrier(0, 0.01, 0, 0, 1, 0, bad, 3, out, 17) == kt::ERR_IMPOSSIBLE);
}

TEST(carrier_matches_brute_force_enumeration) {
  // Three-generation pedigree with a cousin marriage; compare every marginal with
  // explicit enumeration over all 3^n genotype vectors.
  double rows[] = {-1,-1,1,1,0, -1,-1,2,1,0, 0,1,1,1,0, 0,1,2,1,0, -1,-1,2,1,0, -1,-1,1,1,0,
                   2,4,1,1,0, 5,3,2,1,1, 6,7,1,2,0, 6,7,2,0,0};
  const int n = 10;
  double q = 0.02, pen[3] = {0.01, 0.05, 0.9}, sens = 0.7;
  double out[1 + 4 * n];
  TRUE(carrier(0, q, pen[0], pen[1], pen[2], sens, rows, n, out, 1 + 4 * n) == 1 + 4 * n);
  double marg[n][3] = {}, z = 0;
  int g[n];
  int total = 1; for (int i = 0; i < n; ++i) total *= 3;
  for (int c = 0; c < total; ++c) {
    int x = c; for (int i = 0; i < n; ++i) { g[i] = x % 3; x /= 3; }
    double p = 1;
    for (int i = 0; i < n && p > 0; ++i) {
      int f = (int)rows[i * 5], m = (int)rows[i * 5 + 1];
      if (f < 0) p *= g[i] == 0 ? (1 - q) * (1 - q) : g[i] == 1 ? 2 * q * (1 - q) : q * q;
      else {
        double a = g[f] / 2.0, b = g[m] / 2.0;
        p *= g[i] == 0 ? (1 - a) * (1 - b) : g[i] == 1 ? a * (1 - b) + (1 - a) * b : a * b;
      }
      int s = (int)rows[i * 5 + 3], t = (int)rows[i * 5 + 4];
      if (s == 1) p *= 1 - pen[g[i]];
      if (s == 2) p *= pen[g[i]];
      if (t == 1) p *= g[i] >= 1 ? 1 - sens : 1;
    }
    z += p;
    for (int i = 0; i < n; ++i) marg[i][g[i]] += p;
  }
  NEAR(out[0], std::log10(z), 1e-10);
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < 3; ++k) NEAR(out[1 + 4 * i + k], marg[i][k] / z, 1e-12);
}
