#include "check.hpp"
#include "kt_core.hpp"
extern "C" {
int kt_paternity(const double*, int, double*, int);
int kt_rmp(const double*, int, double*, int);
int kt_liability(const double*, int, double*, int);
}
static double out[256];

TEST(paternity_classic_formulas) {
  // Locus 1: C=11/14, M=11/11, AF=14/16 -> PI = 1/(2 p14)
  // Locus 2: C=8/9, M=8/10, AF=9/9 -> PI = 1/p9
  // Locus 3 (duo): C=12/13, AF=12/15 -> PI = 1/(4 p12)
  double in[] = {0.5, 0, 0.001, 3,
                 1, 11, 14, 11, 11, 14, 16, 3, 11, 0.3, 14, 0.1, 16, 0.05,
                 1, 8, 9, 8, 10, 9, 9, 3, 8, 0.2, 9, 0.25, 10, 0.3,
                 0, 12, 13, 0, 0, 12, 15, 3, 12, 0.2, 13, 0.1, 15, 0.05};
  kt::arena_reset();
  int n = kt_paternity(in, sizeof in / sizeof in[0], out, 256);
  TRUE(n == 4 + 6);
  NEAR(out[4], 1 / (2 * 0.1), 1e-12);
  NEAR(out[6], 1 / 0.25, 1e-12);
  NEAR(out[8], 1 / (4 * 0.2), 1e-12);
  NEAR(out[0], 5 * 4 * 1.25, 1e-9);
  NEAR(out[1], 25.0 / 26.0, 1e-12);
  TRUE(out[2] == 0);
}

TEST(paternity_exclusion_and_mutation) {
  double in[] = {0.5, 0, 0.001, 1, 1, 11, 14, 11, 11, 15, 16, 2, 11, 0.3, 14, 0.1};
  kt::arena_reset();
  kt_paternity(in, sizeof in / sizeof in[0], out, 256);
  NEAR(out[0], 0, 0); NEAR(out[1], 0, 0); TRUE(out[2] == 1);
  in[1] = 0.002;  // allow a mutation: PI = mu p14 / p14 = mu
  kt::arena_reset();
  kt_paternity(in, sizeof in / sizeof in[0], out, 256);
  NEAR(out[4], 0.002, 1e-12);
  TRUE(out[5] == 1);
  double badmother[] = {0.5, 0, 0.001, 1, 1, 11, 14, 9, 10, 14, 16, 2, 11, 0.3, 14, 0.1};
  kt::arena_reset();
  TRUE(kt_paternity(badmother, 16, out, 256) == kt::ERR_IMPOSSIBLE);
}

TEST(rmp_nrc_formulas) {
  double het[] = {0, 0, 1, 0.1, 0.2, 0};
  kt::arena_reset(); kt_rmp(het, 6, out, 8);
  NEAR(out[0], 2 * 0.1 * 0.2, 1e-15);
  double hom[] = {0.01, 0, 1, 0.1, 0.1, 1};
  kt::arena_reset(); kt_rmp(hom, 6, out, 8);
  NEAR(out[0], (0.02 + 0.99 * 0.1) * (0.03 + 0.99 * 0.1) / (1.01 * 1.02), 1e-15);
  double sib[] = {0, 1, 1, 0.1, 0.2, 0};
  kt::arena_reset(); kt_rmp(sib, 6, out, 8);
  NEAR(out[0], (1 + 0.1 + 0.2 + 2 * 0.1 * 0.2) / 4, 1e-15);   // sibling formula
  double sibhom[] = {0, 1, 1, 0.1, 0.1, 1};
  kt::arena_reset(); kt_rmp(sibhom, 6, out, 8);
  NEAR(out[0], (1 + 2 * 0.1 + 0.01) / 4, 1e-15);
}

TEST(liability_threshold_reference_cases) {
  double none[] = {0.01, 0, 0.25, 0, 0};
  kt::arena_reset(); kt_liability(none, 5, out, 64);
  NEAR(out[2], 0.01, 1e-9);                 // no heritability: relative risk = K
  NEAR(out[0], 2.3263478740408408, 1e-9);   // threshold for 1%
  double mz[] = {0.01, 1, 0.5, 0, 0};
  kt::arena_reset(); kt_liability(mz, 5, out, 64);
  NEAR(out[2], 1.0, 1e-9);                  // identical twins, h2 = 1
  double sib[] = {0.01, 0.8, 0.25, 0, 0};
  kt::arena_reset(); kt_liability(sib, 5, out, 64);
  double fwd = out[2];
  TRUE(fwd > 0.05 && fwd < 0.2);
  double inv[] = {0.01, 0, 0.25, 1, fwd};
  kt::arena_reset(); kt_liability(inv, 5, out, 64);
  NEAR(out[4], 0.8, 1e-6);                  // inverse recovers h2
}
