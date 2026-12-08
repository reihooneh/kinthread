#include "check.hpp"
#include "kt_core.hpp"
extern "C" int kt_sharedcm(const double*, int, double*, int);

static const double L = 3556.7;  // sum of the 22 autosome lengths in the model
static double out[4096];

TEST(sharedcm_mean_sharing_matches_ibd_theory) {
  // With no minimum segment length, mean shared cM = P(IBD >= 1) x genome length.
  double in[] = {-1, -1, 0, 3000, 42, 0};
  kt::arena_reset();
  int n = kt_sharedcm(in, 6, out, 4096);
  TRUE(n > 0);
  const int nrel = (int)out[0];
  auto mean = [&](int r) { return out[3 + 8 * r + 1]; };
  NEAR(mean(0) / L, 1.0, 1e-9);       // parent-child: one whole haplotype
  NEAR(mean(1) / L, 0.75, 0.015);     // full siblings: 1 - k0 = 3/4
  NEAR(mean(2) / L, 0.5, 0.015);      // half siblings
  NEAR(mean(3) / L, 0.5, 0.015);      // grandparent
  NEAR(mean(4) / L, 0.5, 0.015);      // avuncular
  NEAR(mean(5) / L, 0.25, 0.01);      // first cousins
  NEAR(mean(9) / L, 0.125, 0.008);    // half first cousins
  NEAR(mean(10) / L, 0.0625, 0.005);  // second cousins
  NEAR(mean(nrel - 1), 0, 1e-12);     // unrelated
  // histograms are probability vectors
  for (int r = 0; r < nrel; ++r) {
    double s = 0; for (int b = 0; b < 80; ++b) s += out[3 + 8 * nrel + 80 * r + b];
    NEAR(s, 1.0, 1e-9);
  }
}

TEST(sharedcm_posterior_picks_the_right_relationship) {
  double in[] = {3500, 24, 7, 800, 7, -1};
  kt::arena_reset();
  TRUE(kt_sharedcm(in, 6, out, 4096) > 0);
  double best = 0; int br = -1;
  for (int r = 0; r < (int)out[0]; ++r) if (out[3 + 8 * r] > best) { best = out[3 + 8 * r]; br = r; }
  TRUE(br == 0);
  double in2[] = {2600, 40, 7, 800, 9, -1};  // full-sibling range
  kt::arena_reset();
  TRUE(kt_sharedcm(in2, 6, out, 4096) > 0);
  TRUE(out[3 + 8 * 1] > 0.9);
  double in3[] = {12, 1, 7, 800, 9, -1};     // tiny sharing: distant or unrelated
  kt::arena_reset();
  TRUE(kt_sharedcm(in3, 6, out, 4096) > 0);
  double far = out[3 + 8 * 12] + out[3 + 8 * 13] + out[3 + 8 * 14];
  TRUE(far > 0.9);
}

TEST(sharedcm_example_segments_are_inside_chromosomes) {
  double in[] = {900, 30, 7, 200, 3, 5};
  kt::arena_reset();
  int n = kt_sharedcm(in, 6, out, 4096);
  int nrel = (int)out[0];
  int base = 3 + 8 * nrel + 80 * nrel;
  int ns = (int)out[base];
  TRUE(n == base + 2 + 4 * ns);
  TRUE(out[base + 1] == 5);
  for (int i = 0; i < ns; ++i) {
    const double* s = out + base + 2 + 4 * i;
    TRUE(s[0] >= 1 && s[0] <= 22 && s[1] >= 0 && s[2] > s[1] && s[2] - s[1] >= 7);
  }
}

TEST(sharedcm_rejects_bad_input) {
  kt::arena_reset();
  double a[] = {5000, -1, 7, 100, 1, -1}; TRUE(kt_sharedcm(a, 6, out, 4096) < 0);
  double b[] = {100, 3.5, 7, 100, 1, -1}; TRUE(kt_sharedcm(b, 6, out, 4096) < 0);
  double c[] = {100, 3, 7, 1e7, 1, -1};   TRUE(kt_sharedcm(c, 6, out, 4096) < 0);
  double d[] = {100, 3, 7, 100, 1, 99};   TRUE(kt_sharedcm(d, 6, out, 4096) < 0);
  double e[] = {100, 3, 7, 100, 1, -1};   TRUE(kt_sharedcm(e, 6, out, 10) == kt::ERR_CAPACITY);
}
