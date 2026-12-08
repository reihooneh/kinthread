#include "check.hpp"
#include "kt_core.hpp"
extern "C" {
int kt_threepoint(const double*, int, double*, int);
int kt_lod(const double*, int, double*, int);
int kt_cross(const double*, int, double*, int);
int kt_mapfn(const double*, int, double*, int);
}
static double out[2048];

TEST(mapfn_round_trip_and_known_values) {
  double a[] = {0, 0.2};
  kt::arena_reset(); kt_mapfn(a, 2, out, 4);
  NEAR(out[0], -50 * std::log(0.6), 1e-12);         // Haldane 25.54 cM
  NEAR(out[1], 25 * std::log(1.4 / 0.6), 1e-12);    // Kosambi 21.18 cM
  double b[] = {1, out[0]};
  kt_mapfn(b, 2, out + 2, 2);
  NEAR(out[2], 0.2, 1e-12);
}

TEST(threepoint_textbook_cross) {
  // order A-B-C; parentals ABC/abc; SCO region I (A|BC) aBC Abc; region II (AB|C) ABc abC; DCO AbC aBc
  double c[8] = {};
  c[7] = 390; c[0] = 374;   // ABC, abc
  c[3] = 27;  c[4] = 30;    // aBC, Abc
  c[6] = 81;  c[1] = 79;    // ABc, abC
  c[5] = 5;   c[2] = 4;     // AbC, aBc
  kt::arena_reset();
  TRUE(kt_threepoint(c, 8, out, 64) > 0);
  TRUE(out[0] == 7 && out[1] == 5 && out[2] == 1);   // middle locus B
  NEAR(out[3], (27 + 30 + 5 + 4) / 990.0, 1e-12);   // RF(A,B)
  NEAR(out[5], (81 + 79 + 5 + 4) / 990.0, 1e-12);   // RF(B,C)
  NEAR(out[4], (27 + 30 + 81 + 79) / 990.0, 1e-12); // RF(A,C) misses the DCOs
  double exp = (66 / 990.0) * (169 / 990.0) * 990;
  NEAR(out[13], exp, 1e-9);
  NEAR(out[15], 9 / exp, 1e-9);
  // Same data with the middle gene relabelled as C still finds it.
  double d[8] = {};
  for (int i = 0; i < 8; ++i) { int a = (i >> 2) & 1, b = (i >> 1) & 1, cc = i & 1; d[a * 4 + cc * 2 + b] = c[i]; }
  kt::arena_reset(); kt_threepoint(d, 8, out, 64);
  TRUE(out[2] == 2);
}

TEST(lod_phase_known_closed_form) {
  double in[] = {1, 2, 20, 1};
  kt::arena_reset();
  TRUE(kt_lod(in, 4, out, 128) > 0);
  NEAR(out[0], 0.1, 1e-6);
  NEAR(out[1], 2 * std::log10(0.1) + 18 * std::log10(0.9) + 20 * std::log10(2.0), 1e-9);
  TRUE(out[2] < 0.1 && out[3] > 0.1);
  NEAR(out[6 + 50], 0.0, 1e-12);   // LOD(1/2) = 0
}

TEST(lod_phase_unknown_is_lower_and_symmetric) {
  double known[] = {1, 1, 10, 1}, unknown[] = {1, 1, 10, 0}, flip[] = {1, 9, 10, 0};
  kt::arena_reset(); kt_lod(known, 4, out, 128); double lk = out[1];
  kt::arena_reset(); kt_lod(unknown, 4, out, 128); double lu = out[1], tu = out[0];
  kt::arena_reset(); kt_lod(flip, 4, out, 128);
  NEAR(out[1], lu, 1e-9);   // 1 or 9 recombinants look the same when phase is unknown
  NEAR(out[0], tu, 1e-6);
  TRUE(lu < lk);
  NEAR(lu, std::log10(0.5 * (0.1 * std::pow(0.9, 9) + std::pow(0.1, 9) * 0.9)) + 10 * std::log10(2.0), 1e-6);
}

static int cross(int L, const int* dom, const double* r, const int* haps, int nobs, const double* obs) {
  double in[128]; int k = 0;
  in[k++] = L;
  for (int i = 0; i < L; ++i) in[k++] = dom[i];
  for (int i = 0; i < L - 1; ++i) in[k++] = r[i];
  for (int i = 0; i < 4 * L; ++i) in[k++] = haps[i];
  in[k++] = nobs;
  for (int i = 0; i < 2 * nobs; ++i) in[k++] = obs[i];
  kt::arena_reset();
  return kt_cross(in, k, out, 2048);
}

TEST(cross_dihybrid_9_3_3_1_and_linkage) {
  int dom[2] = {0, 0}; double r[1] = {0.5};
  int haps[8] = {1, 0, 0, 1,  1, 0, 0, 1};  // AB/ab x AB/ab, unlinked
  TRUE(cross(2, dom, r, haps, 0, nullptr) > 0);
  TRUE(out[0] == 4);
  // codes: digit0 locus A, digit1 locus B: 0 (aabb), 1 (A_bb), 3 (aaB_), 4 (A_B_)
  NEAR(out[2], 1 / 16.0, 1e-12); NEAR(out[4], 3 / 16.0, 1e-12); NEAR(out[6], 3 / 16.0, 1e-12); NEAR(out[8], 9 / 16.0, 1e-12);
  // testcross AB/ab x ab/ab with r = 0.2
  double r2[1] = {0.2};
  int tc[8] = {1, 1, 0, 0,  0, 0, 0, 0};
  double obs[8] = {0, 40, 1, 9, 3, 11, 4, 40};
  TRUE(cross(2, dom, r2, tc, 4, obs) > 0);
  NEAR(out[2], 0.4, 1e-12); NEAR(out[4], 0.1, 1e-12); NEAR(out[6], 0.1, 1e-12); NEAR(out[8], 0.4, 1e-12);
  NEAR(out[9], 0.4 / 0.4 * 0 + (0.0) + (1.0 / 10 + 1.0 / 10), 1e-9);  // chi2 = 0 + 1/10 + 1/10 + 0
  TRUE(out[10] == 3);
}

TEST(cross_incomplete_dominance_1_2_1) {
  int dom[1] = {1}; double r[1] = {0};
  int haps[4] = {1, 0, 1, 0};
  TRUE(cross(1, dom, r, haps, 0, nullptr) > 0);
  TRUE(out[0] == 3);
  NEAR(out[2], 0.25, 1e-12); NEAR(out[4], 0.5, 1e-12); NEAR(out[6], 0.25, 1e-12);
}
