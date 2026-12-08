// Random-input fuzzing of every exported tool under AddressSanitizer and UBSan:
// whatever arrives, a tool must return a status code without touching memory
// outside its buffers.
#include "check.hpp"
#include "kt_core.hpp"
#include <cstdint>
#include <cstring>

extern "C" {
int kt_kinship(const double*, int, double*, int);
int kt_carrier(const double*, int, double*, int);
int kt_sharedcm(const double*, int, double*, int);
int kt_hwe(const double*, int, double*, int);
int kt_abo(const double*, int, double*, int);
int kt_ld(const double*, int, double*, int);
int kt_drift(const double*, int, double*, int);
int kt_coalescent(const double*, int, double*, int);
int kt_mito(const double*, int, double*, int);
int kt_threepoint(const double*, int, double*, int);
int kt_lod(const double*, int, double*, int);
int kt_cross(const double*, int, double*, int);
int kt_mapfn(const double*, int, double*, int);
int kt_paternity(const double*, int, double*, int);
int kt_rmp(const double*, int, double*, int);
int kt_liability(const double*, int, double*, int);
}

using Fn = int (*)(const double*, int, double*, int);

TEST(fuzz_every_tool_with_random_inputs) {
  const Fn fns[] = {kt_kinship, kt_carrier, kt_hwe, kt_abo, kt_ld, kt_threepoint, kt_lod, kt_cross,
                    kt_mapfn, kt_paternity, kt_rmp, kt_liability, kt_mito, kt_coalescent, kt_drift};
  kt::Rng rng(12345);
  static double in[400], out[2048];
  const double specials[] = {0, 1, -1, 2, 3, 0.5, 1e9, -1e9, 1e308, NAN, INFINITY, -INFINITY, 0.25, 7, 64, 65};
  int calls = 0;
  for (Fn f : fns) {
    for (int it = 0; it < 3000; ++it) {
      int n = (int)(rng.uniform() * 120);
      for (int i = 0; i < n; ++i) {
        double u = rng.uniform();
        in[i] = u < 0.5 ? specials[(int)(rng.uniform() * 16)] : u < 0.8 ? (double)(int)(rng.uniform() * 12) - 1 : rng.uniform();
      }
      // keep the expensive simulators cheap: small replicate counts only
      if (f == kt_drift && n >= 5) { in[3] = 1 + (int)(rng.uniform() * 5); in[4] = 1 + (int)(rng.uniform() * 50); }
      if (f == kt_coalescent && n >= 3) in[2] = 10;
      int cap = (int)(rng.uniform() * 2048);
      kt::arena_reset();
      int r = f(in, n, out, cap);
      TRUE(r <= cap);
      ++calls;
    }
  }
  TRUE(calls == 15 * 3000);
}

TEST(fuzz_sharedcm_bounds) {
  kt::Rng rng(99);
  static double out[4096];
  for (int it = 0; it < 40; ++it) {
    double in[6] = {rng.uniform() * 5000 - 500, (double)(int)(rng.uniform() * 500) - 2, rng.uniform() * 40 - 5,
                    50, (double)(int)(rng.uniform() * 1000), (double)(int)(rng.uniform() * 18) - 2};
    kt::arena_reset();
    int r = kt_sharedcm(in, 6, out, (int)(rng.uniform() * 4096));
    TRUE(r <= 4096);
  }
}
