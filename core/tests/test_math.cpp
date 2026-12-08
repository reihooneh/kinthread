#include "check.hpp"
#include "kt_core.hpp"

TEST(math_exp_log_match_libc) {
  const double xs[] = {-700, -20.5, -1, -1e-9, 0, 1e-12, 0.3, 1, 2.5, 10, 88.7, 700};
  for (double x : xs) NEAR(kt::exp(x) / std::exp(x), 1.0, 2e-15);
  const double ys[] = {1e-300, 1e-10, 0.5, 0.999999, 1, 1.5, 2, 10, 12345.678, 1e300};
  for (double y : ys) NEAR(kt::log(y), std::log(y), 2e-15 * (1 + std::fabs(std::log(y))));
  NEAR(kt::pow(2, 10), 1024, 1e-10);
  NEAR(kt::pow(-2, 3), -8, 1e-12);
  NEAR(kt::log1p(1e-12) / 1e-12, 1.0, 1e-12);
}

TEST(math_lgamma_known_values) {
  NEAR(kt::lgamma(1), 0, 1e-14);
  NEAR(kt::lgamma(2), 0, 1e-14);
  NEAR(kt::lgamma(0.5), std::log(std::sqrt(M_PI)), 1e-14);
  NEAR(kt::lgamma(10), std::log(362880.0), 1e-12);
  NEAR(kt::lgamma(1000.5), std::lgamma(1000.5), 1e-9);
  NEAR(kt::lgamma(0.1), std::lgamma(0.1), 1e-13);
}

TEST(math_normal_distribution) {
  NEAR(kt::ncdf(0), 0.5, 1e-16);
  NEAR(kt::ncdf(1.959963984540054), 0.975, 1e-15);
  NEAR(kt::nupper(5), 2.866515718791939e-07, 1e-20);
  NEAR(kt::nupper(10) / 7.619853024160527e-24, 1.0, 1e-12);
  NEAR(kt::nupper(2.999) / (0.5 * std::erfc(2.999 / std::sqrt(2.0))), 1.0, 1e-13);
  NEAR(kt::nupper(3.001) / (0.5 * std::erfc(3.001 / std::sqrt(2.0))), 1.0, 1e-13);
  const double ps[] = {1e-10, 0.001, 0.02, 0.3, 0.5, 0.8, 0.99, 0.999999};
  for (double p : ps) NEAR(kt::ncdf(kt::ninv(p)) / p, 1.0, 1e-12);
}

TEST(math_chi_square_tail) {
  NEAR(kt::chisq_upper(3.841458820694124, 1), 0.05, 1e-12);
  NEAR(kt::chisq_upper(5.991464547107979, 2), 0.05, 1e-12);
  NEAR(kt::chisq_upper(7.814727903251178, 3), 0.05, 1e-12);
  // closed form for 3 df: erfc(sqrt(x/2)) + sqrt(2x/pi) e^(-x/2)
  NEAR(kt::chisq_upper(100, 3) / 1.554159431389605e-21, 1.0, 1e-12);
}

// Reference: brute-force 2D midpoint quadrature of the bivariate normal density.
static double bvn_brute(double h, double k, double r) {
  const int n = 2000; double wx = (10 - h) / n, wy = (10 - k) / n, s = 0, d = std::sqrt(1 - r * r);
  for (int i = 0; i < n; ++i) { double x = h + (i + 0.5) * wx;
    for (int j = 0; j < n; ++j) { double y = k + (j + 0.5) * wy;
      s += std::exp(-(x * x - 2 * r * x * y + y * y) / (2 * d * d)); } }
  return s * wx * wy / (2 * M_PI * d);
}

TEST(math_bivariate_normal_against_quadrature) {
  NEAR(kt::bvn_upper(0, 0, 0.5), 1.0 / 3.0, 1e-12);  // 1/4 + asin(rho)/(2 pi)
  NEAR(kt::bvn_upper(1.2, 0.4, 0), kt::nupper(1.2) * kt::nupper(0.4), 1e-14);
  const double cs[][3] = {{2.326, 2.326, 0.4}, {1.0, -0.5, -0.3}, {0.5, 0.5, 0.9}};
  for (auto& c : cs) {
    double h = c[0], k = c[1], r = c[2];
    // the midpoint rule cuts the region at a grid line: allow its discretisation error
    NEAR(kt::bvn_upper(h, k, r), bvn_brute(h, k, r), 1e-5 * kt::bvn_upper(h, k, r) + 1e-8);
  }
}
