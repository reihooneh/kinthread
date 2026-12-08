// Kinthread core: freestanding maths.
// The WebAssembly build has no libc, so every special function the tools need
// lives here: exp, log, pow, lgamma, the normal distribution and the regularised
// incomplete gamma. Each one is checked against known values in core/tests.
#pragma once

namespace kt {

constexpr double PI = 3.14159265358979323846;
constexpr double LN2 = 0.69314718055994530942;
constexpr double LN10 = 2.30258509299404568402;
constexpr double INF = __builtin_inf();
constexpr double NaN = __builtin_nan("");

inline double fabs(double x) { return __builtin_fabs(x); }
inline double sqrt(double x) { return __builtin_sqrt(x); }
inline double floor(double x) { return __builtin_floor(x); }
inline double ceil(double x) { return __builtin_ceil(x); }
inline double round(double x) { return __builtin_floor(x + 0.5); }
inline bool isnan(double x) { return x != x; }
inline bool isfinite(double x) { return x == x && x != INF && x != -INF; }
inline double fmin(double a, double b) { return a < b ? a : b; }
inline double fmax(double a, double b) { return a > b ? a : b; }
inline int imin(int a, int b) { return a < b ? a : b; }
inline int imax(int a, int b) { return a > b ? a : b; }
inline double clamp(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }

// 2^n for integer n, built straight from the IEEE-754 bits.
inline double ldexp2(int n) {
  if (n > 1023) return INF;
  if (n < -1074) return 0.0;
  if (n < -1022) {  // subnormal
    unsigned long long bits = 1ULL << (n + 1074);
    return __builtin_bit_cast(double, bits);
  }
  unsigned long long bits = (unsigned long long)(n + 1023) << 52;
  return __builtin_bit_cast(double, bits);
}

// e^x: range reduction x = k ln2 + r with |r| <= ln2/2, then a Taylor series.
inline double exp(double x) {
  if (isnan(x)) return x;
  if (x > 709.782712893384) return INF;
  if (x < -745.1332191019411) return 0.0;
  const double ln2hi = 6.93147180369123816490e-01, ln2lo = 1.90821492927058770002e-10;
  double kf = round(x / LN2);
  int k = (int)kf;
  double r = (x - kf * ln2hi) - kf * ln2lo;
  // Taylor to r^14 / 14!: error below 1e-17 for |r| <= 0.3466.
  double term = 1.0, sum = 1.0;
  for (int i = 1; i <= 14; ++i) { term *= r / i; sum += term; }
  if (k < -1021) return sum * ldexp2(k + 60) * ldexp2(-60);
  if (k > 1022) return sum * 2.0 * ldexp2(k - 1);
  return sum * ldexp2(k);
}

// Natural log: x = m 2^e with m in [sqrt(1/2), sqrt(2)), log m = 2 atanh(s).
inline double log(double x) {
  if (isnan(x) || x < 0) return NaN;
  if (x == 0) return -INF;
  if (x == INF) return INF;
  unsigned long long bits = __builtin_bit_cast(unsigned long long, x);
  int e = (int)((bits >> 52) & 0x7ff);
  if (e == 0) {  // subnormal: scale up first
    return log(x * 18014398509481984.0) - 54 * LN2;
  }
  e -= 1023;
  bits = (bits & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL;
  double m = __builtin_bit_cast(double, bits);
  if (m > 1.41421356237309504880) { m *= 0.5; e += 1; }
  double s = (m - 1.0) / (m + 1.0), s2 = s * s, term = s, sum = 0.0;
  for (int k = 0; k < 14; ++k) { sum += term / (2 * k + 1); term *= s2; }
  return 2.0 * sum + e * LN2;
}

inline double log10(double x) { return log(x) / LN10; }
inline double log1p(double x) {
  // Accurate for tiny x via the classic correction trick.
  double u = 1.0 + x;
  if (u == 1.0) return x;
  return log(u) * x / (u - 1.0);
}
inline double expm1(double x) {
  if (fabs(x) < 1e-5) return x + 0.5 * x * x + x * x * x / 6.0;
  return exp(x) - 1.0;
}
inline double pow(double b, double e) {
  if (e == 0) return 1.0;
  if (b == 0) return e > 0 ? 0.0 : INF;
  if (b < 0) {
    double ei = floor(e);
    if (ei != e) return NaN;
    double r = exp(e * log(-b));
    long long n = (long long)ei;
    return (n & 1) ? -r : r;
  }
  return exp(e * log(b));
}

// log Gamma(x) for x > 0, Lanczos (g = 7, 9 terms), about 1e-15 relative.
inline double lgamma(double x) {
  static const double c[9] = {0.99999999999980993,  676.5203681218851,     -1259.1392167224028,
                              771.32342877765313,   -176.61502916214059,   12.507343278686905,
                              -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7};
  if (x < 0.5) {
    // Only reached for 0 < x < 0.5 in this code base: lgamma(x) = lgamma(x+1) - log(x).
    return lgamma(x + 1.0) - log(x);
  }
  x -= 1.0;
  double a = c[0], t = x + 7.5;
  for (int i = 1; i < 9; ++i) a += c[i] / (x + i);
  return 0.91893853320467274178 + (x + 0.5) * log(t) - t + log(a);
}

inline double lchoose(double n, double k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }

// Standard normal density and distribution.
inline double npdf(double x) { return 0.39894228040143267794 * exp(-0.5 * x * x); }

// Upper tail Q(x) = P(Z > x).
inline double nupper(double x) {
  if (isnan(x)) return x;
  if (x < 0) return 1.0 - nupper(-x);
  if (x > 38.5) return 0.0;
  if (x < 3.0) {
    // Marsaglia's series: Phi(x) = 1/2 + phi(x) (x + x^3/3 + x^5/15 + ...)
    double s = x, t = x, x2 = x * x;
    for (int i = 3; i < 400; i += 2) {
      t *= x2 / i;
      double ns = s + t;
      if (ns == s) break;
      s = ns;
    }
    return 0.5 - npdf(x) * s;
  }
  // Continued fraction for the tail (Lentz), converges fast for x >= 3.
  double tiny = 1e-300, f = x, C = x, D = 0.0;
  for (int i = 1; i < 300; ++i) {
    D = x + i * D; if (D == 0) D = tiny; D = 1.0 / D;
    C = x + i / C; if (C == 0) C = tiny;
    double delta = C * D;
    f *= delta;
    if (fabs(delta - 1.0) < 1e-16) break;
  }
  return npdf(x) / f;
}
inline double ncdf(double x) { return x < 0 ? nupper(-x) : 1.0 - nupper(x); }

// Inverse normal: Acklam's rational approximation plus two Halley steps.
inline double ninv(double p) {
  if (p <= 0) return -INF;
  if (p >= 1) return INF;
  static const double a[6] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                              1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
  static const double b[5] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                              6.680131188771972e+01,  -1.328068155288572e+01};
  static const double c[6] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                              -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
  static const double d[4] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                              3.754408661907416e+00};
  double q, r, x;
  if (p < 0.02425) {
    q = sqrt(-2 * log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  } else if (p > 1 - 0.02425) {
    q = sqrt(-2 * log(1 - p));
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  } else {
    q = p - 0.5; r = q * q;
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }
  for (int i = 0; i < 2; ++i) {
    // Work in whichever tail keeps the digits.
    double e = (p < 0.5) ? (ncdf(x) - p) : ((1.0 - p) - nupper(x));
    double u = e * 2.50662827463100050242 * exp(x * x / 2);
    x = x - u / (1 + x * u / 2);
  }
  return x;
}

// Regularised incomplete gamma: series below a+1, continued fraction above,
// each returned in the tail where it keeps full relative precision.
inline double gamma_series(double a, double x) {  // P(a, x)
  double ap = a, sum = 1.0 / a, del = sum;
  for (int n = 0; n < 2000; ++n) {
    ap += 1; del *= x / ap; sum += del;
    if (fabs(del) < fabs(sum) * 1e-16) break;
  }
  return sum * exp(-x + a * log(x) - lgamma(a));
}
inline double gamma_cf(double a, double x) {  // Q(a, x)
  double b = x + 1.0 - a, c = 1.0 / 1e-300, d = 1.0 / b, h = d;
  for (int i = 1; i < 2000; ++i) {
    double an = -i * (i - a);
    b += 2.0;
    d = an * d + b; if (fabs(d) < 1e-300) d = 1e-300;
    c = b + an / c; if (fabs(c) < 1e-300) c = 1e-300;
    d = 1.0 / d;
    double del = d * c;
    h *= del;
    if (fabs(del - 1.0) < 1e-16) break;
  }
  return exp(-x + a * log(x) - lgamma(a)) * h;
}
inline double gammp(double a, double x) {
  if (x <= 0 || a <= 0) return 0.0;
  return x < a + 1.0 ? gamma_series(a, x) : 1.0 - gamma_cf(a, x);
}
inline double gammq(double a, double x) {
  if (x <= 0 || a <= 0) return 1.0;
  return x < a + 1.0 ? 1.0 - gamma_series(a, x) : gamma_cf(a, x);
}

// Chi-square upper tail with k degrees of freedom.
inline double chisq_upper(double x, double k) {
  if (x <= 0) return 1.0;
  if (k <= 0) return 0.0;
  return gammq(k / 2.0, x / 2.0);
}

// Upper-orthant bivariate normal probability P(X > h, Y > k) with correlation rho,
// computed as the integral over x of phi(x) Q((k - rho x)/sqrt(1-rho^2)) by
// composite 8-point Gauss-Legendre on [h, h + 12].
inline double bvn_upper(double h, double k, double rho) {
  if (rho >= 0.999999) return nupper(h > k ? h : k);
  if (rho <= -0.999999) { double v = nupper(h) - ncdf(-k); return v > 0 ? v : 0.0; }
  static const double gx[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                               0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363};
  static const double gw[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                               0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  double s = sqrt(1 - rho * rho);
  double lo = h < -12 ? -12 : h, hi = lo + 12.0 + (h < -12 ? 12.0 : 0.0);
  if (hi < 12) hi = 12;
  const int panels = 240;
  double w = (hi - lo) / panels, total = 0;
  for (int p = 0; p < panels; ++p) {
    double a = lo + p * w, mid = a + w / 2;
    for (int i = 0; i < 8; ++i) {
      double x = mid + gx[i] * w / 2;
      total += gw[i] * w / 2 * npdf(x) * nupper((k - rho * x) / s);
    }
  }
  return total;
}

}  // namespace kt
