// Kinthread core: arena, random samplers, sorting and the JS-facing buffer ABI.
#include "kt_core.hpp"

namespace kt {

// 24 MiB arena. Every tool call starts from a reset arena (the JS side resets it),
// so memory never grows across calls and the largest input is bounded up front.
static constexpr unsigned long ARENA_BYTES = 24ul << 20;
alignas(16) static unsigned char g_arena[ARENA_BYTES];
static unsigned long g_used = 0;

void* arena_alloc(unsigned long bytes) {
  unsigned long aligned = (bytes + 15ul) & ~15ul;
  if (aligned < bytes || g_used + aligned > ARENA_BYTES) return nullptr;
  void* p = g_arena + g_used;
  g_used += aligned;
  return p;
}
void arena_reset() { g_used = 0; }
unsigned long arena_used() { return g_used; }
void arena_rollback(unsigned long mark) { if (mark <= g_used) g_used = mark; }

int Rng::poisson(double mean) {
  if (mean <= 0) return 0;
  if (mean > 60) {  // never needed by the tools (crossovers per chromosome < 4); keep exact-ish fallback
    int k = (int)round(mean + sqrt(mean) * ninv(uniform()));
    return k < 0 ? 0 : k;
  }
  double L = exp(-mean), p = 1.0;
  int k = 0;
  do { ++k; p *= uniform(); } while (p > L);
  return k - 1;
}

// Exact binomial sampling by inversion, searching outward from the mode so the
// expected cost is O(sqrt(n p q)) rather than O(n).
int Rng::binomial(int n, double p) {
  if (n <= 0 || p <= 0) return 0;
  if (p >= 1) return n;
  if (p > 0.5) return n - binomial(n, 1.0 - p);
  double q = 1.0 - p, u = uniform();
  if (n * p < 15) {
    double pk = exp(n * log1p(-p));
    for (int k = 0; k <= n; ++k) {
      if (u < pk) return k;
      u -= pk;
      pk *= (double)(n - k) / (k + 1) * p / q;
    }
    return n;
  }
  int m = (int)floor((n + 1) * p);
  if (m > n) m = n;
  double pm = exp(lchoose(n, m) + m * log(p) + (n - m) * log(q));
  u -= pm;
  if (u <= 0) return m;
  int lo = m - 1, hi = m + 1;
  double plo = pm * (double)m / (n - m + 1) * q / p, phi = pm * (double)(n - m) / (m + 1) * p / q;
  while (lo >= 0 || hi <= n) {
    if (lo >= 0) {
      u -= plo; if (u <= 0) return lo;
      plo *= (double)lo / (n - lo + 1) * q / p; --lo;
    }
    if (hi <= n) {
      u -= phi; if (u <= 0) return hi;
      phi *= (double)(n - hi) / (hi + 1) * p / q; ++hi;
    }
  }
  return m;  // rounding left a sliver of mass; the mode is the right answer
}

// In-place heap sort (no recursion, no allocation).
static void sift(double* a, int start, int end) {
  int root = start;
  while (2 * root + 1 <= end) {
    int child = 2 * root + 1, sw = root;
    if (a[sw] < a[child]) sw = child;
    if (child + 1 <= end && a[sw] < a[child + 1]) sw = child + 1;
    if (sw == root) return;
    double t = a[root]; a[root] = a[sw]; a[sw] = t;
    root = sw;
  }
}
void sort_doubles(double* a, int n) {
  if (n < 2) return;
  for (int start = (n - 2) / 2; start >= 0; --start) sift(a, start, n - 1);
  for (int end = n - 1; end > 0; --end) {
    double t = a[end]; a[end] = a[0]; a[0] = t;
    sift(a, 0, end - 1);
  }
}
double quantile_sorted(const double* a, int n, double q) {
  if (n <= 0) return NaN;
  double pos = q * (n - 1);
  int i = (int)floor(pos);
  if (i >= n - 1) return a[n - 1];
  double f = pos - i;
  return a[i] * (1 - f) + a[i + 1] * f;
}

}  // namespace kt

// ---- buffer ABI for JavaScript ----
KT_EXPORT(kt_reset) void kt_reset_export() { kt::arena_reset(); }
KT_EXPORT(kt_alloc) double* kt_alloc_export(int count) {
  if (count < 0 || count > (1 << 21)) return nullptr;
  return (double*)kt::arena_alloc((unsigned long)count * sizeof(double));
}
KT_EXPORT(kt_arena_used) int kt_arena_used_export() { return (int)kt::arena_used(); }

#if defined(__wasm__)
// The compiler may emit calls to these for struct copies and zero-fills.
extern "C" void* memset(void* d, int c, unsigned long n) {
  unsigned char* p = (unsigned char*)d;
  while (n--) *p++ = (unsigned char)c;
  return d;
}
extern "C" void* memcpy(void* d, const void* s, unsigned long n) {
  unsigned char* p = (unsigned char*)d;
  const unsigned char* q = (const unsigned char*)s;
  while (n--) *p++ = *q++;
  return d;
}
extern "C" void* memmove(void* d, const void* s, unsigned long n) {
  unsigned char* p = (unsigned char*)d;
  const unsigned char* q = (const unsigned char*)s;
  if (p < q) { while (n--) *p++ = *q++; }
  else { p += n; q += n; while (n--) *--p = *--q; }
  return d;
}
#endif
