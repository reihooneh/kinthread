// Kinthread core: shared engine pieces every tool reuses.
//  - a bump arena (no malloc in the WebAssembly build)
//  - a seeded xoshiro256** generator with exact binomial and Poisson samplers
//  - the uniform tool ABI: every tool reads a flat double array and writes one
#pragma once
#include "kt_math.hpp"

#if defined(__wasm__)
#define KT_EXPORT(name) extern "C" __attribute__((export_name(#name), used))
#else
#define KT_EXPORT(name) extern "C"
#endif

namespace kt {

// ---- error codes shared with the JavaScript side (site/js/engine.js) ----
enum Err : int {
  ERR_INPUT = -1,     // malformed or out-of-range input
  ERR_CAPACITY = -2,  // output buffer too small
  ERR_MEMORY = -3,    // arena exhausted (input too large)
  ERR_LOOPY = -4,     // pedigree too inbred/looped for exact elimination within budget
  ERR_IMPOSSIBLE = -5 // the evidence has probability zero under the model
};

// ---- arena ----
void* arena_alloc(unsigned long bytes);
void arena_reset();
unsigned long arena_used();
inline unsigned long arena_mark() { return arena_used(); }
void arena_rollback(unsigned long mark);
template <class T> T* alloc(unsigned long n) {
  T* p = (T*)arena_alloc(n * sizeof(T));
  if (p) for (unsigned long i = 0; i < n; ++i) p[i] = T();
  return p;
}

// ---- random numbers ----
struct Rng {
  unsigned long long s[4];
  explicit Rng(unsigned long long seed) {
    for (int i = 0; i < 4; ++i) {  // splitmix64 seeding
      seed += 0x9e3779b97f4a7c15ULL;
      unsigned long long z = seed;
      z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
      z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
      s[i] = z ^ (z >> 31);
    }
  }
  static unsigned long long rotl(unsigned long long x, int k) { return (x << k) | (x >> (64 - k)); }
  unsigned long long next() {
    unsigned long long r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }  // [0,1)
  bool coin() { return (next() >> 63) != 0; }
  double exponential(double rate) { return -log(1.0 - uniform()) / rate; }
  int poisson(double mean);
  int binomial(int n, double p);
};

// ---- small helpers ----
inline bool in_range(double x, double lo, double hi) { return isfinite(x) && x >= lo && x <= hi; }
inline bool is_int(double x) { return isfinite(x) && floor(x) == x; }
void sort_doubles(double* a, int n);
double quantile_sorted(const double* a, int n, double q);

// Writes outputs with capacity checking.
struct Out {
  double* buf; int cap; int n = 0; bool overflow = false;
  Out(double* b, int c) : buf(b), cap(c) {}
  void put(double v) { if (n < cap) buf[n++] = v; else overflow = true; }
  int done() const { return overflow ? ERR_CAPACITY : n; }
};

}  // namespace kt
