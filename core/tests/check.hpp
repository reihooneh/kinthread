// Tiny test harness for the core (native build, links libc only for printing).
#pragma once
#include <cstdio>
#include <cmath>
namespace check {
struct Case { const char* name; void (*fn)(); Case* next; };
inline Case*& head() { static Case* h = nullptr; return h; }
inline int& failures() { static int f = 0; return f; }
inline int& checks() { static int c = 0; return c; }
struct Reg { Reg(const char* n, void (*f)(), Case* c) { c->name = n; c->fn = f; c->next = head(); head() = c; } };
inline void near(double got, double want, double tol, const char* expr, const char* file, int line) {
  ++checks();
  if (!(std::fabs(got - want) <= tol) ) {
    ++failures();
    std::printf("  FAIL %s:%d %s = %.12g, want %.12g (tol %g)\n", file, line, expr, got, want, tol);
  }
}
inline void truth(bool ok, const char* expr, const char* file, int line) {
  ++checks();
  if (!ok) { ++failures(); std::printf("  FAIL %s:%d %s\n", file, line, expr); }
}
}
#define TEST(name) static void name(); static check::Case name##_c; static check::Reg name##_r(#name, name, &name##_c); static void name()
#define NEAR(got, want, tol) check::near((got), (want), (tol), #got, __FILE__, __LINE__)
#define TRUE(expr) check::truth((expr), #expr, __FILE__, __LINE__)
