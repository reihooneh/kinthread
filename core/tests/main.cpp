#include "check.hpp"
int main() {
  int n = 0;
  for (check::Case* c = check::head(); c; c = c->next) {
    int before = check::failures();
    c->fn();
    std::printf("%s %s\n", check::failures() == before ? "ok  " : "FAIL", c->name);
    ++n;
  }
  std::printf("\n%d tests, %d checks, %d failures\n", n, check::checks(), check::failures());
  return check::failures() ? 1 : 0;
}
