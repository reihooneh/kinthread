// Family tools built on one pedigree model.
//
//   kt_kinship  - kinship and inbreeding coefficients (tabular recursion)
//   kt_carrier  - exact genotype posteriors for every person in a pedigree,
//                 by variable elimination over a Bayesian network of genotypes
//
// Pedigree encoding shared by both: for person i, father index, mother index
// (-1 for founders; both or neither), sex (1 male, 2 female). Parents must be
// listed somewhere in the pedigree; the order is free (we sort topologically).
#include "kt_core.hpp"

namespace kt {

static constexpr int MAX_PEOPLE = 64;

struct Pedigree {
  int n = 0;
  int fa[MAX_PEOPLE], mo[MAX_PEOPLE], sex[MAX_PEOPLE], order[MAX_PEOPLE];
};

// Reads n people of `stride` doubles each starting at in; validates; computes a
// parents-before-children order. Returns 0 or an error code.
static int read_pedigree(const double* in, int n, int stride, Pedigree& P) {
  if (!is_int(n) || n < 1 || n > MAX_PEOPLE) return ERR_INPUT;
  P.n = n;
  for (int i = 0; i < n; ++i) {
    const double* r = in + i * stride;
    if (!is_int(r[0]) || !is_int(r[1]) || !is_int(r[2])) return ERR_INPUT;
    int f = (int)r[0], m = (int)r[1], s = (int)r[2];
    if (f < -1 || f >= n || m < -1 || m >= n || (s != 1 && s != 2)) return ERR_INPUT;
    if ((f < 0) != (m < 0) || f == i || m == i || (f >= 0 && f == m)) return ERR_INPUT;
    P.fa[i] = f; P.mo[i] = m; P.sex[i] = s;
  }
  for (int i = 0; i < n; ++i) {
    if (P.fa[i] >= 0 && (P.sex[P.fa[i]] != 1 || P.sex[P.mo[i]] != 2)) return ERR_INPUT;
  }
  // Kahn's algorithm; a cycle (someone their own ancestor) is an input error.
  int indeg[MAX_PEOPLE], k = 0;
  for (int i = 0; i < n; ++i) indeg[i] = P.fa[i] >= 0 ? 2 : 0;
  bool placed[MAX_PEOPLE] = {};
  while (k < n) {
    bool progress = false;
    for (int i = 0; i < n; ++i) {
      if (placed[i] || indeg[i] != 0) continue;
      placed[i] = true; P.order[k++] = i; progress = true;
      for (int j = 0; j < n; ++j) {
        if (P.fa[j] == i) --indeg[j];
        if (P.mo[j] == i) --indeg[j];
      }
    }
    if (!progress) return ERR_INPUT;
  }
  return 0;
}

// Kinship by the tabular method: phi(i,i) = (1 + phi(f,m))/2 and, for i not an
// ancestor of j, phi(i,j) = (phi(f_i,j) + phi(m_i,j))/2. Processing people in
// topological order makes every right-hand side already known.
static void kinship_matrix(const Pedigree& P, double* K) {
  int n = P.n;
  int pos[MAX_PEOPLE];
  for (int t = 0; t < n; ++t) pos[P.order[t]] = t;
  for (int t = 0; t < n; ++t) {
    int i = P.order[t];
    int f = P.fa[i], m = P.mo[i];
    K[i * n + i] = 0.5 * (1.0 + (f >= 0 ? K[f * n + m] : 0.0));
    for (int u = 0; u < t; ++u) {
      int j = P.order[u];
      double v = f >= 0 ? 0.5 * (K[f * n + j] + K[m * n + j]) : 0.0;
      K[i * n + j] = K[j * n + i] = v;
    }
  }
  (void)pos;
}

}  // namespace kt

using namespace kt;

// in:  [n, (father, mother, sex) * n]
// out: [n*n kinship matrix (row-major, input order), n inbreeding coefficients]
KT_EXPORT(kt_kinship) int kt_kinship(const double* in, int nin, double* out, int cap) {
  if (nin < 1 || !is_int(in[0])) return ERR_INPUT;
  int n = (int)in[0];
  if (n < 1 || n > MAX_PEOPLE || nin != 1 + 3 * n) return ERR_INPUT;
  Pedigree P;
  int e = read_pedigree(in + 1, n, 3, P);
  if (e) return e;
  double* K = alloc<double>((unsigned long)n * n);
  if (!K) return ERR_MEMORY;
  kinship_matrix(P, K);
  Out o(out, cap);
  for (int i = 0; i < n * n; ++i) o.put(K[i]);
  for (int i = 0; i < n; ++i) o.put(P.fa[i] >= 0 ? K[P.fa[i] * n + P.mo[i]] : 0.0);
  return o.done();
}

// ---------------------------------------------------------------------------
// Variable elimination over genotypes. Each person's genotype is a variable with
// three states: number of disease alleles (0, 1, 2). For X-linked genes a male is
// hemizygous and uses states 0 and 2 only (state 1 has probability 0).
namespace {

constexpr int MAXV = 12;               // widest factor allowed

struct Factor {
  int nv = 0;
  int v[MAXV];
  double* t = nullptr;  // 3^nv entries, first variable fastest
  bool alive = false;
};

int pow3(int k) { int r = 1; while (k-- > 0) r *= 3; return r; }

struct VE {
  Factor* f = nullptr;
  int nf = 0, cap = 0;
  double logscale = 0.0;

  int add(int nv, const int* vars) {
    if (nf >= cap) return -1;
    Factor& F = f[nf];
    F.nv = nv;
    for (int i = 0; i < nv; ++i) F.v[i] = vars[i];
    F.t = alloc<double>(pow3(nv));
    if (!F.t) return -1;
    F.alive = true;
    return nf++;
  }

  // Sum out variable x from the product of every live factor that mentions it.
  int eliminate(int x, int nvars) {
    int scope[64], ns = 0;
    bool in[64] = {};
    int idx[256], ni = 0;
    for (int k = 0; k < nf; ++k) {
      if (!f[k].alive) continue;
      bool has = false;
      for (int a = 0; a < f[k].nv; ++a) if (f[k].v[a] == x) has = true;
      if (!has) continue;
      if (ni >= 256) return ERR_LOOPY;
      idx[ni++] = k;
      for (int a = 0; a < f[k].nv; ++a) {
        int w = f[k].v[a];
        if (w != x && !in[w]) { in[w] = true; scope[ns++] = w; }
      }
    }
    if (ni == 0) return 0;
    if (ns + 1 > MAXV) return ERR_LOOPY;
    int full[MAXV + 1];
    for (int a = 0; a < ns; ++a) full[a] = scope[a];
    full[ns] = x;
    int nn = add(ns, scope);
    if (nn < 0) return ERR_MEMORY;
    Factor& R = f[nn];
    int total = pow3(ns + 1), out_size = pow3(ns);
    int strides[256][MAXV + 1];
    for (int q = 0; q < ni; ++q) {
      const Factor& F = f[idx[q]];
      for (int a = 0; a <= ns; ++a) {
        strides[q][a] = 0;
        int s = 1;
        for (int b = 0; b < F.nv; ++b) { if (F.v[b] == full[a]) strides[q][a] = s; s *= 3; }
      }
    }
    int digit[MAXV + 1] = {};
    int off[256] = {};
    double mx = 0.0;
    for (int it = 0; it < total; ++it) {
      double p = 1.0;
      for (int q = 0; q < ni && p != 0.0; ++q) p *= f[idx[q]].t[off[q]];
      int r = it % out_size;  // x is the slowest digit
      R.t[r] += p;
      // advance mixed-radix counter and per-factor offsets
      for (int a = 0; a <= ns; ++a) {
        if (++digit[a] < 3) { for (int q = 0; q < ni; ++q) off[q] += strides[q][a]; break; }
        for (int q = 0; q < ni; ++q) off[q] -= 2 * strides[q][a];
        digit[a] = 0;
      }
    }
    for (int r = 0; r < out_size; ++r) mx = mx > R.t[r] ? mx : R.t[r];
    if (mx <= 0) return ERR_IMPOSSIBLE;
    for (int r = 0; r < out_size; ++r) R.t[r] /= mx;
    logscale += log(mx);
    for (int q = 0; q < ni; ++q) f[idx[q]].alive = false;
    (void)nvars;
    return 0;
  }
};

struct CarrierModel {
  int mode;  // 0 autosomal, 1 X-linked
  double q, pen[3], sens;
};

// Founder prior.
void founder_prior(const CarrierModel& M, int sex, double* t) {
  double q = M.q, p = 1 - q;
  if (M.mode == 1 && sex == 1) { t[0] = p; t[1] = 0; t[2] = q; return; }
  t[0] = p * p; t[1] = 2 * p * q; t[2] = q * q;
}

// Probability a parent with genotype g passes the disease allele.
double pass(int g) { return g * 0.5; }

// Transmission factor over (child, father, mother), child fastest.
void transmission(const CarrierModel& M, int child_sex, double* t) {
  for (int gf = 0; gf < 3; ++gf)
    for (int gm = 0; gm < 3; ++gm) {
      double c[3] = {0, 0, 0};
      double pm = pass(gm), pf = pass(gf);
      if (M.mode == 1) {
        if (child_sex == 1) { c[0] = 1 - pm; c[2] = pm; }        // son: mother's X only
        else { c[0] = (1 - pf) * (1 - pm); c[1] = pf * (1 - pm) + (1 - pf) * pm; c[2] = pf * pm; }
        // a father in state 1 is impossible for X-linked males; his prior is 0 there
      } else {
        c[0] = (1 - pf) * (1 - pm); c[1] = pf * (1 - pm) + (1 - pf) * pm; c[2] = pf * pm;
      }
      for (int gc = 0; gc < 3; ++gc) t[gc + 3 * gf + 9 * gm] = c[gc];
    }
}

// Evidence for one person: affection status and an optional carrier test.
void evidence(const CarrierModel& M, int status, int test, double* t) {
  for (int g = 0; g < 3; ++g) {
    double v = 1.0;
    if (status == 1) v *= 1 - M.pen[g];
    if (status == 2) v *= M.pen[g];
    if (test == 1) v *= g >= 1 ? 1 - M.sens : 1.0;   // negative result
    if (test == 2) v *= g >= 1 ? M.sens : 0.0;       // positive result (specificity 1)
    t[g] = v;
  }
}

}  // namespace

// in:  [mode, q, pen0, pen1, pen2, sensitivity, n, (father, mother, sex, status, test) * n]
//      status: 0 unknown, 1 unaffected, 2 affected; test: 0 none, 1 negative, 2 positive
// out: [log10 likelihood, then per person: P(g=0), P(g=1), P(g=2), P(affected)]
KT_EXPORT(kt_carrier) int kt_carrier(const double* in, int nin, double* out, int cap) {
  if (nin < 7) return ERR_INPUT;
  CarrierModel M;
  if (!is_int(in[0]) || (in[0] != 0 && in[0] != 1)) return ERR_INPUT;
  M.mode = (int)in[0];
  M.q = in[1];
  if (!in_range(M.q, 1e-8, 0.5)) return ERR_INPUT;
  for (int g = 0; g < 3; ++g) { M.pen[g] = in[2 + g]; if (!in_range(M.pen[g], 0, 1)) return ERR_INPUT; }
  M.sens = in[5];
  if (!in_range(M.sens, 0, 1)) return ERR_INPUT;
  if (!is_int(in[6])) return ERR_INPUT;
  int n = (int)in[6];
  if (n < 1 || n > MAX_PEOPLE || nin != 7 + 5 * n) return ERR_INPUT;
  const double* rows = in + 7;
  Pedigree P;
  int e = read_pedigree(rows, n, 5, P);
  if (e) return e;
  int status[MAX_PEOPLE], test[MAX_PEOPLE];
  for (int i = 0; i < n; ++i) {
    double s = rows[i * 5 + 3], t = rows[i * 5 + 4];
    if (!is_int(s) || s < 0 || s > 2 || !is_int(t) || t < 0 || t > 2) return ERR_INPUT;
    status[i] = (int)s; test[i] = (int)t;
  }

  Out o(out, cap);
  double loglik = 0.0;
  double* post = alloc<double>(3 * n);
  if (!post) return ERR_MEMORY;

  for (int target = -1; target < n; ++target) {
    unsigned long mark = arena_mark();
    VE ve;
    ve.cap = 4 * n + 2 * n + 8 + n * n;
    ve.f = alloc<Factor>(ve.cap);
    if (!ve.f) return ERR_MEMORY;
    for (int i = 0; i < n; ++i) {
      if (P.fa[i] < 0) {
        int v[1] = {i};
        int k = ve.add(1, v); if (k < 0) return ERR_MEMORY;
        founder_prior(M, P.sex[i], ve.f[k].t);
      } else {
        int v[3] = {i, P.fa[i], P.mo[i]};
        int k = ve.add(3, v); if (k < 0) return ERR_MEMORY;
        transmission(M, P.sex[i], ve.f[k].t);
        if (M.mode == 1 && P.sex[i] == 1) {  // hemizygous males never take state 1
          for (int a = 0; a < 9; ++a) ve.f[k].t[1 + 3 * a] = 0;
        }
      }
      int v[1] = {i};
      int k = ve.add(1, v); if (k < 0) return ERR_MEMORY;
      evidence(M, status[i], test[i], ve.f[k].t);
    }
    // Greedy min-scope elimination order, recomputed after each step.
    bool done[MAX_PEOPLE] = {};
    for (int step = 0; step < n; ++step) {
      int best = -1, bestw = 1 << 30;
      for (int x = 0; x < n; ++x) {
        if (done[x] || x == target) continue;
        bool nb[MAX_PEOPLE] = {};
        int w = 0;
        for (int k = 0; k < ve.nf; ++k) {
          if (!ve.f[k].alive) continue;
          bool has = false;
          for (int a = 0; a < ve.f[k].nv; ++a) if (ve.f[k].v[a] == x) has = true;
          if (!has) continue;
          for (int a = 0; a < ve.f[k].nv; ++a) { int y = ve.f[k].v[a]; if (y != x && !nb[y]) { nb[y] = true; ++w; } }
        }
        if (w < bestw) { bestw = w; best = x; }
      }
      if (best < 0) break;
      int r = ve.eliminate(best, n);
      if (r) return r;
      done[best] = true;
    }
    // Remaining factors mention only the target (or nothing).
    double m[3] = {1, 1, 1};
    double scalar = 1.0;
    for (int k = 0; k < ve.nf; ++k) {
      if (!ve.f[k].alive) continue;
      if (ve.f[k].nv == 0) scalar *= ve.f[k].t[0];
      else for (int g = 0; g < 3; ++g) m[g] *= ve.f[k].t[g];
    }
    if (target < 0) {
      if (scalar <= 0) return ERR_IMPOSSIBLE;
      loglik = (ve.logscale + log(scalar)) / LN10;
    } else {
      double z = m[0] + m[1] + m[2];
      if (!(z > 0)) return ERR_IMPOSSIBLE;
      for (int g = 0; g < 3; ++g) post[target * 3 + g] = m[g] / z;
    }
    arena_rollback(mark);
  }
  o.put(loglik);
  for (int i = 0; i < n; ++i) {
    double a = 0;
    for (int g = 0; g < 3; ++g) { o.put(post[i * 3 + g]); a += post[i * 3 + g] * M.pen[g]; }
    o.put(a);
  }
  return o.done();
}
