// kt_sharedcm: how are two people related, given how much DNA they share?
//
// Simulates meiosis down both sides of every candidate relationship (Haldane
// crossovers on 22 autosomes), measures the identical-by-descent segments the
// two descendants share, and turns the simulated distributions into a posterior
// over relationships with a two-dimensional kernel density (total cM, segments).
#include "kt_core.hpp"

namespace kt {

// Approximate sex-averaged genetic lengths of the autosomes in cM (rounded from
// published maps; total 3,556.7 cM).
static const double CHROM_CM[22] = {286.3, 268.8, 223.4, 214.7, 209.3, 193.6, 187.6, 170.8, 168.0, 181.1, 158.2,
                                    174.7, 125.7, 120.2, 141.3, 134.0, 128.5, 117.7, 107.7, 108.2, 62.8,  74.1};
constexpr int NCHROM = 22;
constexpr int MAXSEG = 96;

struct Hap { int n; double a[MAXSEG], b[MAXSEG]; int lab[MAXSEG]; };
struct Person { Hap h[NCHROM][2]; };

struct Rel { int up, down; bool couple; double kinship; };
// up = meioses from the common ancestor(s) to A, down = to B
static const Rel RELS[] = {
    {0, 1, false, 0.25},       // parent / child
    {1, 1, true, 0.25},        // full siblings
    {1, 1, false, 0.125},      // half siblings
    {0, 2, false, 0.125},      // grandparent
    {1, 2, true, 0.125},       // aunt / uncle
    {2, 2, true, 0.0625},      // first cousins
    {1, 2, false, 0.0625},     // half aunt / uncle
    {0, 3, false, 0.0625},     // great-grandparent
    {2, 3, true, 0.03125},     // first cousins once removed
    {2, 2, false, 0.03125},    // half first cousins
    {3, 3, true, 0.015625},    // second cousins
    {3, 4, true, 0.0078125},   // second cousins once removed
    {4, 4, true, 0.00390625},  // third cousins
    {5, 5, true, 0.0009765625},// fourth cousins
    {-1, -1, false, 0.0},      // unrelated
};
constexpr int NREL = sizeof(RELS) / sizeof(RELS[0]);

static void whole(Hap& h, double len, int lab) { h.n = 1; h.a[0] = 0; h.b[0] = len; h.lab[0] = lab; }

static void push(Hap& o, double a, double b, int lab) {
  if (b <= a) return;
  if (o.n > 0 && o.lab[o.n - 1] == lab && o.b[o.n - 1] >= a - 1e-12) { o.b[o.n - 1] = b; return; }
  if (o.n >= MAXSEG) { o.b[o.n - 1] = b; return; }  // practically unreachable; keep coverage
  o.a[o.n] = a; o.b[o.n] = b; o.lab[o.n] = lab; ++o.n;
}

// One meiosis on one chromosome: Haldane model, crossovers a Poisson process.
static void meiosis(const Hap& h0, const Hap& h1, double len, Rng& rng, Hap& out) {
  double cuts[64];
  int k = rng.poisson(len / 100.0);
  if (k > 62) k = 62;
  for (int i = 0; i < k; ++i) cuts[i] = rng.uniform() * len;
  sort_doubles(cuts, k);
  cuts[k] = len;
  int cur = rng.coin() ? 1 : 0;
  double from = 0;
  out.n = 0;
  for (int c = 0; c <= k; ++c) {
    const Hap& src = cur ? h1 : h0;
    for (int s = 0; s < src.n; ++s) {
      double a = src.a[s] > from ? src.a[s] : from, b = src.b[s] < cuts[c] ? src.b[s] : cuts[c];
      if (b > a) push(out, a, b, src.lab[s]);
    }
    from = cuts[c];
    cur ^= 1;
  }
}

static void child_of(const Person& p, const Person* other, Rng& rng, Person& c) {
  for (int ch = 0; ch < NCHROM; ++ch) {
    meiosis(p.h[ch][0], p.h[ch][1], CHROM_CM[ch], rng, c.h[ch][0]);
    if (other) meiosis(other->h[ch][0], other->h[ch][1], CHROM_CM[ch], rng, c.h[ch][1]);
    else whole(c.h[ch][1], CHROM_CM[ch], 0);  // an unrelated spouse's contribution
  }
}

static void descend(const Person& top1, const Person* top2, int gens, Rng& rng, Person& out, Person& tmp) {
  child_of(top1, top2, rng, out);
  for (int g = 1; g < gens; ++g) { tmp = out; child_of(tmp, nullptr, rng, out); }
}

struct Share { double total; int segs; };

// Sweep the four haplotypes together and collect shared runs of length >= minseg.
static Share share(const Person& A, const Person& B, double minseg, double* segbuf, int segcap, int* nseg_out) {
  Share s{0, 0};
  int ns = 0;
  for (int ch = 0; ch < NCHROM; ++ch) {
    const Hap* H[4] = {&A.h[ch][0], &A.h[ch][1], &B.h[ch][0], &B.h[ch][1]};
    int ptr[4] = {0, 0, 0, 0};
    double x = 0, len = CHROM_CM[ch], run_start = -1;
    bool run_ibd2 = false;
    while (x < len - 1e-12) {
      int lab[4];
      double next = len;
      for (int h = 0; h < 4; ++h) {
        while (ptr[h] < H[h]->n - 1 && H[h]->b[ptr[h]] <= x + 1e-12) ++ptr[h];
        lab[h] = H[h]->lab[ptr[h]];
        if (H[h]->b[ptr[h]] < next) next = H[h]->b[ptr[h]];
      }
      bool m00 = lab[0] > 0 && lab[0] == lab[2], m01 = lab[0] > 0 && lab[0] == lab[3];
      bool m10 = lab[1] > 0 && lab[1] == lab[2], m11 = lab[1] > 0 && lab[1] == lab[3];
      bool ibd = m00 || m01 || m10 || m11, ibd2 = (m00 && m11) || (m01 && m10);
      if (ibd && run_start < 0) { run_start = x; run_ibd2 = false; }
      if (ibd2) run_ibd2 = true;
      if (!ibd && run_start >= 0) {
        double L = x - run_start;
        if (L >= minseg) {
          s.total += L; ++s.segs;
          if (segbuf && ns < segcap) { segbuf[4 * ns] = ch + 1; segbuf[4 * ns + 1] = run_start; segbuf[4 * ns + 2] = x; segbuf[4 * ns + 3] = run_ibd2; ++ns; }
        }
        run_start = -1;
      }
      x = next;
    }
    if (run_start >= 0) {
      double L = len - run_start;
      if (L >= minseg) {
        s.total += L; ++s.segs;
        if (segbuf && ns < segcap) { segbuf[4 * ns] = ch + 1; segbuf[4 * ns + 1] = run_start; segbuf[4 * ns + 2] = len; segbuf[4 * ns + 3] = run_ibd2; ++ns; }
      }
    }
  }
  if (nseg_out) *nseg_out = ns;
  return s;
}

// Simulate one pair for relationship r.
static Share simulate_pair(int r, double minseg, Rng& rng, Person* work, double* segbuf, int segcap, int* nseg) {
  Person &P1 = work[0], &P2 = work[1], &A = work[2], &B = work[3], &T = work[4];
  const Rel& R = RELS[r];
  if (R.up < 0) { if (nseg) *nseg = 0; return Share{0, 0}; }
  for (int ch = 0; ch < NCHROM; ++ch) {
    whole(P1.h[ch][0], CHROM_CM[ch], 1); whole(P1.h[ch][1], CHROM_CM[ch], 2);
    whole(P2.h[ch][0], CHROM_CM[ch], 3); whole(P2.h[ch][1], CHROM_CM[ch], 4);
  }
  const Person* spouse = R.couple ? &P2 : nullptr;
  if (R.up == 0) A = P1; else descend(P1, spouse, R.up, rng, A, T);
  descend(P1, spouse, R.down, rng, B, T);
  return share(A, B, minseg, segbuf, segcap, nseg);
}

}  // namespace kt

using namespace kt;

// in:  [observed total cM (-1 = none), observed segments (-1 = none), min segment cM,
//       replicates per relationship, seed, example relationship (-1 = most probable)]
// out: [NREL, NBINS, BINW,
//       per relationship: posterior, mean cM, 2.5%, 97.5%, mean segments, kinship, log-likelihood, P(no sharing)
//       histogram NREL x NBINS (fractions),
//       example count, example relationship, (chromosome, start, end, fully identical) * count]
KT_EXPORT(kt_sharedcm) int kt_sharedcm(const double* in, int nin, double* out, int cap) {
  if (nin != 6) return ERR_INPUT;
  double obsT = in[0], obsS = in[1], minseg = in[2];
  if (!(obsT == -1 || in_range(obsT, 0, 4000))) return ERR_INPUT;
  if (!(obsS == -1 || (is_int(obsS) && in_range(obsS, 0, 400)))) return ERR_INPUT;
  if (!in_range(minseg, 0, 30) || !is_int(in[3]) || !in_range(in[3], 50, 5000)) return ERR_INPUT;
  if (!is_int(in[4]) || !in_range(in[4], 0, 2147483647.0)) return ERR_INPUT;
  if (!is_int(in[5]) || !in_range(in[5], -1, NREL - 1)) return ERR_INPUT;
  int reps = (int)in[3];
  Rng rng((unsigned long long)in[4] * 2654435761ULL + 17);
  Person* work = alloc<Person>(5);
  double* tot = alloc<double>((unsigned long)reps * NREL);
  double* seg = alloc<double>((unsigned long)reps * NREL);
  double* sorted = alloc<double>(reps);
  if (!work || !tot || !seg || !sorted) return ERR_MEMORY;
  for (int r = 0; r < NREL; ++r)
    for (int i = 0; i < reps; ++i) {
      Share s = simulate_pair(r, minseg, rng, work, nullptr, 0, nullptr);
      tot[r * reps + i] = s.total; seg[r * reps + i] = s.segs;
    }

  const int NBINS = 80; const double BINW = 50.0;
  Out o(out, cap);
  o.put(NREL); o.put(NBINS); o.put(BINW);
  double logl[NREL], post[NREL];
  double best = -INF; int bestr = 0;
  for (int r = 0; r < NREL; ++r) {
    const double* t = tot + r * reps; const double* s = seg + r * reps;
    double mt = 0, ms = 0, vt = 0, vs = 0;
    for (int i = 0; i < reps; ++i) { mt += t[i]; ms += s[i]; }
    mt /= reps; ms /= reps;
    for (int i = 0; i < reps; ++i) { vt += (t[i] - mt) * (t[i] - mt); vs += (s[i] - ms) * (s[i] - ms); }
    double sdt = sqrt(vt / (reps - 1)), sds = sqrt(vs / (reps - 1));
    double f = pow((double)reps, -0.2) * 1.06;
    // Floors stand in for measurement noise between testing companies.
    double ht = fmax(f * sdt, 0.03 * mt + 12.0), hs = fmax(f * sds, 0.8);
    double ll = -INF;
    if (obsT >= 0) {
      double acc = -INF;
      for (int i = 0; i < reps; ++i) {
        double zt = (obsT - t[i]) / ht, lk = -0.5 * zt * zt - log(ht);
        if (obsS >= 0) { double zs = (obsS - s[i]) / hs; lk += -0.5 * zs * zs - log(hs); }
        acc = acc > lk ? acc + log1p(exp(lk - acc)) : lk + log1p(exp(acc - lk));
      }
      ll = acc - log((double)reps);
    }
    logl[r] = ll;
    if (ll > best) { best = ll; bestr = r; }
    (void)sds;
  }
  double z = 0;
  for (int r = 0; r < NREL; ++r) { post[r] = obsT >= 0 ? exp(logl[r] - best) : 1.0 / NREL; z += post[r]; }
  for (int r = 0; r < NREL; ++r) {
    const double* t = tot + r * reps; const double* s = seg + r * reps;
    double mt = 0, ms = 0; int zero = 0;
    for (int i = 0; i < reps; ++i) { mt += t[i]; ms += s[i]; sorted[i] = t[i]; if (t[i] == 0) ++zero; }
    sort_doubles(sorted, reps);
    o.put(post[r] / z); o.put(mt / reps); o.put(quantile_sorted(sorted, reps, 0.025));
    o.put(quantile_sorted(sorted, reps, 0.975)); o.put(ms / reps); o.put(RELS[r].kinship);
    o.put(obsT >= 0 ? logl[r] : 0.0); o.put((double)zero / reps);
  }
  for (int r = 0; r < NREL; ++r) {
    double h[NBINS] = {};
    for (int i = 0; i < reps; ++i) {
      int b = (int)(tot[r * reps + i] / BINW);
      if (b >= NBINS) b = NBINS - 1;
      h[b] += 1.0 / reps;
    }
    for (int b = 0; b < NBINS; ++b) o.put(h[b]);
  }
  int ex = in[5] >= 0 ? (int)in[5] : bestr;
  const int SEGCAP = 160;
  double* sb = alloc<double>(4 * SEGCAP);
  if (!sb) return ERR_MEMORY;
  int nseg = 0;
  simulate_pair(ex, minseg, rng, work, sb, SEGCAP, &nseg);
  o.put(nseg); o.put(ex);
  for (int i = 0; i < 4 * nseg; ++i) o.put(sb[i]);
  return o.done();
}

// Chromosome lengths for the 3D view: out = [22 lengths].
KT_EXPORT(kt_chromosomes) int kt_chromosomes(const double* in, int nin, double* out, int cap) {
  Out o(out, cap);
  for (int i = 0; i < NCHROM; ++i) o.put(CHROM_CM[i]);
  return o.done();
}
