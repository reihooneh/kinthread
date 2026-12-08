// Population tools:
//   kt_hwe        Hardy-Weinberg exact test (Wigginton, Cutler & Abecasis 2005)
//   kt_abo        ABO allele frequencies by EM gene counting
//   kt_ld         two-locus haplotype frequencies and linkage disequilibrium by EM
//   kt_drift      Wright-Fisher drift with selection, against Kimura's fixation formula
//   kt_coalescent Kingman coalescent genealogies
//   kt_mito       mitochondrial heteroplasmy through a bottleneck
#include "kt_core.hpp"

using namespace kt;

// ---------------------------------------------------------------------------
// in:  [nAA, nAa, naa]
// out: [p exact, p mid, chi2, p chi2, q (freq of a), F, expAA, expAa, expaa, nh, (het count, P) * nh]
KT_EXPORT(kt_hwe) int kt_hwe(const double* in, int nin, double* out, int cap) {
  if (nin != 3) return ERR_INPUT;
  for (int i = 0; i < 3; ++i) if (!is_int(in[i]) || !in_range(in[i], 0, 1e6)) return ERR_INPUT;
  long nAA = (long)in[0], nAa = (long)in[1], naa = (long)in[2];
  long n = nAA + nAa + naa;
  if (n < 1 || n > 1000000) return ERR_INPUT;
  long na = 2 * naa + nAa, nA = 2 * nAA + nAa;
  long rare = na < nA ? na : nA;
  double q = (double)na / (2.0 * n);
  Out o(out, cap);
  if (rare == 0) return ERR_INPUT;  // monomorphic: nothing to test
  // Probabilities of each heterozygote count with the same parity as `rare`.
  double* P = alloc<double>(rare + 1);
  if (!P) return ERR_MEMORY;
  long mid = (long)((double)rare * (2.0 * n - rare) / (2.0 * n));
  if ((rare & 1) != (mid & 1)) ++mid;
  if (mid > rare) mid -= 2;
  P[mid] = 1.0;
  double sum = 1.0;
  long homr = (rare - mid) / 2, homc = n - mid - homr;
  for (long h = mid; h > 1; h -= 2) {  // walk down
    P[h - 2] = P[h] * h * (h - 1.0) / (4.0 * (homr + 1.0) * (homc + 1.0));
    sum += P[h - 2]; ++homr; ++homc;
  }
  homr = (rare - mid) / 2; homc = n - mid - homr;
  for (long h = mid; h <= rare - 2; h += 2) {  // walk up
    P[h + 2] = P[h] * 4.0 * homr * homc / ((h + 2.0) * (h + 1.0));
    sum += P[h + 2]; --homr; --homc;
  }
  for (long h = rare & 1; h <= rare; h += 2) P[h] /= sum;
  double pobs = P[nAa], pval = 0, pmid = 0;
  for (long h = rare & 1; h <= rare; h += 2) {
    if (P[h] <= pobs * (1 + 1e-12)) pval += P[h];
    if (P[h] < pobs * (1 - 1e-12)) pmid += P[h];
  }
  pmid += 0.5 * pobs;
  double p = 1 - q;
  double e[3] = {n * p * p, 2.0 * n * p * q, n * q * q}, obs[3] = {(double)nAA, (double)nAa, (double)naa};
  double chi2 = 0;
  for (int i = 0; i < 3; ++i) if (e[i] > 0) chi2 += (obs[i] - e[i]) * (obs[i] - e[i]) / e[i];
  o.put(pval > 1 ? 1 : pval); o.put(pmid > 1 ? 1 : pmid); o.put(chi2); o.put(chisq_upper(chi2, 1)); o.put(q);
  o.put(e[1] > 0 ? 1.0 - nAa / e[1] : 0.0);
  for (int i = 0; i < 3; ++i) o.put(e[i]);
  // Distribution window for the chart: up to 160 points with mass > 1e-9.
  long lo = rare & 1, hi = rare;
  while (lo < hi && P[lo] < 1e-9) lo += 2;
  while (hi > lo && P[hi] < 1e-9) hi -= 2;
  long step = 2;
  while ((hi - lo) / step + 1 > 160) step += 2;
  long cnt = (hi - lo) / step + 1;
  o.put((double)cnt);
  for (long h = lo; h <= hi; h += step) { o.put((double)h); o.put(P[h]); }
  return o.done();
}

// ---------------------------------------------------------------------------
// in:  [nA, nB, nAB, nO]
// out: [p, q, r, iterations, loglik, expA, expB, expAB, expO, chi2, p (1 df), nt, loglik trace * nt]
KT_EXPORT(kt_abo) int kt_abo(const double* in, int nin, double* out, int cap) {
  if (nin != 4) return ERR_INPUT;
  for (int i = 0; i < 4; ++i) if (!is_int(in[i]) || !in_range(in[i], 0, 1e7)) return ERR_INPUT;
  double nA = in[0], nB = in[1], nAB = in[2], nO = in[3], n = nA + nB + nAB + nO;
  if (n < 1) return ERR_INPUT;
  double p = 1.0 / 3, q = 1.0 / 3, r = 1.0 / 3;
  double trace[200]; int nt = 0, it = 0;
  auto loglik = [&](double p, double q, double r) {
    double a = p * p + 2 * p * r, b = q * q + 2 * q * r, ab = 2 * p * q, o = r * r, s = 0;
    if (nA > 0) s += nA * log(a);
    if (nB > 0) s += nB * log(b);
    if (nAB > 0) s += nAB * log(ab);
    if (nO > 0) s += nO * log(o);
    return s;
  };
  for (it = 1; it <= 2000; ++it) {
    // E-step: split A into AA/AO and B into BB/BO; M-step: count alleles.
    double nAA = nA * p * p / (p * p + 2 * p * r), nAO = nA - nAA;
    double nBB = nB * q * q / (q * q + 2 * q * r), nBO = nB - nBB;
    double np = (2 * nAA + nAO + nAB) / (2 * n), nq = (2 * nBB + nBO + nAB) / (2 * n);
    double nr = 1 - np - nq;
    double change = fabs(np - p) + fabs(nq - q) + fabs(nr - r);
    p = np; q = nq; r = nr;
    if (nt < 200) trace[nt++] = (p > 0 && q > 0 && r > 0) ? loglik(p, q, r) : 0.0;
    if (change < 1e-13) break;
  }
  if (it > 2000) it = 2000;
  Out o(out, cap);
  o.put(p); o.put(q); o.put(r); o.put(it);
  o.put(p > 0 && q > 0 && r > 0 ? loglik(p, q, r) : -INF);
  double e[4] = {n * (p * p + 2 * p * r), n * (q * q + 2 * q * r), n * 2 * p * q, n * r * r};
  double ob[4] = {nA, nB, nAB, nO}, chi2 = 0;
  for (int i = 0; i < 4; ++i) { o.put(e[i]); if (e[i] > 0) chi2 += (ob[i] - e[i]) * (ob[i] - e[i]) / e[i]; }
  o.put(chi2); o.put(chisq_upper(chi2, 1));
  o.put(nt);
  for (int i = 0; i < nt; ++i) o.put(trace[i]);
  return o.done();
}

// ---------------------------------------------------------------------------
// in:  9 genotype counts: AABB AABb AAbb AaBB AaBb Aabb aaBB aaBb aabb
// out: [pAB, pAb, paB, pab, pA, pB, D, D', r2, G, p, iterations, n]
KT_EXPORT(kt_ld) int kt_ld(const double* in, int nin, double* out, int cap) {
  if (nin != 9) return ERR_INPUT;
  double c[9], n = 0;
  for (int i = 0; i < 9; ++i) { if (!is_int(in[i]) || !in_range(in[i], 0, 1e7)) return ERR_INPUT; c[i] = in[i]; n += c[i]; }
  if (n < 1) return ERR_INPUT;
  // Haplotype counts known for sure (everything except double heterozygotes).
  // index: 0 AB, 1 Ab, 2 aB, 3 ab
  double known[4] = {
      2 * c[0] + c[1] + c[3],
      2 * c[2] + c[1] + c[5],
      2 * c[6] + c[3] + c[7],
      2 * c[8] + c[5] + c[7]};
  double dh = c[4];
  double pA = (2 * (c[0] + c[1] + c[2]) + c[3] + c[4] + c[5]) / (2 * n);
  double pB = (2 * (c[0] + c[3] + c[6]) + c[1] + c[4] + c[7]) / (2 * n);
  double h[4] = {pA * pB, pA * (1 - pB), (1 - pA) * pB, (1 - pA) * (1 - pB)};
  // start away from equilibrium so EM can move if the data say so
  h[0] += 0.01; h[3] += 0.01; h[1] = h[1] > 0.01 ? h[1] - 0.01 : h[1]; h[2] = h[2] > 0.01 ? h[2] - 0.01 : h[2];
  int it;
  for (it = 1; it <= 5000; ++it) {
    double cis = h[0] * h[3], trans = h[1] * h[2], w = (cis + trans) > 0 ? cis / (cis + trans) : 0.5;
    double nh[4] = {known[0] + dh * w, known[1] + dh * (1 - w), known[2] + dh * (1 - w), known[3] + dh * w};
    double change = 0;
    for (int k = 0; k < 4; ++k) { nh[k] /= 2 * n; change += fabs(nh[k] - h[k]); h[k] = nh[k]; }
    if (change < 1e-14) break;
  }
  if (it > 5000) it = 5000;
  double D = h[0] * h[3] - h[1] * h[2];
  double pa = 1 - pA, pb = 1 - pB;
  double Dmax = D >= 0 ? fmin(pA * pb, pa * pB) : fmin(pA * pB, pa * pb);
  double Dp = Dmax > 0 ? D / Dmax : 0;
  double den = pA * pa * pB * pb;
  double r2 = den > 0 ? D * D / den : 0;
  // Likelihood-ratio test against linkage equilibrium (haplotype freqs = products).
  auto ll = [&](const double* f) {
    double s = 0;
    for (int k = 0; k < 4; ++k) if (known[k] > 0) s += known[k] * log(fmax(f[k], 1e-300));
    if (dh > 0) s += dh * log(fmax(2 * f[0] * f[3] + 2 * f[1] * f[2], 1e-300));
    return s;
  };
  double eq[4] = {pA * pB, pA * pb, pa * pB, pa * pb};
  double G = 2 * (ll(h) - ll(eq));
  if (G < 0) G = 0;
  Out o(out, cap);
  for (int k = 0; k < 4; ++k) o.put(h[k]);
  o.put(pA); o.put(pB); o.put(D); o.put(Dp); o.put(r2); o.put(G); o.put(chisq_upper(G, 1)); o.put(it); o.put(n);
  return o.done();
}

// ---------------------------------------------------------------------------
// in:  [N diploid, p0, s, replicates, max generations, seed, trajectories to return]
// out: [P(fixed), P(lost), P(segregating), mean fixation time, Kimura u(p0), SE,
//       ntraj, npts, step, values ntraj x npts]
KT_EXPORT(kt_drift) int kt_drift(const double* in, int nin, double* out, int cap) {
  if (nin != 7) return ERR_INPUT;
  if (!is_int(in[0]) || !in_range(in[0], 2, 5000)) return ERR_INPUT;
  if (!in_range(in[1], 0, 1) || !in_range(in[2], -0.5, 0.5)) return ERR_INPUT;
  if (!is_int(in[3]) || !in_range(in[3], 1, 2000) || !is_int(in[4]) || !in_range(in[4], 1, 40000)) return ERR_INPUT;
  if (!is_int(in[5]) || !in_range(in[5], 0, 2147483647.0) || !is_int(in[6]) || !in_range(in[6], 0, 40)) return ERR_INPUT;
  int N = (int)in[0], reps = (int)in[3], maxg = (int)in[4], ntraj = (int)in[6];
  double p0 = in[1], s = in[2];
  if ((double)reps * maxg > 6e6) return ERR_INPUT;  // work budget
  int twoN = 2 * N;
  int start = (int)round(p0 * twoN);
  if (start < 1 || start >= twoN) return ERR_INPUT;
  if (ntraj > reps) ntraj = reps;
  int npts = maxg + 1 < 200 ? maxg + 1 : 200;
  int step = (maxg + npts - 1) / (npts - 1);
  if (step < 1) step = 1;
  npts = maxg / step + 1;
  double* traj = alloc<double>((unsigned long)(ntraj > 0 ? ntraj : 1) * npts);
  if (!traj) return ERR_MEMORY;
  Rng rng((unsigned long long)in[5] * 0x9E3779B97F4A7C15ULL + 99);
  int fixed = 0, lost = 0; double tfix = 0;
  for (int r = 0; r < reps; ++r) {
    int k = start, g = 0;
    if (r < ntraj) traj[r * npts] = (double)k / twoN;
    for (g = 1; g <= maxg && k > 0 && k < twoN; ++g) {
      double p = (double)k / twoN, pp = p * (1 + s) / (1 + p * s);
      k = rng.binomial(twoN, pp);
      if (r < ntraj && g % step == 0) traj[r * npts + g / step] = (double)k / twoN;
    }
    if (r < ntraj) {  // fill the rest with the absorbing value
      for (int gg = g; gg <= maxg; ++gg) if (gg % step == 0) traj[r * npts + gg / step] = (double)k / twoN;
    }
    if (k == twoN) { ++fixed; tfix += g - 1; }
    else if (k == 0) ++lost;
  }
  double pf = (double)fixed / reps;
  double S = 4.0 * N * s;
  double ps = (double)start / twoN;
  double kim = fabs(S) < 1e-9 ? ps : -expm1(-S * ps) / -expm1(-S);
  Out o(out, cap);
  o.put(pf); o.put((double)lost / reps); o.put((double)(reps - fixed - lost) / reps);
  o.put(fixed ? tfix / fixed : NaN); o.put(kim); o.put(sqrt(fmax(kim * (1 - kim), 1e-12) / reps));
  o.put(ntraj); o.put(npts); o.put(step);
  for (int i = 0; i < ntraj * npts; ++i) o.put(traj[i]);
  return o.done();
}

// ---------------------------------------------------------------------------
// in:  [n samples, N diploid, replicates, mu per locus per generation, seed]
// out: [mean TMRCA, theory, sd TMRCA, mean total length, theory, E[S] = mu * E[L], P(TMRCA > 4N),
//       nb, bin width, histogram nb, sample tree: (n-1) x (left, right, time)]
KT_EXPORT(kt_coalescent) int kt_coalescent(const double* in, int nin, double* out, int cap) {
  if (nin != 5) return ERR_INPUT;
  if (!is_int(in[0]) || !in_range(in[0], 2, 200) || !in_range(in[1], 10, 1e7) || !is_int(in[2]) ||
      !in_range(in[2], 10, 50000) || !in_range(in[3], 0, 1e-2) || !is_int(in[4]) || !in_range(in[4], 0, 2147483647.0))
    return ERR_INPUT;
  int n = (int)in[0], reps = (int)in[2];
  double N = in[1], mu = in[3];
  if ((double)n * reps > 4e6) return ERR_INPUT;
  Rng rng((unsigned long long)in[4] + 7777);
  double* tm = alloc<double>(reps);
  if (!tm) return ERR_MEMORY;
  double sumL = 0, sumT = 0, sumT2 = 0; int over = 0;
  for (int r = 0; r < reps; ++r) {
    double t = 0, L = 0;
    for (int k = n; k >= 2; --k) {
      double rate = k * (k - 1) / 2.0 / (2.0 * N);  // generations, diploid population
      double dt = rng.exponential(rate);
      t += dt; L += k * dt;
    }
    tm[r] = t; sumT += t; sumT2 += t * t; sumL += L;
    if (t > 4 * N) ++over;
  }
  double mT = sumT / reps, sd = sqrt(fmax(sumT2 / reps - mT * mT, 0) * reps / (reps - 1.0));
  double h = 0; for (int i = 1; i < n; ++i) h += 1.0 / i;
  Out o(out, cap);
  o.put(mT); o.put(4 * N * (1 - 1.0 / n)); o.put(sd); o.put(sumL / reps); o.put(4 * N * h);
  o.put(mu * sumL / reps); o.put((double)over / reps);
  const int nb = 40;
  double mx = 0; for (int r = 0; r < reps; ++r) mx = fmax(mx, tm[r]);
  double bw = mx > 0 ? mx / nb * 1.0000001 : 1;
  double hist[nb] = {};
  for (int r = 0; r < reps; ++r) hist[(int)(tm[r] / bw) < nb ? (int)(tm[r] / bw) : nb - 1] += 1.0 / reps;
  o.put(nb); o.put(bw);
  for (int b = 0; b < nb; ++b) o.put(hist[b]);
  // One genealogy for drawing: lineages 0..n-1 are samples, internal nodes n..2n-2.
  int live[200]; for (int i = 0; i < n; ++i) live[i] = i;
  int k = n, next = n; double t = 0;
  while (k >= 2) {
    t += rng.exponential(k * (k - 1) / 2.0 / (2.0 * N));
    int a = (int)(rng.uniform() * k); if (a >= k) a = k - 1;
    int b = (int)(rng.uniform() * (k - 1)); if (b >= k - 1) b = k - 2;
    if (b >= a) ++b;
    o.put(live[a]); o.put(live[b]); o.put(t);
    int lo = a < b ? a : b, hi2 = a < b ? b : a;
    live[lo] = next++;
    live[hi2] = live[k - 1];
    --k;
  }
  return o.done();
}

// ---------------------------------------------------------------------------
// Heteroplasmy: each bottleneck round samples N segregating units binomially
// from the current mutant fraction (a Wright-Fisher chain on 0..N).
// in:  [h0, N, rounds t, threshold, nobs, observed levels * nobs]
// out: [mean, variance, Kimura variance, P(>= threshold), P(0), P(1), Nhat, Nlo, Nhi, N+1, distribution]
KT_EXPORT(kt_mito) int kt_mito(const double* in, int nin, double* out, int cap) {
  if (nin < 5) return ERR_INPUT;
  double h0 = in[0], thr = in[3];
  if (!in_range(h0, 0, 1) || !is_int(in[1]) || !in_range(in[1], 1, 600) || !is_int(in[2]) || !in_range(in[2], 1, 40) ||
      !in_range(thr, 0, 1) || !is_int(in[4]) || !in_range(in[4], 0, 500) || nin != 5 + (int)in[4])
    return ERR_INPUT;
  int N = (int)in[1], t = (int)in[2], nobs = (int)in[4];
  for (int i = 0; i < nobs; ++i) if (!in_range(in[5 + i], 0, 1)) return ERR_INPUT;
  double* T = alloc<double>((unsigned long)(N + 1) * (N + 1));
  double* v = alloc<double>(N + 1);
  double* w = alloc<double>(N + 1);
  if (!T || !v || !w) return ERR_MEMORY;
  // Row k: Binomial(N, k/N) probabilities, computed from the mode outwards.
  auto binom_row = [&](double p, double* row) {
    for (int j = 0; j <= N; ++j) row[j] = 0;
    if (p <= 0) { row[0] = 1; return; }
    if (p >= 1) { row[N] = 1; return; }
    int m = (int)floor((N + 1) * p); if (m > N) m = N;
    row[m] = exp(lchoose(N, m) + m * log(p) + (N - m) * log1p(-p));
    for (int j = m; j < N; ++j) row[j + 1] = row[j] * (double)(N - j) / (j + 1) * p / (1 - p);
    for (int j = m; j > 0; --j) row[j - 1] = row[j] * (double)j / (N - j + 1) * (1 - p) / p;
  };
  for (int k = 0; k <= N; ++k) binom_row((double)k / N, T + (unsigned long)k * (N + 1));
  binom_row(h0, v);  // first round samples from the mother's level
  for (int r = 1; r < t; ++r) {
    for (int j = 0; j <= N; ++j) w[j] = 0;
    for (int k = 0; k <= N; ++k) {
      if (v[k] == 0) continue;
      const double* row = T + (unsigned long)k * (N + 1);
      for (int j = 0; j <= N; ++j) w[j] += v[k] * row[j];
    }
    for (int j = 0; j <= N; ++j) v[j] = w[j];
  }
  double mean = 0, m2 = 0, pthr = 0, z = 0;
  for (int j = 0; j <= N; ++j) {
    double x = (double)j / N; z += v[j]; mean += v[j] * x; m2 += v[j] * x * x;
    if (x >= thr - 1e-12) pthr += v[j];
  }
  mean /= z; m2 /= z;
  double var = m2 - mean * mean, kim = h0 * (1 - h0) * (1 - pow(1 - 1.0 / N, t));
  // Method-of-moments bottleneck size from observed offspring levels, with a
  // chi-square interval on the sample variance.
  double Nhat = NaN, Nlo = NaN, Nhi = NaN;
  if (nobs >= 2) {
    double m = 0; for (int i = 0; i < nobs; ++i) m += in[5 + i]; m /= nobs;
    double s2 = 0; for (int i = 0; i < nobs; ++i) s2 += (in[5 + i] - m) * (in[5 + i] - m); s2 /= (nobs - 1);
    double base = m * (1 - m);
    auto toN = [&](double V) {
      double f = V / base;
      if (!(f > 0)) return INF;
      if (f >= 1) return 1.0;
      return 1.0 / (1.0 - pow(1.0 - f, 1.0 / t));
    };
    if (base > 0) {
      int df = nobs - 1;
      // chi-square quantiles by bisection on the tail function
      auto chiq = [&](double p) {
        double lo = 0, hi = 10.0 * df + 100;
        for (int i = 0; i < 200; ++i) { double mid = (lo + hi) / 2; if (chisq_upper(mid, df) > p) lo = mid; else hi = mid; }
        return (lo + hi) / 2;
      };
      Nhat = toN(s2);
      // chiq(p) is the point with upper tail p; a large variance bound means a small N.
      Nlo = toN(s2 * df / chiq(0.975));
      Nhi = toN(s2 * df / chiq(0.025));
    }
  }
  Out o(out, cap);
  o.put(mean); o.put(var); o.put(kim); o.put(pthr / z); o.put(v[0] / z); o.put(v[N] / z);
  o.put(Nhat); o.put(Nlo); o.put(Nhi); o.put(N + 1);
  for (int j = 0; j <= N; ++j) o.put(v[j] / z);
  return o.done();
}
