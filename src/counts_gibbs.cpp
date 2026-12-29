// Bounds-enforcing R x C sampler for ei_hmc(model = "bounded").
// Model: phi_k ~ Dirichlet(phi_conc), kappa_k ~ Gamma(kshape, krate),
//        theta_jk ~ Dirichlet(kappa_k phi_k), N_jk. ~ Multinomial(n_jk, theta_jk),
// observed: each precinct's group totals n_jk and candidate totals y_jc.
// theta is integrated out (Dirichlet-multinomial), so the state is the integer
// group-by-candidate table of every precinct plus alpha_k = kappa_k phi_k.
// Counts: exact Gibbs draws on every 2 x 2 subtable, which keep both sets of totals, so
// every draw satisfies the deterministic bounds. Hyperparameters: slice sampling on
// log alpha_kc, coordinate-wise plus a joint move along the all-ones direction (kappa).
// The inner loops avoid transcendental calls where they can: the count step multiplies
// ratios on the linear scale, and each coordinate update recomputes only the terms that change.
// Precinct support, when requested, is drawn from theta_jk | N_jk ~ Dirichlet(alpha_k + N_jk).
// With a covariate (counts_gibbs_cov_cpp, at the end of the file) alpha varies by precinct:
// alpha_jkc = kappa_k phi_jkc, phi_jkc proportional to phi_kc exp(delta_kc x_jk), delta_kC = 0.
#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

struct State {
  int J, K, C;
  std::vector<int> n;  // J*K*C, index (j*K + k)*C + c
  int& at(int j, int k, int c) { return n[(j * K + k) * C + c]; }
};

// One Gibbs pass over every 2 x 2 sub-table (rows k < l, columns c < d) of every precinct.
// With the other cells fixed, x = N_jkc determines the sub-table; its conditional is
// proportional to prod over the four cells of Gamma(alpha + N) / N!. The weights are built
// on the linear scale from successive ratios (no log or exp in the inner loop) and
// rescaled if they grow large. alpha holds K*C values, or K*C values per precinct when
// stride = K*C (the covariate model); stride = 0 uses the same values in every precinct.
static void count_sweep(State& s, const std::vector<double>& alpha, std::vector<double>& w, int stride = 0) {
  const int C = s.C;
  for (int j = 0; j < s.J; ++j)
    for (int k = 0; k < s.K - 1; ++k)
      for (int l = k + 1; l < s.K; ++l) {
        int* rk_ = &s.at(j, k, 0); int* rl_ = &s.at(j, l, 0);
        const double* ak = &alpha[j * stride + k * C]; const double* al = &alpha[j * stride + l * C];
        for (int c = 0; c < C - 1; ++c)
          for (int d = c + 1; d < C; ++d) {
            int rk = rk_[c] + rk_[d], rl = rl_[c] + rl_[d], cc = rk_[c] + rl_[c];
            int lo = std::max(0, cc - rl), hi = std::min(rk, cc);
            if (hi <= lo) continue;
            const double akc = ak[c], akd = ak[d], alc = al[c], ald = al[d];
            int m = hi - lo + 1;
            if ((int)w.size() < m) w.resize(m);
            double a = lo, b = rk - lo, e = cc - lo, f = rl - cc + lo;  // cells at x = lo
            double cur = 1.0, tot = 1.0;
            w[0] = 1.0;
            for (int i = 1; i < m; ++i) {
              cur *= ((akc + a) * b * e * (ald + f)) / ((a + 1.0) * (akd + b - 1.0) * (alc + e - 1.0) * (f + 1.0));
              if (cur > 1e250) {  // rescale to avoid overflow
                for (int q = 0; q < i; ++q) w[q] *= 1e-250;
                tot *= 1e-250; cur *= 1e-250;
              }
              w[i] = cur; tot += cur;
              a += 1.0; b -= 1.0; e -= 1.0; f += 1.0;
            }
            double u = R::unif_rand() * tot, acc = 0.0; int pick = m - 1;
            for (int i = 0; i < m; ++i) { acc += w[i]; if (u <= acc) { pick = i; break; } }
            int x = lo + pick;
            rk_[c] = x; rk_[d] = rk - x; rl_[c] = cc - x; rl_[d] = rl - cc + x;
          }
      }
}

// Group k's counts, gathered once per hyperparameter update: for each candidate the
// precincts' nonzero counts, and the precincts' nonzero group totals.
struct GroupCounts {
  std::vector<std::vector<int>> v;  // v[c]: nonzero N_jkc
  std::vector<int> n;               // nonzero n_jk
};

static void gather(State& s, int k, GroupCounts& g) {
  g.v.assign(s.C, std::vector<int>());
  g.n.clear();
  for (int j = 0; j < s.J; ++j) {
    int nj = 0;
    for (int c = 0; c < s.C; ++c) { int v = s.at(j, k, c); nj += v; if (v > 0) g.v[c].push_back(v); }
    if (nj > 0) g.n.push_back(nj);
  }
}

// sum_j [lgamma(a + N_jc) - lgamma(a)] over precincts with N_jc > 0
static double term_c(const std::vector<int>& v, double a) {
  if (v.empty()) return 0.0;
  double t = -(double)v.size() * std::lgamma(a);
  for (int x : v) t += std::lgamma(a + x);
  return t;
}
// sum_j [lgamma(kappa) - lgamma(kappa + n_jk)] over precincts with n_jk > 0
static double term_k(const std::vector<int>& n, double kap) {
  double t = (double)n.size() * std::lgamma(kap);
  for (int x : n) t -= std::lgamma(kap + x);
  return t;
}
// prior on log alpha: Gamma(kappa) * Dirichlet(phi; phi_conc) / kappa^(C-1), plus the
// log-alpha Jacobian sum(log alpha)
static double lprior(const double* la, int C, double kap, double phi_conc, double kshape, double krate) {
  double sla = 0.0; for (int c = 0; c < C; ++c) sla += la[c];
  double lk = std::log(kap);
  return (kshape - 1.0) * lk - krate * kap + (phi_conc - 1.0) * (sla - C * lk) - (C - 1.0) * lk + sla;
}

// Slice sampling for group k's log alpha: one coordinate at a time (only that coordinate's
// term and the kappa term change), then along the all-ones direction (kappa, phi fixed).
static void slice_alpha(State& s, int k, std::vector<double>& la, GroupCounts& g,
                        double phi_conc, double kshape, double krate) {
  const int C = s.C; double* x = &la[k * C]; const double w = 1.0;
  gather(s, k, g);
  double kap = 0.0; for (int c = 0; c < C; ++c) kap += std::exp(x[c]);
  for (int c = 0; c < C; ++c) {
    const double x0 = x[c], a0 = std::exp(x0), krest = kap - a0;
    auto lp = [&](double xc) {
      double a = std::exp(xc), kk = krest + a;
      double save = x[c]; x[c] = xc;
      double r = term_c(g.v[c], a) + term_k(g.n, kk) + lprior(x, C, kk, phi_conc, kshape, krate);
      x[c] = save; return r;
    };
    double logy = lp(x0) + std::log(R::unif_rand());
    double L = x0 - w * R::unif_rand(), R_ = L + w; int st = 0;
    while (st < 50 && lp(L) > logy) { L -= w; ++st; }
    st = 0; while (st < 50 && lp(R_) > logy) { R_ += w; ++st; }
    double xn = x0;
    for (int t = 0; t < 200; ++t) {
      double x1 = L + R::unif_rand() * (R_ - L);
      if (lp(x1) > logy) { xn = x1; break; }
      if (x1 < x0) L = x1; else R_ = x1;
    }
    x[c] = xn; kap = krest + std::exp(xn);
  }
  std::vector<double> x0(x, x + C), xt(C);
  auto lps = [&](double dd) {
    double ed = std::exp(dd), r = 0.0;
    for (int c = 0; c < C; ++c) { xt[c] = x0[c] + dd; r += term_c(g.v[c], std::exp(xt[c])); }
    return r + term_k(g.n, kap * ed) + lprior(xt.data(), C, kap * ed, phi_conc, kshape, krate);
  };
  double logy = lps(0.0) + std::log(R::unif_rand());
  double L = -w * R::unif_rand(), R_ = L + w; int st = 0;
  while (st < 50 && lps(L) > logy) { L -= w; ++st; }
  st = 0; while (st < 50 && lps(R_) > logy) { R_ += w; ++st; }
  double dn = 0.0;
  for (int t = 0; t < 200; ++t) {
    double d1 = L + R::unif_rand() * (R_ - L);
    if (lps(d1) > logy) { dn = d1; break; }
    if (d1 < 0) L = d1; else R_ = d1;
  }
  for (int c = 0; c < C; ++c) x[c] = x0[c] + dn;
}

// [[Rcpp::export]]
List counts_gibbs_cpp(IntegerMatrix Nrow, IntegerMatrix Ycol, int iter, int warmup, int thin,
                      double phi_conc, double kshape, double krate, NumericVector la0, bool precinct) {
  int J = Nrow.nrow(), K = Nrow.ncol(), C = Ycol.ncol();
  State s; s.J = J; s.K = K; s.C = C; s.n.assign(J * K * C, 0);
  // northwest-corner start: a table that matches both sets of totals in each precinct
  for (int j = 0; j < J; ++j) {
    std::vector<int> r(K), cl(C);
    for (int k = 0; k < K; ++k) r[k] = Nrow(j, k);
    for (int c = 0; c < C; ++c) cl[c] = Ycol(j, c);
    int k = 0, c = 0;
    while (k < K && c < C) {
      int v = std::min(r[k], cl[c]); s.at(j, k, c) = v; r[k] -= v; cl[c] -= v;
      if (r[k] == 0) ++k; else ++c;
    }
  }
  std::vector<double> la(la0.begin(), la0.end()), alpha(K * C), lw(64), g(C);
  GroupCounts gc;
  int S = (iter - warmup) / thin;
  NumericMatrix beta(S, K * C), lalpha(S, K * C);
  NumericVector b(precinct ? (R_xlen_t)S * J * K * C : 0);  // draw-major: ((r*J + j)*K + k)*C + c
  std::vector<double> nk(K, 0.0);
  for (int j = 0; j < J; ++j) for (int k = 0; k < K; ++k) nk[k] += Nrow(j, k);
  for (int t = 0; t < iter; ++t) {
    for (int i = 0; i < K * C; ++i) alpha[i] = std::exp(la[i]);
    count_sweep(s, alpha, lw);
    for (int k = 0; k < K; ++k) slice_alpha(s, k, la, gc, phi_conc, kshape, krate);
    if (t >= warmup && (t - warmup) % thin == 0 && (t - warmup) / thin < S) {
      int r = (t - warmup) / thin;
      for (int k = 0; k < K; ++k) for (int c = 0; c < C; ++c) {
        double v = 0.0; for (int j = 0; j < J; ++j) v += s.at(j, k, c);
        beta(r, k * C + c) = nk[k] > 0 ? v / nk[k] : 1.0 / C;
        lalpha(r, k * C + c) = la[k * C + c];
      }
      // drawn whether or not they are kept, so `precinct` does not change the random stream
      for (int j = 0; j < J; ++j) for (int k = 0; k < K; ++k) {
        double tot = 0.0;
        for (int c = 0; c < C; ++c) { g[c] = R::rgamma(std::exp(la[k * C + c]) + s.at(j, k, c), 1.0); tot += g[c]; }
        if (precinct) for (int c = 0; c < C; ++c) b[(((R_xlen_t)r * J + j) * K + k) * C + c] = tot > 0 ? g[c] / tot : 1.0 / C;
      }
    }
    if (t % 100 == 0) Rcpp::checkUserInterrupt();
  }
  return List::create(_["beta"] = beta, _["lalpha"] = lalpha, _["b"] = b);
}

// ---- Covariate version -------------------------------------------------------------------

// Group k's log density in its own parameters p = (log alpha_k1..log alpha_kC at the group's
// mean of the covariate, delta_k1..delta_k,C-1), given its counts. x is J x K, column-major.
struct GroupCov {
  std::vector<int> n, v;   // group totals and counts (row-major, C per row) where n_jk > 0
  std::vector<double> x;   // covariate in those precincts
};

static double lp_cov(const double* p, const GroupCov& g, int C, double phi_conc, double kshape,
                     double krate, double delta_sd, std::vector<double>& e) {
  double kap = 0.0, md = 0.0, ssd = 0.0;
  for (int c = 0; c < C; ++c) kap += std::exp(p[c]);
  if (!(kap > 0.0) || !std::isfinite(kap)) return R_NegInf;
  // slope prior: contrasts of C independent N(0, delta_sd^2 / 2) terms (delta_kC = 0)
  for (int c = 0; c < C - 1; ++c) md += p[C + c];
  md /= C;
  for (int c = 0; c < C - 1; ++c) ssd += (p[C + c] - md) * (p[C + c] - md);
  ssd += md * md;
  double r = lprior(p, C, kap, phi_conc, kshape, krate) - ssd / (delta_sd * delta_sd);
  const double lgk = std::lgamma(kap);
  for (size_t i = 0; i < g.n.size(); ++i) {
    double mx = R_NegInf, tot = 0.0;
    for (int c = 0; c < C; ++c) { e[c] = p[c] + (c < C - 1 ? p[C + c] * g.x[i] : 0.0); mx = std::max(mx, e[c]); }
    for (int c = 0; c < C; ++c) { e[c] = std::exp(e[c] - mx); tot += e[c]; }
    r += lgk - std::lgamma(kap + g.n[i]);
    for (int c = 0; c < C; ++c) {
      int v = g.v[i * C + c];
      if (v > 0) {
        double a = std::max(kap * e[c] / tot, 1e-300);
        r += std::lgamma(a + v) - std::lgamma(a);
      }
    }
  }
  return r;
}

// Slice update of p along direction dir (stepping out, then shrinkage), width w.
template <class F>
static void slice_dir(std::vector<double>& p, const std::vector<double>& dir, double w, F lp) {
  const std::vector<double> p0 = p;
  auto at = [&](double t) { for (size_t i = 0; i < p.size(); ++i) p[i] = p0[i] + t * dir[i]; return lp(p); };
  double logy = at(0.0) + std::log(R::unif_rand());
  double L = -w * R::unif_rand(), R_ = L + w; int st = 0;
  while (st < 50 && at(L) > logy) { L -= w; ++st; }
  st = 0; while (st < 50 && at(R_) > logy) { R_ += w; ++st; }
  for (int i = 0; i < 200; ++i) {
    double t = L + R::unif_rand() * (R_ - L);
    if (at(t) > logy) return;  // p is left at the accepted point
    if (t < 0) L = t; else R_ = t;
  }
  p = p0;
}

// [[Rcpp::export]]
List counts_gibbs_cov_cpp(IntegerMatrix Nrow, IntegerMatrix Ycol, NumericMatrix x, int iter, int warmup,
                          int thin, double phi_conc, double kshape, double krate, double delta_sd,
                          NumericVector la0, NumericVector delta0, bool precinct) {
  const int J = Nrow.nrow(), K = Nrow.ncol(), C = Ycol.ncol(), D = 2 * C - 1;
  State s; s.J = J; s.K = K; s.C = C; s.n.assign(J * K * C, 0);
  for (int j = 0; j < J; ++j) {  // northwest-corner start, as in counts_gibbs_cpp
    std::vector<int> r(K), cl(C);
    for (int k = 0; k < K; ++k) r[k] = Nrow(j, k);
    for (int c = 0; c < C; ++c) cl[c] = Ycol(j, c);
    int k = 0, c = 0;
    while (k < K && c < C) {
      int v = std::min(r[k], cl[c]); s.at(j, k, c) = v; r[k] -= v; cl[c] -= v;
      if (r[k] == 0) ++k; else ++c;
    }
  }
  std::vector<std::vector<double>> par(K, std::vector<double>(D));
  for (int k = 0; k < K; ++k) {
    for (int c = 0; c < C; ++c) par[k][c] = la0[k * C + c];
    for (int c = 0; c < C - 1; ++c) par[k][C + c] = delta0[k * (C - 1) + c];
  }
  std::vector<double> alpha(J * K * C), lw(64), g(C), e(C), dir(D);
  std::vector<double> nk(K, 0.0);
  for (int j = 0; j < J; ++j) for (int k = 0; k < K; ++k) nk[k] += Nrow(j, k);
  const int S = (iter - warmup) / thin;
  NumericMatrix beta(S, K * C), lalpha(S, K * C), delta(S, K * (C - 1));
  NumericVector b(precinct ? (R_xlen_t)S * J * K * C : 0);
  auto set_alpha = [&]() {
    for (int k = 0; k < K; ++k) {
      const std::vector<double>& p = par[k];
      double kap = 0.0; for (int c = 0; c < C; ++c) kap += std::exp(p[c]);
      for (int j = 0; j < J; ++j) {
        double mx = R_NegInf, tot = 0.0;
        for (int c = 0; c < C; ++c) { e[c] = p[c] + (c < C - 1 ? p[C + c] * x(j, k) : 0.0); mx = std::max(mx, e[c]); }
        for (int c = 0; c < C; ++c) { e[c] = std::exp(e[c] - mx); tot += e[c]; }
        for (int c = 0; c < C; ++c) alpha[(j * K + k) * C + c] = std::max(kap * e[c] / tot, 1e-300);
      }
    }
  };
  GroupCov gc;
  set_alpha();
  for (int t = 0; t < iter; ++t) {
    count_sweep(s, alpha, lw, K * C);
    for (int k = 0; k < K; ++k) {
      gc.n.clear(); gc.v.clear(); gc.x.clear();
      for (int j = 0; j < J; ++j) if (Nrow(j, k) > 0) {
        gc.n.push_back(Nrow(j, k)); gc.x.push_back(x(j, k));
        for (int c = 0; c < C; ++c) gc.v.push_back(s.at(j, k, c));
      }
      auto lp = [&](const std::vector<double>& p) {
        return lp_cov(p.data(), gc, C, phi_conc, kshape, krate, delta_sd, e);
      };
      for (int i = 0; i < D; ++i) {  // each log alpha and each slope
        std::fill(dir.begin(), dir.end(), 0.0); dir[i] = 1.0;
        slice_dir(par[k], dir, 1.0, lp);
      }
      for (int i = 0; i < D; ++i) dir[i] = i < C ? 1.0 : 0.0;  // kappa, with phi and slopes fixed
      slice_dir(par[k], dir, 1.0, lp);
    }
    set_alpha();
    if (t >= warmup && (t - warmup) % thin == 0 && (t - warmup) / thin < S) {
      const int r = (t - warmup) / thin;
      for (int k = 0; k < K; ++k) {
        for (int c = 0; c < C; ++c) {
          double v = 0.0; for (int j = 0; j < J; ++j) v += s.at(j, k, c);
          beta(r, k * C + c) = nk[k] > 0 ? v / nk[k] : 1.0 / C;
          lalpha(r, k * C + c) = par[k][c];
        }
        for (int c = 0; c < C - 1; ++c) delta(r, k * (C - 1) + c) = par[k][C + c];
      }
      for (int j = 0; j < J; ++j) for (int k = 0; k < K; ++k) {
        double tot = 0.0;
        for (int c = 0; c < C; ++c) { g[c] = R::rgamma(alpha[(j * K + k) * C + c] + s.at(j, k, c), 1.0); tot += g[c]; }
        if (precinct) for (int c = 0; c < C; ++c) b[(((R_xlen_t)r * J + j) * K + k) * C + c] = tot > 0 ? g[c] / tot : 1.0 / C;
      }
    }
    if (t % 100 == 0) Rcpp::checkUserInterrupt();
  }
  return List::create(_["beta"] = beta, _["lalpha"] = lalpha, _["delta"] = delta, _["b"] = b);
}
