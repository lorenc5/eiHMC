// eiHMC Dirichlet model: precinct-level Bayesian R x C ecological inference with a mean/concentration
// multinomial-Dirichlet hierarchy, estimated by Hamiltonian Monte Carlo.
// Author: Loren Collingwood.
//
// Precinct j has N[j, k] voters in group k and y[j, c] votes for choice c.
//   phi[k]      ~ Dirichlet(phi_conc, ..., phi_conc)   group k's average support (default phi_conc = 1: uniform over
//                                                      the simplex, so no pull toward an equal split across choices)
//   kappa[k]    ~ Gamma(kappa_shape, kappa_rate)       how tightly precincts cluster around phi[k]
//   theta[j, k] ~ Dirichlet(alpha[k]),  alpha[k] = smooth floor of kappa[k] * phi[k]  (>= alpha_floor)
//   y[j]        ~ Multinomial(sum_k w[j, k] * theta[j, k]),  w[j, k] = N[j, k] / sum_k N[j, k]
// For reliable sampling, each precinct Dirichlet is represented by the matched logistic-normal of its log-gamma
// form (log g_c, g_c ~ Gamma(alpha_c, 1), has mean digamma(alpha_c) and variance trigamma(alpha_c)), sampled with
// non-centered standard normals. The exact Dirichlet hierarchy forms a funnel that NUTS cannot explore (R-hat and
// divergence failures); the matched approximation is close whenever alpha_c is not small, which the floor ensures.
// The multinomial is an approximation to the exact likelihood (a convolution of group-specific multinomials).
// District support: beta[k, c] = sum_j N[j, k] theta[j, k, c] / sum_j N[j, k], for every draw.
data {
  int<lower=1> J;
  int<lower=2> K;
  int<lower=2> C;
  array[J, K] int<lower=0> N;
  array[J, C] int<lower=0> y;
  real<lower=0> phi_conc;
  real<lower=0> kappa_shape;
  real<lower=0> kappa_rate;
  real<lower=0> alpha_floor;  // smooth lower limit on the precinct Dirichlet parameters
}
transformed data {
  array[J] vector[K] logw;
  array[J] int keep;
  vector[K] Ngroup = rep_vector(0, K);
  for (j in 1:J) {
    real tot = sum(N[j]);
    keep[j] = tot > 0 && sum(y[j]) > 0;
    for (k in 1:K) {
      logw[j][k] = (N[j, k] > 0 && tot > 0) ? log(N[j, k] / tot) : negative_infinity();
      Ngroup[k] += N[j, k];
    }
  }
}
parameters {
  array[K] simplex[C] phi;
  vector<lower=0>[K] kappa;
  array[J, K] vector[C] z;
}
transformed parameters {
  // precinct support: logistic-normal matched to Dirichlet(kappa * phi) through the log-gamma representation
  // (log g_c, g_c ~ Gamma(alpha_c, 1), has mean digamma(alpha_c) and variance trigamma(alpha_c)); non-centered
  array[J, K] simplex[C] theta;
  {
    for (k in 1:K) {
      // smooth floor: a = f * log(1 + exp(kappa * phi / f)) ~ kappa * phi when that is well above f; >= f * log(2)
      real f = alpha_floor / log(2);
      vector[C] a = f * log1p_exp(kappa[k] * phi[k] / f);
      vector[C] m;
      vector[C] sd;
      for (c in 1:C) { m[c] = digamma(a[c]); sd[c] = sqrt(trigamma(a[c])); }
      for (j in 1:J) theta[j, k] = softmax(m + sd .* z[j, k]);
    }
  }
}
model {
  for (k in 1:K) phi[k] ~ dirichlet(rep_vector(phi_conc, C));
  kappa ~ gamma(kappa_shape, kappa_rate);
  for (j in 1:J) {
    for (k in 1:K) z[j, k] ~ std_normal();
    if (keep[j]) {
      vector[C] lp;
      for (c in 1:C) {
        vector[K] t;
        for (k in 1:K) t[k] = logw[j][k] + log(theta[j, k, c]);
        lp[c] = log_sum_exp(t);
      }
      y[j] ~ multinomial_logit(lp);
    }
  }
}
generated quantities {
  matrix[K, C] beta;              // district support of group k for choice c (rows sum to 1)
  array[J] matrix[K, C] b;        // precinct support: b[j][k, c]
  {
    matrix[K, C] V = rep_matrix(0, K, C);
    for (j in 1:J) {
      for (k in 1:K) {
        b[j][k] = theta[j, k]';
        V[k] += N[j, k] * b[j][k];
      }
    }
    for (k in 1:K) beta[k] = Ngroup[k] > 0 ? V[k] / Ngroup[k] : rep_row_vector(1.0 / C, C);
  }
}
