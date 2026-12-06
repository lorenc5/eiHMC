// eiHMC: precinct-level Bayesian R x C ecological inference estimated by Hamiltonian Monte Carlo (RxC-HMC).
// Author: Loren Collingwood.
//
// Precinct j has N[j, k] voters in group k and y[j, c] votes for choice c (choice C is the reference).
// Group k's support in precinct j is logistic-normal around a district-level mean:
//   eta[j, k] = mu[k] + s[k] * z[j, k],  z ~ N(0, I),  b[j, k] = softmax(eta[j, k], 0)
// Groups are pooled toward each other, not toward 1/C:
//   mu[k] = m + tau_sd * delta[k],  delta ~ N(0, I),  m ~ N(0, prior_mu_sd)
// Precinct spread: s[k] ~ half-normal(0, s_sd). Likelihood (cell counts integrated out):
//   y[j] ~ multinomial(sum_k w[j, k] * b[j, k]),  w[j, k] = N[j, k] / sum_k N[j, k]
// District support: beta[k, c] = sum_j N[j, k] b[j, k, c] / sum_j N[j, k], for every draw.
data {
  int<lower=1> J;
  int<lower=2> K;
  int<lower=2> C;
  array[J, K] int<lower=0> N;
  array[J, C] int<lower=0> y;
  real<lower=0> prior_mu_sd;
  real<lower=0> tau_sd;
  real<lower=0> s_sd;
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
  row_vector[C - 1] m;
  matrix[K, C - 1] delta;
  vector<lower=0>[K] s;
  array[J] matrix[K, C - 1] z;
}
transformed parameters {
  matrix[K, C - 1] mu;
  for (k in 1:K) mu[k] = m + tau_sd * delta[k];
}
model {
  m ~ normal(0, prior_mu_sd);
  to_vector(delta) ~ std_normal();
  s ~ normal(0, s_sd);
  for (j in 1:J) {
    to_vector(z[j]) ~ std_normal();
    if (keep[j]) {
      matrix[K, C - 1] eta = mu + diag_pre_multiply(s, z[j]);
      vector[C] lp;
      matrix[K, C] lb;
      for (k in 1:K) lb[k] = log_softmax(append_row(eta[k]', 0))';
      for (c in 1:C) lp[c] = log_sum_exp(logw[j] + col(lb, c));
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
      matrix[K, C - 1] eta = mu + diag_pre_multiply(s, z[j]);
      for (k in 1:K) {
        b[j][k] = softmax(append_row(eta[k]', 0))';
        V[k] += N[j, k] * b[j][k];
      }
    }
    for (k in 1:K) beta[k] = Ngroup[k] > 0 ? V[k] / Ngroup[k] : rep_row_vector(1.0 / C, C);
  }
}
