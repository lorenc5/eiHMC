// eiHMC fast model: collapsed Dirichlet-multinomial R x C ecological inference with pooled group means.
// Author: Loren Collingwood.
//
// Group support is constant across precincts; precinct-level overdispersion is absorbed by phi:
//   y[j] ~ DirichletMultinomial(phi * p[j]),  p[j] = sum_k w[j, k] * beta[k]
//   beta[k] = softmax(A * (m + tau_sd * delta[k])),  delta ~ N(0, I),  m ~ N(0, prior_mu_sd)
// A = scaled Helmert basis of the sum-to-zero subspace (exchangeable across choices; see ei_hmc_rxc.stan).
// K(C-1) + C parameters, so it fits in about a second; it does not produce precinct estimates and is
// vulnerable to contextual effects. Use it for quick checks and large simulation studies.
data {
  int<lower=1> J;
  int<lower=2> K;
  int<lower=2> C;
  array[J, K] int<lower=0> N;
  array[J, C] int<lower=0> y;
  real<lower=0> prior_mu_sd;
  real<lower=0> tau_sd;
}
transformed data {
  matrix[C, C - 1] A = rep_matrix(0, C, C - 1);
  for (i in 1:(C - 1)) {
    real h = 1 / sqrt(2.0 * i * (i + 1));
    for (r in 1:i) A[r, i] = h;
    A[i + 1, i] = -i * h;
  }
  matrix[J, K] w;
  array[J] int n;
  for (j in 1:J) {
    n[j] = sum(y[j]);
    for (k in 1:K) w[j, k] = sum(N[j]) > 0 ? N[j, k] * 1.0 / sum(N[j]) : 0;
  }
}
parameters {
  row_vector[C - 1] m;
  matrix[K, C - 1] delta;
  real<lower=0, upper=11.5> log_phi;
}
transformed parameters {
  matrix[K, C] beta;
  for (k in 1:K) beta[k] = softmax(A * (m + tau_sd * delta[k])')';
}
model {
  real phi = exp(log_phi);
  matrix[J, C] p = w * beta;
  m ~ normal(0, prior_mu_sd);
  to_vector(delta) ~ std_normal();
  log_phi ~ normal(4, 2);
  for (j in 1:J) {
    if (n[j] > 0) {
      row_vector[C] a = phi * p[j];
      target += lgamma(phi) - lgamma(n[j] + phi);
      for (c in 1:C) target += lgamma(y[j, c] + a[c]) - lgamma(a[c]);
    }
  }
}
generated quantities {
  real phi = exp(log_phi);
}
