// eiHMC Dirichlet model with one precinct-level covariate. Same model as ei_hmc_dir.stan, except that each
// group's average support shifts with the covariate on the log-odds scale, as in Rosen, Jiang, King and Tanner
// (2001) and eiPack::ei.MD.bayes(covariate = ).
// Author: Loren Collingwood.
//
// x[j, k] is the covariate in precinct j, centered at group k's voter-weighted mean and divided by its standard
// deviation across precincts.
//   phi[k]          ~ Dirichlet(phi_conc, ..., phi_conc)   group k's support where the covariate is at group k's mean
//   delta[k]                                               slopes of log(support for c / support for choice C)
//   phi_x[j, k, c]  = phi[k, c] exp(delta[k, c] x[j, k]) / sum_c' phi[k, c'] exp(delta[k, c'] x[j, k]),  delta[k, C] = 0
//   theta[j, k]     ~ Dirichlet(kappa[k] * phi_x[j, k]),   smoothly floored and sampled as in ei_hmc_dir.stan
// Slope prior: the contrasts of C independent N(0, delta_sd^2 / 2) terms, so the slope for every pair of choices is
// N(0, delta_sd^2) and the prior does not depend on which choice is the reference.
// With delta = 0 the model is the one in ei_hmc_dir.stan.
data {
  int<lower=1> J;
  int<lower=2> K;
  int<lower=2> C;
  array[J, K] int<lower=0> N;
  array[J, C] int<lower=0> y;
  matrix[J, K] x;
  real<lower=0> phi_conc;
  real<lower=0> kappa_shape;
  real<lower=0> kappa_rate;
  real<lower=0> alpha_floor;  // smooth lower limit on the precinct Dirichlet parameters
  real<lower=0> delta_sd;     // prior standard deviation of each slope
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
  matrix[K, C - 1] delta;
  array[J, K] vector[C] z;
}
transformed parameters {
  array[J, K] simplex[C] theta;
  {
    real f = alpha_floor / log(2);
    for (k in 1:K) {
      vector[C] lphi = log(phi[k]);
      vector[C] d = append_row(delta[k]', 0);
      for (j in 1:J) {
        vector[C] a = f * log1p_exp(kappa[k] * softmax(lphi + d * x[j, k]) / f);
        theta[j, k] = softmax(digamma(a) + sqrt(trigamma(a)) .* z[j, k]);
      }
    }
  }
}
model {
  for (k in 1:K) {
    vector[C] d = append_row(delta[k]', 0);
    phi[k] ~ dirichlet(rep_vector(phi_conc, C));
    target += -dot_self(d - mean(d)) / square(delta_sd);
  }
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
