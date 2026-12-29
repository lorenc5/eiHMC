# eiHMC 0.4.0

* New `covariate` argument in `ei_hmc()`, for `model = "dirichlet"` and
  `model = "bounded"`: one precinct-level covariate, given as a formula (`~ x`, as in
  `eiPack::ei.MD.bayes()`) or a column name. Each group's average support then shifts with
  the covariate on the log-odds scale. `delta_sd` sets the prior on the slopes. The slopes
  are in the `covariate` element of the fit and are shown by `print()` and `summary()`.
  `ei_hmc()` warns when the covariate is strongly correlated with a group's share of the
  precinct, where its effect is hard to separate from differences between groups.
* `prior_sensitivity()` refits a covariate fit with its covariate, and its default grid then
  also varies `delta_sd`.
* Fits without a covariate are unchanged.

# eiHMC 0.3.1

* `model = "counts"` in `ei_hmc()` is renamed `model = "bounded"`, after what it
  provides: every draw satisfies the deterministic bounds. `model = "counts"` still
  works as an alias and gives identical results. Fits of the bounded model now have
  `model = "bounded"` and `type = "RxC (Dirichlet, bounded)"`.
* `print()` for `ei_hmc_diag()` now shows R-hat to three decimals and effective sample
  sizes as whole numbers. It previously rounded every value to three significant
  digits, so an R-hat of 1.005 printed as 1.01.

# eiHMC 0.3.0

* New `model = "counts"` in `ei_hmc()`: the multinomial-Dirichlet hierarchy with the
  default model's priors, exact precinct Dirichlets, and imputed group-by-candidate
  counts that match each precinct's group and candidate totals, so every draw satisfies
  the deterministic bounds. Sampled by exact Gibbs updates of the counts and slice
  sampling of the hyperparameters (C++), with thinning (`thin`, default 50), several
  chains, and the same diagnostics, precinct estimates, gaps and plots as the other
  models.
* New `thin` argument for every model. `samples` is now the number of draws kept per
  chain for every model: each chain runs `samples * thin` post-warmup iterations. The
  default `thin` is 1 for the Stan models, so their results are unchanged.

# eiHMC 0.2.1

* `sim_rxc()` gains `max_share` and `profile`: for two groups, precinct minority
  shares can be set by the share of the most-minority precinct, either spread
  between near 0 and the maximum (`"spread"`) or with one precinct at the maximum
  and the rest up to half of it (`"outlier"`). This is the design used to calibrate
  RPV methods by minority concentration.
* New data set `corona2014`: the 2014 Corona, California, city council election
  (six candidates; Hispanic, Asian and white voters), from `eiCompare`.
* `ramapo2017` now has three groups: Black, white, and other (Latino voters are
  combined with the other category).

# eiHMC 0.2.0

* New default model, `model = "dirichlet"`: the multinomial-Dirichlet model of
  `eiPack` with a Dirichlet(1, ..., 1) prior on each group's average support instead
  of `eiPack`'s Dirichlet(4, ..., 4), which pulls every group toward an equal split
  across candidates. Precinct Dirichlets are sampled through a matched logistic-normal
  representation (with a smooth floor, `alpha_floor`) because the exact hierarchy is
  a funnel the sampler cannot explore. New arguments `phi_conc`, `kappa_shape`,
  `kappa_rate`, `alpha_floor`.
* The logistic-normal model is now `model = "logistic"` (`"precinct"` still works,
  with a message). Its candidate log-odds now use an exchangeable (sum-to-zero)
  coding, so estimates no longer depend on the order of `cand_cols`.
* Removed `model = "fast"`.
* Default run length is now 1,000 warmup and 1,000 sampling iterations per chain
  (was 500 and 500).
* Convergence checks cover the hyperparameters and log density as well as district
  support, use one effective-sample-size threshold (100 per chain), and Stan's own
  warnings are kept in `stan_warnings` instead of being suppressed.
* Candidate remainders above 0.5% of a precinct are modeled as `other_choice` instead
  of being added to the largest candidate.
* `prior_sensitivity()` chooses a default grid for the fitted model.

# eiHMC 0.1.0

* First version.
