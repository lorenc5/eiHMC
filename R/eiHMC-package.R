#' eiHMC: Precinct-Level Bayesian R x C Ecological Inference
#'
#' @description
#' Racially polarized voting (RPV) analysis relies on ecological inference (EI) from
#' precinct returns. The standard R x C model (`eiPack::ei.MD.bayes()`, called by
#' `eiCompare::ei_rxc()`) places a prior that pulls every group's support toward an
#' equal split across candidates (1/C) and is sampled by random-walk Metropolis,
#' which in small or racially similar jurisdictions understates minority cohesion and
#' often fails to converge. `eiHMC` keeps the R x C framework (all groups and
#' candidates in one model, bounded estimates that sum to one, precinct-level
#' estimates by group) but
#' * pools groups toward each other and toward the jurisdiction's observed level of
#'   support instead of toward 1/C, and
#' * integrates out the cell counts and samples with Hamiltonian Monte Carlo (Stan),
#'   which converges in a standard run and reports when it has not.
#'
#' Main functions:
#' * [ei_hmc()]: fit the model (`model = "dirichlet"`, the default, a
#'   multinomial-Dirichlet model with a uniform prior on average support; or
#'   `model = "bounded"`, the same model with exact precinct Dirichlets and imputed vote
#'   counts, so every draw satisfies the deterministic bounds). Returns an
#'   `eiCompare`-style object.
#' * [ei_hmc_diag()]: convergence diagnostics (R-hat, effective sample size,
#'   divergences, tree depth, E-BFMI) with plain-language advice.
#' * [precinct_estimates()]: tidy precinct-by-group-by-candidate estimates.
#' * [rpv_gap()]: posterior of between-group differences (polarization test).
#' * [ei_bounds()]: deterministic (Duncan-Davis) bounds by precinct and district.
#' * [check_ei_data()]: screens precinct data (negative or missing values, counts in
#'   place of proportions, shares that do not sum to 1).
#' * [prior_sensitivity()], [lump_candidates()], [sim_rxc()].
#' * Plots: [plot_estimates()], [plot_precinct()], [plot_gap()], [plot_trace()].
#' * Interoperability: [hmc_rpvDF()] / [rpvDF_build()] (for `eiExpand::rpv_plot()`
#'   and `eiCompare::rpv_coef_plot()`), [ei_compare_table()].
#'
#' Example data: [corona2014], [ramapo2017], [toy_rxc].
#'
#' @docType package
#' @name eiHMC-package
#' @aliases eiHMC
#' @useDynLib eiHMC, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstan sampling
#' @importFrom rstantools rstan_config
#' @importFrom RcppParallel RcppParallelLibs
#'
#' @references
#' Collingwood, L., Oskooii, K., and Barreto, M. Navigating Ecological Inference in
#' Challenging Data Environments. Working paper.
#'
#' Rosen, O., Jiang, W., King, G., and Tanner, M. A. (2001). Bayesian and frequentist
#' inference for ecological inference: the R x C case. *Statistica Neerlandica*
#' 55(2): 134-156.
#'
#' Carpenter, B., et al. (2017). Stan: a probabilistic programming language.
#' *Journal of Statistical Software* 76(1).
"_PACKAGE"

utils::globalVariables(c(
  "mean", "ci_lower", "ci_upper", "race", "cand", "share", "estimate",
  "lower", "upper", "gap", "draw", "value", "chain", "iteration", "parameter", "precinct", "group_share", "group"
))
