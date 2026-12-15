#' Convergence diagnostics for a stanfit
#'
#' Computes the convergence summaries used throughout `eiHMC` for any `stanfit`
#' object: maximum rank-normalized R-hat, minimum bulk and tail effective sample
#' size, divergent transitions, transitions that hit the maximum tree depth, and the
#' minimum E-BFMI across chains. Exported so other packages built on Stan (for
#' example `eiNominate`) can report diagnostics in the same format.
#'
#' @param fit A `stanfit` object.
#' @param pars Parameters whose R-hat and effective sample sizes are summarized
#'   (default `"beta"`, district support; [ei_hmc()] also includes `mu`, `s` and
#'   `lp__`). Parameters not saved in `fit` are skipped.
#' @param secs Optional run time in seconds, stored in the result.
#' @return A one-row data.frame with `max_rhat`, `min_ess_bulk`, `min_ess_tail`,
#'   `divergences`, `max_treedepth_hits`, `min_ebfmi`, `seconds`.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' stan_diagnostics(fit$stat_objects)
#' @export
stan_diagnostics <- function(fit, pars = "beta", secs = NA_real_) {
  if (!inherits(fit, "stanfit")) stop("`fit` must be a stanfit object.", call. = FALSE)
  pars <- intersect(pars, c(fit@model_pars, "lp__"))
  arr <- rstan::extract(fit, pars = pars, permuted = FALSE)
  rh <- apply(arr, 3, rstan::Rhat)
  eb <- apply(arr, 3, rstan::ess_bulk)
  et <- apply(arr, 3, rstan::ess_tail)
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  md <- fit@stan_args[[1]]$control$max_treedepth
  if (is.null(md)) md <- 10
  ebfmi <- tryCatch(as.numeric(rstan::get_bfmi(fit)), error = function(e) NA_real_)
  data.frame(
    max_rhat = max(rh, na.rm = TRUE),
    min_ess_bulk = min(eb, na.rm = TRUE),
    min_ess_tail = min(et, na.rm = TRUE),
    divergences = sum(vapply(sp, function(x) sum(x[, "divergent__"]), numeric(1))),
    max_treedepth_hits = sum(vapply(sp, function(x) sum(x[, "treedepth__"] >= md), numeric(1))),
    min_ebfmi = suppressWarnings(min(ebfmi, na.rm = TRUE)),
    seconds = secs
  )
}

#' Diagnostics for an ei_hmc() fit
#'
#' Checks whether the sampler has converged and the run can be trusted, and gives
#' plain-language advice when it has not. Thresholds follow current Stan
#' recommendations (Vehtari et al. 2021): R-hat at most 1.01, bulk and tail effective
#' sample size of at least 100 per chain, no divergent transitions, no tree-depth
#' saturation, and E-BFMI above 0.3.
#'
#' @param object An object returned by [ei_hmc()].
#' @param rhat_max,ess_per_chain,ebfmi_min Thresholds for the checks.
#' @return An object of class `ei_hmc_diag`: a list with `summary` (the
#'   diagnostics), `checks` (a data.frame of each check and whether it passed),
#'   `parameters` (R-hat and effective sample size for every district estimate, if
#'   the `stanfit` was kept), and `advice`.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' ei_hmc_diag(fit)
#' @export
ei_hmc_diag <- function(object, rhat_max = 1.01, ess_per_chain = 100, ebfmi_min = 0.3) {
  if (!inherits(object, "eiHMC")) stop("`object` must come from ei_hmc().", call. = FALSE)
  d <- object$diagnostics
  nch <- object$inputs$n_chains
  checks <- data.frame(
    check = c("R-hat", "Bulk ESS", "Tail ESS", "Divergent transitions", "Tree depth", "E-BFMI"),
    value = c(d$max_rhat, d$min_ess_bulk, d$min_ess_tail, d$divergences, d$max_treedepth_hits, d$min_ebfmi),
    threshold = c(
      paste("<=", rhat_max), paste(">=", ess_per_chain * nch), paste(">=", ess_per_chain * nch),
      "= 0", "= 0", paste(">=", ebfmi_min)
    ),
    pass = c(
      d$max_rhat <= rhat_max, d$min_ess_bulk >= ess_per_chain * nch, d$min_ess_tail >= ess_per_chain * nch,
      d$divergences == 0, d$max_treedepth_hits == 0, is.na(d$min_ebfmi) || d$min_ebfmi >= ebfmi_min
    )
  )
  par_tab <- NULL
  if (!is.null(object$stat_objects)) {
    arr <- beta_array(object)
    K <- length(object$inputs$race_cols)
    choices <- colnames(object$inputs$y)
    par_tab <- data.frame(
      parameter = dimnames(arr)[[3]],
      race = object$inputs$race_cols[as.integer(sub("beta\\[(\\d+),(\\d+)\\]", "\\1", dimnames(arr)[[3]]))],
      cand = choices[as.integer(sub("beta\\[(\\d+),(\\d+)\\]", "\\2", dimnames(arr)[[3]]))],
      rhat = apply(arr, 3, rstan::Rhat), ess_bulk = apply(arr, 3, rstan::ess_bulk),
      ess_tail = apply(arr, 3, rstan::ess_tail), row.names = NULL
    )
  }
  advice <- character()
  if (!checks$pass[1] || !checks$pass[2] || !checks$pass[3]) {
    advice <- c(advice, if (identical(object$model, "bounded")) {
      "Chains have not mixed well: rerun with a larger thin (e.g., thin = 100) or more draws."
    } else {
      "Chains have not mixed well: rerun with more draws (e.g., samples = 2000, burnin = 2000)."
    })
  }
  if (!checks$pass[4]) advice <- c(advice, "Divergent transitions: rerun with adapt_delta = 0.99; if they persist, consider lump_candidates() or fewer groups.")
  if (!checks$pass[5]) advice <- c(advice, "Tree depth saturated: rerun with max_treedepth = 12 (slower) or more warmup.")
  if (!checks$pass[6]) advice <- c(advice, "Low E-BFMI: the sampler explores the precinct spread poorly; more warmup or a smaller s_sd may help.")
  if (!length(advice)) advice <- "All checks passed."
  structure(list(summary = d, checks = checks, parameters = par_tab, advice = advice), class = "ei_hmc_diag")
}

#' @export
print.ei_hmc_diag <- function(x, digits = 3, ...) {
  cat("RxC-HMC convergence checks\n")
  ch <- x$checks
  v <- ch$value
  ch$value <- ifelse(ch$check == "R-hat", sprintf("%.3f", v),
    ifelse(ch$check == "E-BFMI", formatC(v, digits = digits, format = "fg"), sprintf("%.0f", v))
  )
  ch$pass <- ifelse(ch$pass, "ok", "CHECK")
  print(ch, row.names = FALSE)
  if (!is.na(x$summary$seconds)) cat("\nRun time:", round(x$summary$seconds, 1), "seconds\n")
  cat("\n", paste(x$advice, collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' Check convergence of an ei_hmc() fit
#'
#' A logical shortcut for [ei_hmc_diag()]: `TRUE` if every convergence check passes.
#' @param object An object returned by [ei_hmc()].
#' @param rhat_max Maximum acceptable R-hat (default 1.01).
#' @param ess_per_chain Minimum bulk and tail effective sample size per chain (default 100).
#' @return `TRUE` or `FALSE` (with the failing checks as an attribute).
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' check_convergence(fit)
#' @export
check_convergence <- function(object, rhat_max = 1.01, ess_per_chain = 100) {
  d <- ei_hmc_diag(object, rhat_max = rhat_max, ess_per_chain = ess_per_chain)
  ok <- all(d$checks$pass)
  attr(ok, "failed") <- d$checks$check[!d$checks$pass]
  ok
}
