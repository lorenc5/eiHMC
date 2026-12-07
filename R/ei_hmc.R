#' Precinct-level Bayesian R x C ecological inference (RxC-HMC)
#'
#' Estimates each racial group's support for each candidate with the RxC-HMC model:
#' a precinct-level logistic-normal R x C model in which groups are pooled toward each
#' other (and toward the jurisdiction's observed level of support) rather than toward
#' an equal split across candidates, with cell counts integrated out and the posterior
#' sampled by Hamiltonian Monte Carlo in Stan.
#'
#' Inputs follow [eiCompare::ei_rxc()]: candidate and race columns are proportions
#' within each precinct, and `totals_col` holds the number of voters (or ballots).
#' The data are screened first with [check_ei_data()]: negative values, missing
#' values, counts given in place of proportions, and group shares that do not sum to
#' 1 stop the fit with directions (use `rescale = TRUE` to rescale group shares and
#' fit anyway); candidate shares that sum to less than 1 produce a warning and the
#' remainder is modeled as `other_choice`.
#' If the candidate shares sum to less than one in some precincts (other candidates,
#' write-ins, undervotes), the remainder is modeled as an extra choice,
#' `other_choice`, which is reported separately (see `report_other`).
#'
#' **Model.** For precinct \eqn{j}, group \eqn{k} and candidate \eqn{c},
#' \deqn{\eta_{jk} = \mu_k + s_k z_{jk},\; z_{jk} \sim N(0, I),\;
#'   b_{jk} = \mathrm{softmax}(A \eta_{jk})}
#' where \eqn{\eta_{jk}} has \eqn{C - 1} elements and \eqn{A} maps them onto the
#' sum-to-zero log-odds (a Helmert basis scaled by \eqn{1/\sqrt{2}}). The prior is
#' therefore exchangeable across candidates: no candidate is a reference category, the
#' estimates do not depend on the order of `cand_cols`, and every pairwise log-odds
#' \eqn{\log(b_{jkc} / b_{jkc'})} has prior scale \eqn{s_k} (and \eqn{\tau}, \eqn{\sigma_\mu}
#' for the group and common means).
#' \deqn{\mu_k = m + \tau \delta_k,\; \delta_k \sim N(0, I),\; m \sim N(0, \sigma_\mu^2),\;
#'   s_k \sim N^+(0, \sigma_s)}
#' \deqn{y_j \sim \mathrm{Multinomial}(n_j, \textstyle\sum_k w_{jk} b_{jk})}
#' with \eqn{w_{jk}} group \eqn{k}'s share of precinct \eqn{j}'s voters. This
#' multinomial is an approximation to the exact likelihood (a convolution of
#' independent group-specific multinomials; Wakefield 2004): it has somewhat larger
#' variance and does not impose the deterministic bounds as hard constraints. District
#' support is the voter-weighted average of the precinct estimates.
#'
#' **Dirichlet model** (`model = "dirichlet"`). A multinomial-Dirichlet hierarchy in
#' mean/concentration form: group \eqn{k}'s average support
#' \eqn{\phi_k \sim \mathrm{Dirichlet}(a, \ldots, a)} (default \eqn{a = 1}, uniform over all
#' splits of the vote, so no pull toward an equal split across candidates), precinct
#' concentration \eqn{\kappa_k \sim \mathrm{Gamma}(4C, 0.5)} by default, and precinct support
#' \eqn{b_{jk} \sim \mathrm{Dirichlet}(\alpha_k)} with \eqn{\alpha_k \approx \kappa_k \phi_k}
#' (smoothly floored at `alpha_floor`). The default `eiPack` model is the same hierarchy
#' with \eqn{\phi_k \sim \mathrm{Dirichlet}(4, \ldots, 4)}, which pulls every group toward
#' \eqn{1/C}. For reliable sampling, each precinct Dirichlet is represented by the matched
#' logistic-normal of its log-gamma form (mean \eqn{\psi(\alpha_c)}, variance
#' \eqn{\psi'(\alpha_c)}), sampled with non-centered standard normals; the exact
#' hierarchy forms a funnel that the sampler cannot explore. The likelihood is the
#' same multinomial approximation.
#'
#' With `model = "fast"`, group support is constant across precincts and precinct
#' overdispersion is absorbed by a Dirichlet-multinomial likelihood; this fits in
#' about a second but returns no precinct estimates and is more vulnerable to
#' contextual effects.
#'
#' @param data A data.frame of precinct-level data.
#' @param cand_cols Character vector of candidate vote-share columns (proportions).
#' @param race_cols Character vector of racial-group share columns (proportions
#'   summing to one within each precinct). Put the reference group (usually white
#'   voters) last if you will use [rpv_gap()] defaults.
#' @param totals_col Name of the column with total voters (or ballots) per precinct.
#' @param model `"precinct"` (default; the logistic-normal RxC-HMC model with
#'   precinct estimates), `"dirichlet"` (multinomial-Dirichlet with a uniform prior on
#'   average support; precinct estimates), or `"fast"` (collapsed
#'   Dirichlet-multinomial, no precinct estimates).
#' @param name A label stored in the returned object.
#' @param samples Post-warmup draws per chain.
#' @param burnin Warmup iterations per chain.
#' @param n_chains Number of MCMC chains.
#' @param ci_size Width of the credible interval (default 0.95).
#' @param seed Optional random seed.
#' @param prior_mu_sd Prior standard deviation of the common log-odds anchor (default 1.5).
#' @param tau_sd Scale of each group's departure from the anchor, on the log-odds
#'   scale (default 1). Smaller values pool groups more strongly.
#' @param s_sd Prior scale of the precinct spread (half-normal; default 2).
#'   `prior_mu_sd`, `tau_sd` and `s_sd` apply to `model = "precinct"` (and the first two
#'   to `"fast"`).
#' @param phi_conc `model = "dirichlet"`: parameter of the symmetric Dirichlet prior on
#'   each group's average support (default 1, uniform; `eiPack`'s default corresponds
#'   to 4).
#' @param kappa_shape,kappa_rate `model = "dirichlet"`: Gamma prior on each group's
#'   precinct concentration (defaults: shape `4 * C`, rate 0.5; mean `8 * C`).
#' @param alpha_floor `model = "dirichlet"`: smooth lower limit on the precinct
#'   Dirichlet parameters (default 0.5).
#' @param adapt_delta Stan's `adapt_delta` (default 0.95; raise toward 0.99 if
#'   divergences occur).
#' @param max_treedepth Stan's `max_treedepth` (default 10).
#' @param precinct Logical. Keep precinct-level draws (`model = "precinct"` only).
#'   Set to `FALSE` to save memory with many precincts.
#' @param report_other Logical. Include the residual `other_choice` in the
#'   estimates when it is modeled (default `FALSE`).
#' @param rescale Logical. If `TRUE`, group shares that do not sum to 1 in some
#'   precinct are rescaled (with a warning) instead of stopping. See [check_ei_data()].
#' @param eiCompare_class Logical. If `TRUE` (default) the result has class
#'   `c("eiHMC", "eiCompare")`; otherwise class `"eiHMC"` only.
#' @param ret_mcmc Logical. Keep the `stanfit` object in `stat_objects` (default
#'   `TRUE`; needed for [plot_trace()] and full diagnostics).
#' @param verbose Logical. Print progress messages.
#' @param par_compute Logical. Run chains in parallel (default `TRUE`).
#' @param n_cores Cores for parallel chains (default `min(n_chains, detectCores() - 1)`,
#'   and at most 2 during `R CMD check`).
#' @param ... Further arguments passed to [rstan::sampling()].
#'
#' @return An object of class `c("eiHMC", "eiCompare")`: a list with
#' \describe{
#'   \item{type}{`"RxC-HMC"`, `"RxC-HMC (Dirichlet)"` or `"RxC-HMC (fast)"`.}
#'   \item{estimates}{data.frame with `cand`, `race`, `mean`, `sd`, `ci_lower`,
#'     `ci_upper` (the layout of [eiCompare::ei_rxc()]).}
#'   \item{district_samples}{data.frame of posterior draws of district support,
#'     columns named `cand_race`.}
#'   \item{precinct_samples}{array of precinct draws (draws x precincts x groups x
#'     choices), or `NULL`.}
#'   \item{diagnostics}{one-row data.frame: maximum R-hat, minimum bulk and tail
#'     effective sample size, divergent transitions, tree-depth saturation, minimum
#'     E-BFMI, seconds; computed over district support, the group means `mu`, the
#'     precinct spreads `s` and the log density.}
#'   \item{stan_warnings}{warnings issued by Stan during sampling, if any.}
#'   \item{inputs}{the processed counts (`N`, `y`), column names and settings.}
#'   \item{stat_objects}{the `stanfit` object (if `ret_mcmc = TRUE`).}
#'   \item{name, model, ci_size}{label, model and interval width.}
#' }
#'
#' @seealso [ei_hmc_diag()], [precinct_estimates()], [rpv_gap()], [plot_estimates()],
#'   [hmc_rpvDF()].
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' fit
#' toy_rxc$truth
#'
#' \donttest{
#' # East Ramapo 2017, Seat 2 (Goodwin vs. Grossman): 10 precincts, four groups
#' data(ramapo2017)
#' seat2 <- subset(ramapo2017, seat == 2)
#' fit_er <- ei_hmc(seat2, c("goodwin", "grossman"),
#'   c("black", "latino", "other", "white"), "total",
#'   seed = 2017
#' )
#' fit_er
#' ei_hmc_diag(fit_er)
#' rpv_gap(fit_er, group = "black", reference = "white")
#' plot_precinct(fit_er, race = "black", cand = "goodwin")
#' }
#' @export
ei_hmc <- function(data,
                   cand_cols,
                   race_cols,
                   totals_col,
                   model = c("precinct", "dirichlet", "fast"),
                   name = "",
                   samples = 500,
                   burnin = 500,
                   n_chains = 4,
                   ci_size = 0.95,
                   seed = NULL,
                   prior_mu_sd = 1.5,
                   tau_sd = 1,
                   s_sd = 2,
                   phi_conc = 1,
                   kappa_shape = NULL,
                   kappa_rate = 0.5,
                   alpha_floor = 0.5,
                   adapt_delta = 0.95,
                   max_treedepth = 10,
                   precinct = TRUE,
                   report_other = FALSE,
                   rescale = FALSE,
                   eiCompare_class = TRUE,
                   ret_mcmc = TRUE,
                   verbose = FALSE,
                   par_compute = TRUE,
                   n_cores = NULL,
                   ...) {
  model <- match.arg(model)
  check_hmc_args(data, cand_cols, race_cols, totals_col, ci_size, rescale = rescale)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1)
  cores <- if (par_compute) {
    if (is.null(n_cores)) default_cores(n_chains) else n_cores
  } else {
    1
  }
  inp <- prepare_counts(data, cand_cols, race_cols, totals_col)
  K <- length(race_cols)
  C <- ncol(inp$y)
  sdata <- list(
    J = nrow(inp$y), K = K, C = C, N = inp$N, y = inp$y,
    prior_mu_sd = prior_mu_sd, tau_sd = tau_sd
  )
  if (is.null(kappa_shape)) kappa_shape <- 4 * C
  if (model == "precinct") sdata$s_sd <- s_sd
  if (model == "dirichlet") {
    sdata <- list(
      J = nrow(inp$y), K = K, C = C, N = inp$N, y = inp$y, phi_conc = phi_conc,
      kappa_shape = kappa_shape, kappa_rate = kappa_rate, alpha_floor = alpha_floor
    )
  }
  has_prec <- model %in% c("precinct", "dirichlet")
  hyper <- switch(model, precinct = c("mu", "s"), dirichlet = c("phi", "kappa"), fast = "phi")
  pars <- c("beta", if (has_prec && precinct) "b", hyper)
  # convergence is judged on the hyperparameters and log density as well as district support
  diag_pars <- c("beta", hyper, "lp__")
  if (verbose) message("Fitting RxC-HMC (", model, "): ", nrow(inp$y), " precincts, ", K, " groups, ", C, " choices")
  t0 <- Sys.time()
  stan_warn <- character()
  fit <- withCallingHandlers(rstan::sampling(
    switch(model, precinct = stanmodels$ei_hmc_rxc, dirichlet = stanmodels$ei_hmc_dir, fast = stanmodels$ei_hmc_fast),
    data = sdata, pars = pars, chains = n_chains, iter = burnin + samples,
    warmup = burnin, seed = seed, cores = cores, refresh = 0,
    control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth), ...
  ), warning = function(w) {
    stan_warn <<- c(stan_warn, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  choices <- colnames(inp$y)
  bd <- rstan::extract(fit, pars = "beta")$beta # draws x K x C
  keep_c <- if (report_other) seq_len(C) else which(choices %in% cand_cols)
  draws <- do.call(cbind, lapply(keep_c, function(ci) {
    m <- matrix(bd[, , ci], nrow = dim(bd)[1])
    colnames(m) <- paste(choices[ci], race_cols, sep = "_")
    m
  }))
  est <- summarize_draws(draws, rep(choices[keep_c], each = K), rep(race_cols, length(keep_c)), ci_size)
  psamp <- NULL
  if (has_prec && precinct) {
    psamp <- rstan::extract(fit, pars = "b")$b # draws x J x K x C
    dimnames(psamp) <- list(NULL, inp$precinct_id, race_cols, choices)
  }
  out <- list(
    type = switch(model, precinct = "RxC-HMC", dirichlet = "RxC-HMC (Dirichlet)", fast = "RxC-HMC (fast)"),
    estimates = est,
    district_samples = as.data.frame(draws),
    precinct_samples = psamp,
    diagnostics = stan_diagnostics(fit, diag_pars, secs),
    stan_warnings = unique(stan_warn),
    inputs = c(inp, list(
      cand_cols = cand_cols, race_cols = race_cols, totals_col = totals_col,
      priors = if (model == "dirichlet") {
        c(phi_conc = phi_conc, kappa_shape = kappa_shape, kappa_rate = kappa_rate, alpha_floor = alpha_floor)
      } else {
        c(prior_mu_sd = prior_mu_sd, tau_sd = tau_sd, s_sd = s_sd)
      },
      samples = samples, burnin = burnin, n_chains = n_chains, seed = seed,
      adapt_delta = adapt_delta
    )),
    stat_objects = if (ret_mcmc) fit else NULL,
    name = name,
    model = model,
    ci_size = ci_size
  )
  class(out) <- if (eiCompare_class) c("eiHMC", "eiCompare") else "eiHMC"
  d <- out$diagnostics
  dg <- ei_hmc_diag(out)
  if (!all(dg$checks$pass)) {
    warning("Convergence check not passed (", paste(dg$checks$check[!dg$checks$pass], collapse = ", "),
      "; R-hat ", round(d$max_rhat, 3), ", divergences ", d$divergences, ", min bulk ESS ",
      round(d$min_ess_bulk), "). See ei_hmc_diag(); try more samples/burnin or adapt_delta = 0.99.",
      call. = FALSE
    )
  }
  out
}

#' Number of cores for parallel chains
#'
#' At most `n_chains` and one fewer than the machine's cores; capped at 2 when
#' `_R_CHECK_LIMIT_CORES_` is set (as under `R CMD check --as-cran`).
#' @noRd
default_cores <- function(n_chains) {
  dc <- parallel::detectCores()
  avail <- if (is.na(dc)) 1L else max(1L, dc - 1L)
  lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(lim) && !identical(tolower(lim), "false")) avail <- min(avail, 2L)
  max(1L, min(as.integer(n_chains), avail))
}

#' @noRd
check_hmc_args <- function(data, cand_cols, race_cols, totals_col, ci_size = 0.95, rescale = FALSE) {
  check_ei_data(data, cand_cols, race_cols, totals_col, rescale = rescale)
  if (!is.numeric(ci_size) || ci_size <= 0 || ci_size >= 1) stop("`ci_size` must be in (0, 1).", call. = FALSE)
  invisible(TRUE)
}

#' @noRd
prepare_counts <- function(data, cand_cols, race_cols, totals_col) {
  tot <- round(data[[totals_col]])
  sh <- as.matrix(data[, race_cols, drop = FALSE])
  sh <- sh / pmax(rowSums(sh), 1e-12)
  N <- round(sh * tot)
  # absorb rounding in the largest group so each precinct's groups sum to its total
  for (j in seq_len(nrow(N))) {
    d <- tot[j] - sum(N[j, ])
    if (d != 0) {
      i <- which.max(N[j, ])
      N[j, i] <- max(N[j, i] + d, 0)
    }
  }
  Y <- round(as.matrix(data[, cand_cols, drop = FALSE]) * tot)
  rest <- tot - rowSums(Y)
  # model any non-trivial remainder as its own choice rather than folding it into the largest candidate
  if (any(rest > pmax(1, 0.005 * tot))) Y <- cbind(Y, other_choice = pmax(rest, 0))
  for (j in seq_len(nrow(Y))) {
    d <- tot[j] - sum(Y[j, ])
    if (d != 0) {
      i <- which.max(Y[j, ])
      Y[j, i] <- max(Y[j, i] + d, 0)
    }
  }
  colnames(Y)[seq_along(cand_cols)] <- cand_cols
  storage.mode(N) <- "integer"
  storage.mode(Y) <- "integer"
  pid <- if ("precinct" %in% names(data)) as.character(data$precinct) else as.character(seq_len(nrow(data)))
  list(N = N, y = Y, precinct_id = pid, shares = sh)
}

#' @noRd
summarize_draws <- function(draws, cand, race, ci_size) {
  lo <- (1 - ci_size) / 2
  data.frame(
    cand = cand, race = race, mean = colMeans(draws), sd = apply(draws, 2, stats::sd),
    ci_lower = apply(draws, 2, stats::quantile, lo), ci_upper = apply(draws, 2, stats::quantile, 1 - lo),
    row.names = NULL, stringsAsFactors = FALSE
  )
}
