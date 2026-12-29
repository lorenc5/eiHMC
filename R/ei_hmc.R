#' Precinct-level Bayesian R x C ecological inference (RxC-HMC)
#'
#' Estimates each racial group's support for each candidate with a precinct-level
#' Bayesian R x C model sampled by Hamiltonian Monte Carlo in Stan. The default model
#' (`model = "dirichlet"`) approximates the multinomial-Dirichlet model of `eiPack`, with a
#' logistic-normal approximation to each precinct Dirichlet (see Details) and a
#' uniform prior on each group's average support in place of `eiPack`'s prior, which
#' pulls every group toward an equal split across candidates and so understates
#' minority cohesion when the data are weak. `model = "bounded"` fits the same
#' hierarchy with exact precinct Dirichlets and imputes each precinct's group-by-candidate
#' vote counts, so every draw satisfies the deterministic bounds (see Details).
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
#' **Dirichlet model** (`model = "dirichlet"`, the default). An approximation to the
#' multinomial-Dirichlet hierarchy of Rosen et al. (2001) in mean/concentration form: group \eqn{k}'s average support
#' \eqn{\phi_k \sim \mathrm{Dirichlet}(a, \ldots, a)} (default \eqn{a = 1}, uniform over all
#' splits of the vote, so no pull toward an equal split across candidates), precinct
#' concentration \eqn{\kappa_k \sim \mathrm{Gamma}(4C, 0.5)} by default, where \eqn{C} is the
#' number of candidates (including `other_choice` when it is added), and precinct support
#' \eqn{b_{jk}} drawn from a logistic-normal distribution that approximates
#' \eqn{\mathrm{Dirichlet}(\alpha_k)}, \eqn{\alpha_k = \kappa_k \phi_k} (smoothly floored at
#' `alpha_floor`): \eqn{b_{jkc} \propto \exp(\psi(\alpha_{kc}) + \sqrt{\psi'(\alpha_{kc})} z_{jkc})}
#' with \eqn{z_{jkc} \sim N(0, 1)}, which matches the mean and variance of the Dirichlet's
#' log-gamma representation. The precinct level is therefore not an exact Dirichlet: average
#' precinct support stays close to \eqn{\phi_k}, but support varies somewhat more across
#' precincts than under the Dirichlet, most when the \eqn{\alpha_{kc}} are below about 2. That
#' happens mainly for groups the data say little about, whose estimates already depend mostly on
#' the prior. The exact hierarchy forms a funnel that the sampler cannot explore reliably, and
#' the approximation, sampled with non-centered standard normals, avoids it. The default
#' `eiPack` model is the same hierarchy, with exact precinct Dirichlets and
#' \eqn{\phi_k \sim \mathrm{Dirichlet}(4, \ldots, 4)}, which pulls every group toward
#' \eqn{1/C}. The likelihood is
#' \deqn{y_j \sim \mathrm{Multinomial}(n_j, \textstyle\sum_k w_{jk} b_{jk})}
#' with \eqn{w_{jk}} group \eqn{k}'s share of precinct \eqn{j}'s voters. This
#' multinomial is an approximation to the exact likelihood (a convolution of
#' independent group-specific multinomials; Wakefield 2004), also used by `eiPack`: it has somewhat larger
#' variance and does not impose the deterministic bounds as hard constraints. District
#' support is the voter-weighted average of the precinct estimates.
#'
#' **Bounded model** (`model = "bounded"`). The same priors on \eqn{\phi_k} and
#' \eqn{\kappa_k} as the Dirichlet model, with exact precinct Dirichlets,
#' \eqn{b_{jk} \sim \mathrm{Dirichlet}(\kappa_k \phi_k)}, and the exact likelihood: the
#' unobserved count of group \eqn{k}'s voters who chose candidate \eqn{c} in precinct \eqn{j},
#' \eqn{N_{jkc}}, follows \eqn{N_{jk} \sim \mathrm{Multinomial}(n_{jk}, b_{jk})}, and each
#' precinct's table of counts must add up to its observed group totals and candidate totals.
#' The sampler imputes these tables, as the Greiner-Quinn sampler does, so every draw lies
#' within the deterministic bounds. (`eiPack` uses the multinomial likelihood above and does
#' not impose the bounds.) With \eqn{b_{jk}} integrated out, it updates
#' each precinct's table by exact Gibbs draws on every 2 x 2 sub-table (which keep both sets
#' of totals) and the \eqn{\alpha_{kc} = \kappa_k \phi_{kc}} by slice sampling, including a
#' joint move in \eqn{\kappa_k}. Precinct support is drawn from
#' \eqn{\mathrm{Dirichlet}(\alpha_k + N_{jk})}. District support is computed from the imputed
#' counts, \eqn{\sum_j N_{jkc} / \sum_j n_{jk}}. This is not Hamiltonian Monte Carlo:
#' successive draws are correlated, so the sampler keeps every `thin`-th draw (default 50)
#' and reports R-hat and effective sample sizes in the same form as the Dirichlet model;
#' divergences, tree depth and E-BFMI do not apply. `alpha_floor`, `adapt_delta`,
#' `max_treedepth` and `...` are ignored.
#'
#' **Covariate** (`covariate = ~ x`, for `model = "dirichlet"` and `"bounded"`). By default each
#' group's average support \eqn{\phi_k} is the same in every precinct. With a covariate it shifts
#' with \eqn{x_j} on the log-odds scale, as in Rosen et al. (2001) and
#' `eiPack::ei.MD.bayes(covariate = )`:
#' \deqn{\phi_{jkc} \propto \phi_{kc} \exp(\delta_{kc} \tilde{x}_{jk}), \quad \delta_{kC} = 0,}
#' and \eqn{\phi_{jk}} replaces \eqn{\phi_k} in the precinct distribution above. The last choice
#' (the last of `cand_cols`, or `other_choice` when it is added) is the reference, so
#' \eqn{\delta_{kc}} is the change in log(support for \eqn{c} / support for the reference) for a
#' one standard deviation increase in the covariate. \eqn{\tilde{x}_{jk}} is the covariate minus
#' group \eqn{k}'s voter-weighted mean, divided by the standard deviation across precincts, so
#' \eqn{\phi_k} is the group's support in a precinct at its own average value of the covariate and
#' keeps the prior set by `phi_conc`. Each slope has a \eqn{N(0, \texttt{delta\_sd}^2)} prior, set
#' up so that it does not depend on which choice is the reference. With every slope at zero the
#' model is the one without a covariate.
#'
#' This differs from `eiPack` in three ways. `eiPack` uses the covariate in its original units;
#' its default priors on the intercepts and slopes are flat (improper); and its precinct
#' concentration, \eqn{d_k (1 + \sum_c \exp(\gamma_{kc} + \delta_{kc} x_j))}, changes with the
#' covariate, whereas \eqn{\kappa_k} does not.
#'
#' Fit the model with and without the covariate and compare. Aggregate data carry little
#' information that separates a covariate's effect from the group differences when the covariate
#' is closely related to a group's share of the precinct. In simulations with two groups and 40
#' precincts, a covariate that shifted support and was unrelated to the groups' shares lowered the
#' error of the district estimates, and one with no effect changed it little. When its correlation
#' with the minority share was about 0.85, the estimates were less accurate with the covariate than
#' without it, and at 0.95 and above intervals were wider and some chains did not converge. The
#' exception was support that shifted in the same direction for both groups as the minority share
#' rose: the fit without the covariate was then off by about 20 points for the minority group, and
#' the covariate removed less than half of that. `ei_hmc()` warns when the correlation between the covariate and a group's share is
#' 0.8 or more in absolute value.
#'
#' `model = "logistic"` is kept so that code written for earlier versions still runs. It
#' fits a logistic-normal model, with the same approximate likelihood as the Dirichlet
#' model, whose prior pools the groups' support toward a common mean (see `prior_mu_sd`,
#' `tau_sd` and `s_sd`).
#'
#' @param data A data.frame of precinct-level data.
#' @param cand_cols Character vector of candidate vote-share columns (proportions).
#' @param race_cols Character vector of racial-group share columns (proportions
#'   summing to one within each precinct). Put the reference group (usually white
#'   voters) last if you will use [rpv_gap()] defaults.
#' @param totals_col Name of the column with total voters (or ballots) per precinct.
#' @param model `"dirichlet"` (default; approximate multinomial-Dirichlet with a uniform
#'   prior on average support), `"bounded"` (the multinomial-Dirichlet model with exact precinct
#'   Dirichlets, sampled by imputing each precinct's vote counts, so the deterministic bounds
#'   hold in every draw). Both give precinct estimates. `"counts"`, the bounded model's name
#'   in eiHMC 0.3.0, is accepted as an alias for `"bounded"`. `"logistic"` (and its eiHMC 0.1
#'   name, `"precinct"`) is kept for earlier code; see Details.
#' @param name A label stored in the returned object.
#' @param samples Post-warmup draws kept per chain (default 1000), for every model:
#'   each chain runs `samples * thin` post-warmup iterations and keeps every `thin`-th.
#' @param burnin Warmup per chain (default 1000). For `model = "dirichlet"` this is the
#'   number of warmup iterations, which are not thinned. For `model = "bounded"` it counts thinned draws, so warmup runs `burnin * thin` iterations.
#' @param thin Keep every `thin`-th post-warmup iteration. The default is 50 for
#'   `model = "bounded"`, whose successive draws are strongly correlated (raise it if R-hat or
#'   the effective sample sizes fail [ei_hmc_diag()]'s checks), and 1 for `model = "dirichlet"`,
#'   whose successive draws are close to independent, so thinning them mainly adds run time.
#' @param n_chains Number of MCMC chains.
#' @param ci_size Width of the credible interval (default 0.95).
#' @param seed Optional random seed.
#' @param prior_mu_sd Prior standard deviation of the common log-odds anchor (default 1.5).
#' @param tau_sd Scale of each group's departure from the anchor, on the log-odds
#'   scale (default 1). Smaller values pool groups more strongly.
#' @param s_sd Prior scale of the precinct spread (half-normal; default 2).
#'   `prior_mu_sd`, `tau_sd` and `s_sd` apply only to `model = "logistic"`.
#' @param phi_conc `model = "dirichlet"` or `"bounded"`: parameter of the symmetric Dirichlet prior on
#'   each group's average support (default 1, uniform). `eiPack`'s independent
#'   Gamma(4, 2) priors on the precinct Dirichlet parameters imply a Dirichlet(4) prior on
#'   average support and a Gamma(4C, 2) prior on the concentration, so `phi_conc = 4`
#'   matches `eiPack` on average support and `phi_conc = 4, kappa_rate = 2` matches its
#'   whole prior.
#' @param kappa_shape,kappa_rate `model = "dirichlet"` or `"bounded"`: Gamma prior on each group's
#'   precinct concentration, where `C` is the number of candidates (defaults: shape `4 * C`,
#'   rate 0.5; mean `8 * C`). Higher concentration means less variation across precincts. `eiPack`'s
#'   default implies rate 2 (mean `2 * C`), which favors more variation across precincts.
#' @param alpha_floor `model = "dirichlet"`: smooth lower limit on the precinct
#'   Dirichlet parameters \eqn{\alpha_{kc} = \kappa_k \phi_{kc}} used by the logistic-normal
#'   approximation (default 0.5). The approximation is poorest for very small
#'   \eqn{\alpha_{kc}}; raising them limits that error but moves average precinct support
#'   for low-share candidates toward an even split.
#' @param adapt_delta Stan's `adapt_delta` (default 0.95; raise toward 0.99 if
#'   divergences occur).
#' @param max_treedepth Stan's `max_treedepth` (default 10).
#' @param precinct Logical. Keep precinct-level draws.
#'   Set to `FALSE` to save memory with many precincts.
#' @param report_other Logical. Include the residual `other_choice` in the
#'   estimates when it is modeled (default `FALSE`).
#' @param rescale Logical. If `TRUE`, group shares that do not sum to 1 in some
#'   precinct are rescaled (with a warning) instead of stopping. See [check_ei_data()].
#' @param eiCompare_class Logical. If `TRUE` (default) the result has class
#'   `c("eiHMC", "eiCompare")`; otherwise class `"eiHMC"` only.
#' @param ret_mcmc Logical. Keep the `stanfit` object (or, for `model = "bounded"`, the
#'   array of draws) in `stat_objects` (default `TRUE`; needed for [plot_trace()] and
#'   per-parameter diagnostics).
#' @param verbose Logical. Print progress messages.
#' @param par_compute Logical. Run chains in parallel (default `TRUE`).
#' @param n_cores Cores for parallel chains (default `min(n_chains, detectCores() - 1)`,
#'   and at most 2 during `R CMD check`).
#' @param covariate Optional precinct-level covariate: a one-sided formula with one term, such
#'   as `~ x` or `~ log(x)`, or the name of a column of `data`. It must be numeric, with no missing
#'   values. The default, `NULL`, fits the model without a covariate. Not available for
#'   `model = "logistic"`. See Details.
#' @param delta_sd With `covariate`: prior standard deviation of each slope, on the log-odds
#'   scale per standard deviation of the covariate (default 1). Smaller values hold the slopes
#'   closer to zero.
#' @param ... Further arguments passed to [rstan::sampling()].
#'
#' @return An object of class `c("eiHMC", "eiCompare")`: a list with
#' \describe{
#'   \item{type}{`"RxC-HMC (Dirichlet)"`, `"RxC (Dirichlet, bounded)"` or `"RxC-HMC (logistic)"`; the
#'     first two end in `", covariate)"` for a fit with a covariate.}
#'   \item{estimates}{data.frame with `cand`, `race`, `mean`, `sd`, `ci_lower`,
#'     `ci_upper` (the layout of [eiCompare::ei_rxc()]).}
#'   \item{district_samples}{data.frame of posterior draws of district support,
#'     columns named `cand_race`.}
#'   \item{precinct_samples}{array of precinct draws (draws x precincts x groups x
#'     choices), or `NULL`.}
#'   \item{diagnostics}{one-row data.frame: maximum R-hat, minimum bulk and tail
#'     effective sample size, divergent transitions, tree-depth saturation, minimum
#'     E-BFMI, seconds; computed over district support, the group means `mu`, the
#'     precinct spreads `s` and the log density (for the Dirichlet models, `phi`, `kappa` and any
#'     covariate slopes `delta` in place of `mu` and `s`).}
#'   \item{stan_warnings}{warnings issued by Stan during sampling, if any.}
#'   \item{inputs}{the processed counts (`N`, `y`), column names and settings.}
#'   \item{stat_objects}{the `stanfit` object, or for `model = "bounded"` an array of draws
#'     (iterations x chains x parameters) of `beta`, `phi` and `kappa` (if `ret_mcmc = TRUE`).}
#'   \item{name, model, ci_size}{label, model and interval width.}
#'   \item{covariate}{only for a fit with a covariate, a list: `slopes`, a data.frame with
#'     `cand`, `race`, `reference` (the reference choice), `mean`, `sd`, `ci_lower`, `ci_upper` and
#'     `prob_positive`; `slope_samples`, the posterior draws of the slopes (columns named
#'     `cand_race`, rows matching `district_samples`); `name` and `values` of the covariate; `center`
#'     (each group's voter-weighted mean) and `scale` (the standard deviation), with which
#'     `slopes$mean / scale` is the slope per unit of the covariate; and `share_cor`, the
#'     correlation of the covariate with each group's share of the precinct.}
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
#' # with a precinct-level covariate (here simulated, unrelated to the vote)
#' set.seed(1)
#' d <- transform(toy_rxc$data, income = rnorm(nrow(toy_rxc$data), 50, 10))
#' fit_x <- ei_hmc(d, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   covariate = ~income, model = "bounded", samples = 300, burnin = 300, thin = 10,
#'   n_chains = 2, seed = 1
#' )
#' fit_x$covariate$slopes
#' ei_compare_table(list(`No covariate` = fit, Covariate = fit_x))
#'
#' \donttest{
#' # East Ramapo 2017, Seat 2 (Goodwin vs. Grossman): 10 precincts, three groups (Black, other, white)
#' data(ramapo2017)
#' seat2 <- subset(ramapo2017, seat == 2)
#' fit_er <- ei_hmc(seat2, c("goodwin", "grossman"),
#'   c("black", "other", "white"), "total",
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
                   model = c("dirichlet", "bounded", "logistic", "precinct", "counts"),
                   name = "",
                   samples = 1000,
                   burnin = 1000,
                   n_chains = 4,
                   thin = NULL,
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
                   covariate = NULL,
                   delta_sd = 1,
                   ...) {
  model <- match.arg(model)
  if (model == "counts") model <- "bounded" # its name in eiHMC 0.3.0
  if (model == "precinct") {
    message("model = \"precinct\" is now called model = \"logistic\".")
    model <- "logistic"
  }
  check_hmc_args(data, cand_cols, race_cols, totals_col, ci_size, rescale = rescale)
  if (!is.null(covariate)) {
    if (model == "logistic") stop("`covariate` is not available for model = \"logistic\"; use \"dirichlet\" or \"bounded\".", call. = FALSE)
    if (!is.numeric(delta_sd) || length(delta_sd) != 1 || !is.finite(delta_sd) || delta_sd <= 0) {
      stop("`delta_sd` must be a positive number.", call. = FALSE)
    }
  }
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1)
  cores <- if (par_compute) {
    if (is.null(n_cores)) default_cores(n_chains) else n_cores
  } else {
    1
  }
  inp <- prepare_counts(data, cand_cols, race_cols, totals_col)
  cov <- if (!is.null(covariate)) prepare_covariate(covariate, data, inp$N)
  K <- length(race_cols)
  C <- ncol(inp$y)
  sdata <- list(
    J = nrow(inp$y), K = K, C = C, N = inp$N, y = inp$y,
    prior_mu_sd = prior_mu_sd, tau_sd = tau_sd
  )
  if (is.null(kappa_shape)) kappa_shape <- 4 * C
  if (model == "logistic") sdata$s_sd <- s_sd
  if (model == "dirichlet") {
    sdata <- list(
      J = nrow(inp$y), K = K, C = C, N = inp$N, y = inp$y, phi_conc = phi_conc,
      kappa_shape = kappa_shape, kappa_rate = kappa_rate, alpha_floor = alpha_floor
    )
    if (!is.null(cov)) sdata <- c(sdata, list(x = cov$x, delta_sd = delta_sd))
  }
  hyper <- if (model == "logistic") c("mu", "s") else c("phi", "kappa", if (!is.null(cov)) "delta")
  pars <- c("beta", if (precinct) "b", hyper)
  # convergence is judged on the hyperparameters and log density as well as district support
  diag_pars <- c("beta", hyper, "lp__")
  if (verbose) message("Fitting RxC (", model, "): ", nrow(inp$y), " precincts, ", K, " groups, ", C, " choices")
  t0 <- Sys.time()
  stan_warn <- character()
  if (is.null(thin)) thin <- if (model == "bounded") 50 else 1
  if (!is.numeric(thin) || length(thin) != 1 || is.na(thin) || thin < 1 || thin != round(thin)) {
    stop("`thin` must be a positive integer.", call. = FALSE)
  }
  thin <- as.integer(thin)
  if (model == "bounded") {
    cf <- fit_counts(
      inp, phi_conc, kappa_shape, kappa_rate, samples, burnin, thin,
      n_chains, seed, cores, precinct, cov$x, delta_sd
    )
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    fit <- cf$arr
    bd <- cf$beta # draws x K x C
    diagnostics <- counts_diagnostics(cf$arr, secs)
  } else {
    fit <- withCallingHandlers(rstan::sampling(
      if (model == "logistic") stanmodels$ei_hmc_rxc else if (!is.null(cov)) stanmodels$ei_hmc_dir_cov else stanmodels$ei_hmc_dir,
      data = sdata, pars = pars, chains = n_chains, iter = burnin + samples * thin,
      warmup = burnin, seed = seed, cores = cores, refresh = 0,
      control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth),
      ...,
      thin = thin
    ), warning = function(w) {
      stan_warn <<- c(stan_warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    bd <- rstan::extract(fit, pars = "beta")$beta # draws x K x C
    diagnostics <- stan_diagnostics(fit, diag_pars, secs)
  }

  choices <- colnames(inp$y)
  keep_c <- if (report_other) seq_len(C) else which(choices %in% cand_cols)
  draws <- do.call(cbind, lapply(keep_c, function(ci) {
    m <- matrix(bd[, , ci], nrow = dim(bd)[1])
    colnames(m) <- paste(choices[ci], race_cols, sep = "_")
    m
  }))
  est <- summarize_draws(draws, rep(choices[keep_c], each = K), rep(race_cols, length(keep_c)), ci_size)
  psamp <- NULL
  if (precinct) {
    psamp <- if (model == "bounded") cf$b else rstan::extract(fit, pars = "b")$b # draws x J x K x C
    dimnames(psamp) <- list(NULL, inp$precinct_id, race_cols, choices)
  }
  out <- list(
    type = switch(model,
      logistic = "RxC-HMC (logistic)",
      bounded = "RxC (Dirichlet, bounded)",
      "RxC-HMC (Dirichlet)"
    ),
    estimates = est,
    district_samples = as.data.frame(draws),
    precinct_samples = psamp,
    diagnostics = diagnostics,
    stan_warnings = unique(stan_warn),
    inputs = c(inp, list(
      cand_cols = cand_cols, race_cols = race_cols, totals_col = totals_col,
      priors = if (model == "dirichlet") {
        c(
          phi_conc = phi_conc, kappa_shape = kappa_shape, kappa_rate = kappa_rate, alpha_floor = alpha_floor,
          if (!is.null(cov)) c(delta_sd = delta_sd)
        )
      } else if (model == "bounded") {
        c(phi_conc = phi_conc, kappa_shape = kappa_shape, kappa_rate = kappa_rate, if (!is.null(cov)) c(delta_sd = delta_sd))
      } else {
        c(prior_mu_sd = prior_mu_sd, tau_sd = tau_sd, s_sd = s_sd)
      },
      samples = samples, burnin = burnin, n_chains = n_chains, seed = seed, thin = thin,
      adapt_delta = adapt_delta
    )),
    stat_objects = if (ret_mcmc) fit else NULL,
    name = name,
    model = model,
    ci_size = ci_size
  )
  if (!is.null(cov)) {
    out$type <- sub(")", ", covariate)", out$type, fixed = TRUE)
    dd <- if (model == "bounded") cf$delta else rstan::extract(fit, pars = "delta")$delta # draws x K x (C - 1)
    out$covariate <- summarize_covariate(cov, dd, race_cols, choices, ci_size, inp$shares)
    out$inputs$covariate <- covariate
    high <- which(abs(out$covariate$share_cor) >= 0.8)
    if (length(high)) {
      warning("The covariate `", cov$name, "` is strongly correlated with the precinct share of ",
        paste0(race_cols[high], " (r = ", sprintf("%.2f", out$covariate$share_cor[high]), ")", collapse = ", "),
        ". Its effect is hard to separate from differences between groups: compare with the fit without it.",
        call. = FALSE
      )
    }
  }
  class(out) <- if (eiCompare_class) c("eiHMC", "eiCompare") else "eiHMC"
  d <- out$diagnostics
  dg <- ei_hmc_diag(out)
  if (!all(dg$checks$pass)) {
    warning("Convergence check not passed (", paste(dg$checks$check[!dg$checks$pass], collapse = ", "),
      "; R-hat ", round(d$max_rhat, 3), ", divergences ", d$divergences, ", min bulk ESS ",
      round(d$min_ess_bulk), "). See ei_hmc_diag(); ",
      if (model == "bounded") "try a larger thin (e.g., thin = 100) or more samples/burnin." else "try more samples/burnin or adapt_delta = 0.99.",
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
