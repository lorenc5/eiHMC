#' Lump minor candidates into an "other" column
#'
#' Combines candidates whose overall vote share falls below a threshold (default
#' 10%) into a single column, a common practice in crowded contests (for example,
#' California top-two primaries). RxC-HMC is stable with or without lumping, but
#' lumping reduces run time and is required for `eiCompare::ei_rxc()` to converge in
#' many large fields.
#'
#' @inheritParams ei_hmc
#' @param threshold Overall vote share below which a candidate is lumped.
#' @param keep Candidates never to lump.
#' @param other_name Name of the new column.
#' @return A list with `data` (the data with the new column) and `cand_cols` (the
#'   new candidate columns), and `lumped` (the candidates combined).
#' @examples
#' d <- data.frame(a = c(.5, .6), b = c(.3, .25), c = c(.12, .1), d = c(.08, .05), total = c(500, 400))
#' lump_candidates(d, c("a", "b", "c", "d"), "total", threshold = 0.10)
#' @export
lump_candidates <- function(data, cand_cols, totals_col, threshold = 0.10, keep = NULL, other_name = "other_cands") {
  tot <- data[[totals_col]]
  overall <- vapply(cand_cols, function(cc) sum(data[[cc]] * tot) / sum(tot), numeric(1))
  lump <- setdiff(names(overall)[overall < threshold], keep)
  if (length(lump) < 2) {
    return(list(data = data, cand_cols = cand_cols, lumped = character()))
  }
  data[[other_name]] <- rowSums(data[, lump, drop = FALSE])
  list(data = data, cand_cols = c(setdiff(cand_cols, lump), other_name), lumped = lump)
}

#' Convert vote and group counts to shares
#'
#' Converts candidate vote counts and group counts (for example, voting-age
#' population or BISG-weighted voter counts) to the within-precinct proportions that
#' [ei_hmc()] expects, and adds a totals column.
#'
#' @param data A data.frame.
#' @param cand_cols,race_cols Columns holding counts.
#' @param totals_col Name of the totals column to create (or use, if present).
#' @param totals_from `"votes"` (default; totals are the sum of candidate votes) or
#'   `"groups"` (the sum of group counts).
#' @return `data` with candidate and group columns converted to proportions.
#' @examples
#' d <- data.frame(a = c(300, 200), b = c(200, 300), wht = c(400, 100), min = c(100, 400))
#' stdize_shares(d, c("a", "b"), c("wht", "min"))
#' @export
stdize_shares <- function(data, cand_cols, race_cols, totals_col = "total", totals_from = c("votes", "groups")) {
  totals_from <- match.arg(totals_from)
  vt <- rowSums(data[, cand_cols, drop = FALSE])
  gt <- rowSums(data[, race_cols, drop = FALSE])
  if (!totals_col %in% names(data)) data[[totals_col]] <- if (totals_from == "votes") vt else gt
  for (cc in cand_cols) data[[cc]] <- ifelse(vt > 0, data[[cc]] / vt, 0)
  for (rc in race_cols) data[[rc]] <- ifelse(gt > 0, data[[rc]] / gt, 0)
  data
}

#' Prior sensitivity analysis
#'
#' Refits the model over a grid of prior settings and reports how much the district
#' estimates move. If estimates shift substantially as the prior changes, the data
#' are not driving the results for that group, and the analyst should say so. The
#' default grid depends on the model. For `model = "dirichlet"` it varies the prior
#' on average support (`phi_conc`), the precinct concentration (`kappa_rate`) and the
#' floor (`alpha_floor`); for `model = "bounded"`, `phi_conc` and `kappa_rate`; otherwise it varies the pooling between groups (`tau_sd`),
#' the precinct spread (`s_sd`) and the scale of the common anchor (`prior_mu_sd`).
#' For a fit with a covariate the refits use the same covariate, and the default grid
#' also varies the slope prior (`delta_sd`).
#'
#' @param object A fit from [ei_hmc()] (its data and settings are reused).
#' @param data The data used to fit `object`.
#' @param grid A data.frame of prior settings (columns named as [ei_hmc()]'s prior
#'   arguments for the fitted model), or `NULL` for the default grid.
#' @param ... Further arguments passed to [ei_hmc()] (for example `samples`).
#' @return A data.frame of estimates (`cand`, `race`, `mean`, `ci_lower`,
#'   `ci_upper`) for each prior setting, with the setting in columns, and an
#'   attribute `range` giving, for each candidate and group, the spread of the
#'   posterior means across settings.
#' @examples
#' \donttest{
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' ps <- prior_sensitivity(fit, toy_rxc$data, samples = 300, burnin = 300, n_chains = 2)
#' attr(ps, "range")
#' }
#' @export
prior_sensitivity <- function(object, data, grid = NULL, ...) {
  if (!inherits(object, "eiHMC")) stop("`object` must come from ei_hmc().", call. = FALSE)
  default_grid <- is.null(grid)
  if (default_grid) {
    grid <- if (object$model == "dirichlet") {
      C <- ncol(object$inputs$y)
      data.frame(
        phi_conc = c(1, 0.5, 2, 1, 1, 1, 1),
        kappa_shape = 4 * C,
        kappa_rate = c(0.5, 0.5, 0.5, 0.25, 1, 0.5, 0.5),
        alpha_floor = c(0.5, 0.5, 0.5, 0.5, 0.5, 0.25, 1)
      )
    } else if (object$model == "bounded") {
      C <- ncol(object$inputs$y)
      data.frame(
        phi_conc = c(1, 0.5, 2, 1, 1),
        kappa_shape = 4 * C,
        kappa_rate = c(0.5, 0.5, 0.5, 0.25, 1)
      )
    } else {
      data.frame(
        tau_sd = c(0.5, 1, 2, 1, 1, 1, 1),
        s_sd = c(2, 2, 2, 0.5, 4, 2, 2),
        prior_mu_sd = c(1.5, 1.5, 1.5, 1.5, 1.5, 0.75, 3)
      )
    }
  }
  if (default_grid && !is.null(object$covariate)) {
    grid$delta_sd <- 1
    grid <- rbind(grid, transform(grid[1, ], delta_sd = 0.5), transform(grid[1, ], delta_sd = 2))
  }
  base <- object$inputs$priors
  args <- list(...)
  if (identical(object$model, "bounded") && is.null(args$thin)) args$thin <- object$inputs$thin
  res <- lapply(seq_len(nrow(grid)), function(i) {
    pr <- as.list(base)
    for (nm in names(grid)) pr[[nm]] <- grid[[nm]][i]
    f <- do.call(ei_hmc, c(list(
      data = data, cand_cols = object$inputs$cand_cols, race_cols = object$inputs$race_cols,
      totals_col = object$inputs$totals_col, model = object$model, precinct = FALSE, ret_mcmc = FALSE,
      covariate = object$inputs$covariate
    ), pr, args))
    e <- f$estimates[, c("cand", "race", "mean", "ci_lower", "ci_upper")]
    cbind(e, as.data.frame(pr), max_rhat = f$diagnostics$max_rhat)
  })
  out <- do.call(rbind, res)
  rng <- do.call(rbind, lapply(split(out, list(out$cand, out$race), drop = TRUE), function(d) {
    data.frame(cand = d$cand[1], race = d$race[1], min_mean = min(d$mean), max_mean = max(d$mean), spread = diff(range(d$mean)))
  }))
  rownames(rng) <- NULL
  attr(out, "range") <- rng
  out
}

#' Homogeneous precinct analysis
#'
#' Reports candidate support in precincts where one group makes up at least a given
#' share of voters (default 80%), a model-free check on EI estimates that courts
#' often ask for. Groups with no homogeneous precincts are omitted.
#'
#' @inheritParams ei_hmc
#' @param threshold Minimum group share for a precinct to count as homogeneous.
#' @return A data.frame with `race`, `n_precincts`, `voters`, and the vote-weighted
#'   share for each candidate in that group's homogeneous precincts.
#' @examples
#' data(toy_rxc)
#' ei_homogeneous(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total", threshold = 0.7)
#' @export
ei_homogeneous <- function(data, cand_cols, race_cols, totals_col, threshold = 0.8) {
  rows <- lapply(race_cols, function(r) {
    h <- data[data[[r]] >= threshold, , drop = FALSE]
    if (!nrow(h)) {
      return(NULL)
    }
    tot <- h[[totals_col]]
    sh <- vapply(cand_cols, function(cc) sum(h[[cc]] * tot) / sum(tot), numeric(1))
    data.frame(race = r, n_precincts = nrow(h), voters = sum(tot), t(sh), check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) message("No precinct has any group at or above ", threshold, ".")
  out
}

#' Simulate precinct election data with known group support
#'
#' Generates precinct-level returns for `n_groups` groups and `n_cands` candidates,
#' following the design used to evaluate RxC-HMC: precinct sizes uniform on
#' `voters`, group shares drawn from a Dirichlet (or, for two groups, the minority
#' share from a Beta distribution: `heterogeneity = "high"` is Beta(2, 5), `"low"` is
#' Beta(8, 25)), precinct-level support Dirichlet(`kappa` x truth) around each
#' group's true support, and multinomial votes. Returns the realized
#' (empirical) group support as the truth.
#'
#' @param n_precincts Number of precincts.
#' @param truth A matrix of true support, groups in rows (named), candidates in
#'   columns, rows summing to one. Defaults to a polarized two-group, two-candidate
#'   contest (minority 80/20, white 25/75).
#' @param heterogeneity For two groups: `"high"` or `"low"` variation in minority
#'   share across precincts. For more groups, the Dirichlet concentration of group
#'   shares (`"high"` = 3, `"low"` = 15). Ignored when `max_share` is given.
#' @param max_share Two or three groups: the share of the first group (the first
#'   row of `truth`) in the precinct where it is largest. When given, the first
#'   group's precinct shares follow `profile` instead of a Beta distribution, as in
#'   the design of Collingwood, Oskooii, Barreto and Gross, and each group's voters
#'   are the rounded share times the precinct's voters. With three groups, the second
#'   group's share in each precinct is drawn uniformly from `second_share` (capped
#'   so the first two groups are at most 95% of the precinct), and the last group
#'   (row three) is the remainder.
#' @param profile With `max_share`: `"spread"` (shares spread between near 0 and
#'   `max_share`, so several precincts are near the maximum) or `"outlier"` (one
#'   precinct at `max_share`, the rest spread up to `max_share / 2`).
#' @param second_share With `max_share` and three groups: the range of the second
#'   group's share in each precinct (default 0 to 0.30).
#' @param group_means Average group shares (for three or more groups).
#' @param kappa Precinct concentration of support around the truth (default 50).
#' @param voters Range of voters per precinct.
#' @param seed Optional random seed.
#' @return A list with `data` (ready for [ei_hmc()]: candidate and group shares and
#'   `total`), `truth` (realized group support, groups by candidates) and
#'   `theta` (the generating support).
#' @examples
#' sim <- sim_rxc(n_precincts = 20, heterogeneity = "low", seed = 1)
#' head(sim$data)
#' sim$truth
#'
#' # most-minority precinct 45% minority, several precincts near it
#' sim2 <- sim_rxc(n_precincts = 25, max_share = 0.45, profile = "spread", seed = 1)
#' max(sim2$data$minority)
#'
#' # three groups and three candidates: a second minority group (0-30% of each
#' # precinct) whose support is a 30/70 blend of the first minority's and white voters'
#' th <- rbind(minority = c(0.65, 0.20, 0.15), white = c(0.20, 0.50, 0.30))
#' th3 <- rbind(th["minority", ], 0.3 * th["minority", ] + 0.7 * th["white", ], th["white", ])
#' dimnames(th3) <- list(c("minority", "minority2", "white"), c("cand_a", "cand_b", "cand_c"))
#' sim3 <- sim_rxc(n_precincts = 25, truth = th3, max_share = 0.45, seed = 1)
#' sim3$truth
#' @export
sim_rxc <- function(n_precincts = 25,
                    truth = rbind(minority = c(cand_a = 0.80, cand_b = 0.20), white = c(cand_a = 0.25, cand_b = 0.75)),
                    heterogeneity = c("high", "low"), group_means = NULL, kappa = 50,
                    voters = c(200, 800), seed = NULL, max_share = NULL, profile = c("spread", "outlier"),
                    second_share = c(0, 0.30)) {
  heterogeneity <- match.arg(heterogeneity)
  profile <- match.arg(profile)
  if (!is.null(seed)) set.seed(seed)
  if (is.null(rownames(truth))) rownames(truth) <- paste0("group", seq_len(nrow(truth)))
  if (is.null(colnames(truth))) colnames(truth) <- paste0("cand_", letters[seq_len(ncol(truth))])
  K <- nrow(truth)
  C <- ncol(truth)
  rdir <- function(a) {
    g <- stats::rgamma(length(a), a)
    g / sum(g)
  }
  tot <- round(stats::runif(n_precincts, voters[1], voters[2]))
  if (!is.null(max_share)) {
    if (!K %in% 2:3) stop("`max_share` requires two or three groups.", call. = FALSE)
    if (max_share <= 0 || max_share >= 1) stop("`max_share` must be between 0 and 1.", call. = FALSE)
    u <- stats::runif(n_precincts, 0.02, 1)
    if (profile == "spread") {
      x <- max_share * u / max(u)
    } else {
      x <- (max_share / 2) * u / max(u)
      x[which.max(u)] <- max_share
    }
    n1 <- pmax(1, round(tot * x))
    if (K == 2) {
      Nk <- cbind(n1, tot - n1)
    } else {
      x2 <- pmin(stats::runif(n_precincts, second_share[1], second_share[2]), 0.95 - x)
      n2 <- round(tot * x2)
      Nk <- cbind(n1, n2, tot - n1 - n2)
    }
  } else if (K == 2) {
    x <- if (heterogeneity == "high") stats::rbeta(n_precincts, 2, 5) else stats::rbeta(n_precincts, 8, 25)
    sh <- cbind(x, 1 - x)
  } else {
    gm <- if (is.null(group_means)) rep(1 / K, K) else group_means / sum(group_means)
    a <- if (heterogeneity == "high") 3 else 15
    sh <- t(replicate(n_precincts, rdir(a * gm)))
  }
  if (is.null(max_share)) {
    Nk <- t(vapply(seq_len(n_precincts), function(j) stats::rmultinom(1, tot[j], sh[j, ])[, 1], numeric(K)))
  }
  V <- array(0, c(n_precincts, K, C))
  for (j in seq_len(n_precincts)) {
    for (k in seq_len(K)) {
      V[j, k, ] <- stats::rmultinom(1, Nk[j, k], rdir(kappa * truth[k, ]))[, 1]
    }
  }
  y <- apply(V, c(1, 3), sum)
  emp <- t(vapply(seq_len(K), function(k) colSums(V[, k, , drop = FALSE][, 1, ]) / max(sum(Nk[, k]), 1), numeric(C)))
  dimnames(emp) <- dimnames(truth)
  d <- data.frame(precinct = seq_len(n_precincts), total = tot)
  for (c in seq_len(C)) d[[colnames(truth)[c]]] <- y[, c] / tot
  for (k in seq_len(K)) d[[rownames(truth)[k]]] <- Nk[, k] / tot
  list(data = d, truth = emp, theta = truth)
}
