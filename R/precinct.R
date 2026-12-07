#' Precinct-level estimates by group and candidate
#'
#' Extracts each precinct's estimated support for each candidate by each group from a
#' `model = "precinct"` or `model = "dirichlet"` fit, with posterior means and credible intervals, in long
#' (tidy) form. This is the analogue of the precinct betas returned by
#' `eiPack::ei.MD.bayes()` and of [eiCompare::extract_rxc_precinct()].
#'
#' @param object An object returned by [ei_hmc()] with `model = "precinct"` or `"dirichlet"` and
#'   `precinct = TRUE`.
#' @param ci_size Width of the credible interval (defaults to the fit's).
#' @param race,cand Optional subsets of groups and candidates to return.
#' @param wide Logical. If `TRUE`, return one row per precinct with a column
#'   `mean_<cand>_<race>` for each combination (posterior means only).
#' @return A data.frame with `precinct`, `race`, `cand`, `mean`, `sd`, `ci_lower`,
#'   `ci_upper`, `group_share` (the group's share of the precinct's voters) and
#'   `group_voters`; or the wide table if `wide = TRUE`.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' head(precinct_estimates(fit, cand = "cand_a"))
#' @export
precinct_estimates <- function(object, ci_size = NULL, race = NULL, cand = NULL, wide = FALSE) {
  if (!inherits(object, "eiHMC")) stop("`object` must come from ei_hmc().", call. = FALSE)
  ps <- object$precinct_samples
  if (is.null(ps)) {
    stop("No precinct draws: refit with model = \"precinct\" and precinct = TRUE.", call. = FALSE)
  }
  if (is.null(ci_size)) ci_size <- object$ci_size
  lo <- (1 - ci_size) / 2
  dn <- dimnames(ps)
  races <- if (is.null(race)) dn[[3]] else intersect(dn[[3]], race)
  cands <- if (is.null(cand)) intersect(dn[[4]], c(object$inputs$cand_cols, "other_choice")) else intersect(dn[[4]], cand)
  if (!length(races) || !length(cands)) stop("No matching `race` or `cand`.", call. = FALSE)
  grid <- expand.grid(j = seq_along(dn[[2]]), k = match(races, dn[[3]]), c = match(cands, dn[[4]]))
  vals <- lapply(seq_len(nrow(grid)), function(i) ps[, grid$j[i], grid$k[i], grid$c[i]])
  out <- data.frame(
    precinct = dn[[2]][grid$j], race = dn[[3]][grid$k], cand = dn[[4]][grid$c],
    mean = vapply(vals, mean, numeric(1)), sd = vapply(vals, stats::sd, numeric(1)),
    ci_lower = vapply(vals, stats::quantile, numeric(1), lo),
    ci_upper = vapply(vals, stats::quantile, numeric(1), 1 - lo),
    group_share = object$inputs$shares[cbind(grid$j, grid$k)],
    group_voters = object$inputs$N[cbind(grid$j, grid$k)],
    stringsAsFactors = FALSE
  )
  if (wide) {
    out$key <- paste("mean", out$cand, out$race, sep = "_")
    w <- stats::reshape(out[, c("precinct", "key", "mean")], idvar = "precinct", timevar = "key", direction = "wide")
    names(w) <- sub("^mean\\.", "", names(w))
    rownames(w) <- NULL
    return(w)
  }
  out
}

#' District-level posterior draws
#'
#' Returns the posterior draws of district-level support as a data.frame (one column
#' per candidate-group combination, named `cand_race`), for custom summaries. Works
#' on any `eiCompare`-style object that stores `district_samples`, including
#' `eiNominate` fits.
#'
#' @param object An object returned by [ei_hmc()] (or another `eiCompare`-style
#'   object with `district_samples`).
#' @param cand,race Optional subsets.
#' @return A data.frame of draws.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' head(district_draws(fit, cand = "cand_a"))
#' @export
district_draws <- function(object, cand = NULL, race = NULL) {
  ds <- object$district_samples
  if (is.null(ds)) stop("`object` has no district_samples.", call. = FALSE)
  est <- object$estimates
  keep <- rep(TRUE, nrow(est))
  if (!is.null(cand)) keep <- keep & est$cand %in% cand
  if (!is.null(race)) keep <- keep & est$race %in% race
  cols <- paste(est$cand[keep], est$race[keep], sep = "_")
  ds[, intersect(cols, names(ds)), drop = FALSE]
}

#' Deterministic (Duncan-Davis) bounds
#'
#' Computes the range of each group's support for each candidate that is
#' arithmetically consistent with each precinct's returns, and the district-level
#' bounds implied by summing the precinct bounds (weighted by group voters). Narrow
#' bounds mean the precinct data are informative for that group; bounds near 0 to 1
#' mean any estimate rests on the model's assumptions. Mirrors the bounds in
#' `eiPack::bounds()`.
#'
#' @inheritParams ei_hmc
#' @return A list with `precinct` (data.frame of `precinct`, `race`, `cand`,
#'   `lower`, `upper`, `width`) and `district` (the same by `race` and `cand`).
#' @examples
#' data(toy_rxc)
#' b <- ei_bounds(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total")
#' b$district
#' @export
ei_bounds <- function(data, cand_cols, race_cols, totals_col, rescale = FALSE) {
  check_hmc_args(data, cand_cols, race_cols, totals_col, rescale = rescale)
  inp <- prepare_counts(data, cand_cols, race_cols, totals_col)
  N <- inp$N
  Y <- inp$y[, cand_cols, drop = FALSE]
  tot <- rowSums(N)
  rows <- list()
  for (k in seq_along(race_cols)) {
    for (c in seq_along(cand_cols)) {
      nk <- N[, k]
      lowc <- ifelse(nk > 0, pmax(0, (Y[, c] - (tot - nk)) / nk), NA)
      upc <- ifelse(nk > 0, pmin(1, Y[, c] / nk), NA)
      rows[[length(rows) + 1]] <- data.frame(
        precinct = inp$precinct_id, race = race_cols[k], cand = cand_cols[c],
        lower = lowc, upper = upc, width = upc - lowc, group_voters = nk, stringsAsFactors = FALSE
      )
    }
  }
  pr <- do.call(rbind, rows)
  dist <- do.call(rbind, lapply(split(pr, list(pr$race, pr$cand), drop = TRUE), function(d) {
    w <- d$group_voters / sum(d$group_voters)
    data.frame(
      race = d$race[1], cand = d$cand[1], lower = sum(w * d$lower, na.rm = TRUE),
      upper = sum(w * d$upper, na.rm = TRUE), stringsAsFactors = FALSE
    )
  }))
  dist$width <- dist$upper - dist$lower
  rownames(dist) <- NULL
  list(precinct = pr, district = dist[order(dist$cand, dist$race), ])
}
