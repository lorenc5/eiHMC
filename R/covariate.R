#' Evaluate and scale the covariate of ei_hmc()
#'
#' Accepts a one-sided formula with one term (`~ x`, `~ log(x)`) or a column name. The values
#' are centered at each group's voter-weighted mean and divided by their standard deviation
#' across precincts with voters.
#' @return A list with `name`, `values`, `x` (precincts x groups, scaled), `center` (by group)
#'   and `scale`.
#' @noRd
prepare_covariate <- function(covariate, data, N) {
  if (inherits(covariate, "formula")) {
    if (length(covariate) != 2) stop("`covariate` must be a one-sided formula, such as ~ x.", call. = FALSE)
    miss <- setdiff(all.vars(covariate), names(data))
    if (length(miss)) stop("Covariate column(s) not found in `data`: ", paste(miss, collapse = ", "), ".", call. = FALSE)
    tl <- attr(stats::terms(covariate), "term.labels")
    if (length(tl) != 1) {
      stop("`covariate` must have exactly one term (found ", length(tl), "). Only one covariate is supported.", call. = FALSE)
    }
    mf <- suppressWarnings(stats::model.frame(covariate, data, na.action = stats::na.pass))
    if (ncol(mf) != 1) stop("`covariate` must have exactly one term. Only one covariate is supported.", call. = FALSE)
    name <- tl
    v <- mf[[1]]
  } else if (is.character(covariate)) {
    if (length(covariate) != 1 || is.na(covariate)) stop("Only one covariate is supported: give one column name or a formula with one term.", call. = FALSE)
    if (!covariate %in% names(data)) stop("Covariate column(s) not found in `data`: ", covariate, ".", call. = FALSE)
    name <- covariate
    v <- data[[covariate]]
  } else {
    stop("`covariate` must be a one-sided formula, such as ~ x, or a column name.", call. = FALSE)
  }
  if (!is.numeric(v) || !is.null(dim(v))) {
    stop("The covariate `", name, "` must be a single numeric variable (code a two-category variable as 0/1).", call. = FALSE)
  }
  v <- as.numeric(v)
  if (any(!is.finite(v))) {
    stop("The covariate `", name, "` has missing or infinite values in ", sum(!is.finite(v)), " precinct(s).", call. = FALSE)
  }
  use <- rowSums(N) > 0
  s <- if (sum(use) > 1) stats::sd(v[use]) else 0
  if (is.na(s) || s <= 1e-8 * max(abs(v[use]), 0)) stop("The covariate `", name, "` does not vary across precincts.", call. = FALSE)
  ctr <- vapply(seq_len(ncol(N)), function(k) {
    if (sum(N[, k]) > 0) sum(N[, k] * v) / sum(N[, k]) else mean(v[use])
  }, numeric(1))
  names(ctr) <- colnames(N)
  x <- vapply(ctr, function(m) (v - m) / s, numeric(length(v)))
  list(name = name, values = v, x = matrix(x, nrow = length(v)), center = ctr, scale = s)
}

#' Collect the slope draws (draws x K x (C - 1)) into the fit's `covariate` element
#' @noRd
summarize_covariate <- function(cov, dd, race_cols, choices, ci_size, shares) {
  K <- length(race_cols)
  C <- length(choices)
  draws <- do.call(cbind, lapply(seq_len(C - 1), function(c) {
    m <- matrix(dd[, , c], ncol = K)
    colnames(m) <- paste(choices[c], race_cols, sep = "_")
    m
  }))
  sl <- summarize_draws(draws, rep(choices[-C], each = K), rep(race_cols, C - 1), ci_size)
  sl$prob_positive <- unname(colMeans(draws > 0))
  sl <- cbind(sl[c("cand", "race")], reference = choices[C], sl[setdiff(names(sl), c("cand", "race"))])
  list(
    name = cov$name, slopes = sl, slope_samples = as.data.frame(draws), values = cov$values,
    center = cov$center, scale = cov$scale,
    share_cor = vapply(race_cols, function(r) suppressWarnings(stats::cor(cov$values, shares[, r])), numeric(1))
  )
}

#' Print the slopes of a covariate fit
#' @noRd
print_slopes <- function(x, digits = 3) {
  cv <- x$covariate
  cat("\nCovariate: ", cv$name, ". Slopes: change in log(support for cand / support for ", cv$slopes$reference[1],
    ") per standard deviation (", format(cv$scale, digits = digits), ")\n",
    sep = ""
  )
  print(cv$slopes, digits = digits, row.names = FALSE)
}
