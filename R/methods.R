#' Print and summarize ei_hmc() results
#'
#' `print()` shows the district estimates and a one-line convergence report.
#' `summary()` adds each group's preferred candidate, the between-group gaps from
#' [rpv_gap()], and the convergence checks from [ei_hmc_diag()]. For a fit with a covariate,
#' both also show the slopes (`x$covariate$slopes`).
#'
#' @param x,object An `eiHMC` object from [ei_hmc()].
#' @param digits Digits to print.
#' @param ... Ignored.
#' @return `summary()` returns (invisibly) a list with `estimates`, `gaps` and `diagnostics`.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' fit
#' summary(fit)
#' @export
print.eiHMC <- function(x, digits = 3, ...) {
  cat(x$type, " fit", if (nzchar(x$name)) paste0(" (", x$name, ")"), ": ",
    nrow(x$inputs$y), " precincts, ", length(x$inputs$race_cols), " groups, ",
    length(x$inputs$cand_cols), " candidates\n\n",
    sep = ""
  )
  print(x$estimates, digits = digits, row.names = FALSE)
  if (!is.null(x$covariate)) print_slopes(x, digits)
  d <- x$diagnostics
  cat(sprintf(
    "\nConvergence: max R-hat %.3f, min bulk ESS %.0f, %d divergent transitions (%.1f s)\n",
    d$max_rhat, d$min_ess_bulk, as.integer(d$divergences), d$seconds
  ))
  invisible(x)
}

#' @rdname print.eiHMC
#' @export
summary.eiHMC <- function(object, digits = 3, ...) {
  cat(object$type, " summary", if (nzchar(object$name)) paste0(" (", object$name, ")"), "\n\n", sep = "")
  print(object$estimates, digits = digits, row.names = FALSE)
  if (!is.null(object$covariate)) print_slopes(object, digits)
  g <- rpv_gap(object, ci_size = object$ci_size)
  cat("\nGroup gaps (group minus ", g$reference[1], "):\n", sep = "")
  print(g, digits = digits, row.names = FALSE)
  cat("\n")
  dg <- ei_hmc_diag(object)
  print(dg)
  invisible(list(estimates = object$estimates, gaps = g, diagnostics = dg))
}

#' @export
as.data.frame.eiHMC <- function(x, ...) x$estimates

#' Coefficients (district estimates) of an ei_hmc() fit
#' @param object An `eiHMC` object.
#' @param ... Ignored.
#' @return A named vector of posterior means, named `cand_race`.
#' @export
coef.eiHMC <- function(object, ...) {
  stats::setNames(object$estimates$mean, paste(object$estimates$cand, object$estimates$race, sep = "_"))
}
