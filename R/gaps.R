#' Between-group differences in support (polarization test)
#'
#' Computes the posterior distribution of the difference in support for each
#' candidate between a group and a reference group (for example, Black minus white
#' support for the Black-preferred candidate), with a credible interval and the
#' posterior probability that the difference is positive. A racially polarized
#' contest is typically one in which the groups prefer different candidates and the
#' interval for the gap excludes zero.
#'
#' Works on any `eiCompare`-style object that stores `district_samples` with columns
#' named `cand_race` (for example [ei_hmc()] and `eiNominate::ei_nominate()` fits).
#'
#' @param object A fit with `district_samples`.
#' @param group Group(s) to compare (defaults to every group except `reference`).
#' @param reference Reference group (defaults to the last group in the fit, which by
#'   convention is white voters).
#' @param cand Candidate(s) (defaults to all).
#' @param ci_size Width of the credible interval (default 0.95).
#' @return A data.frame with `cand`, `group`, `reference`, `gap` (posterior mean),
#'   `ci_lower`, `ci_upper`, `prob_positive`, `group_prefers` and
#'   `reference_prefers` (each group's top candidate), and `polarized` (`TRUE` when
#'   the two groups prefer different candidates and the gap interval for the group's
#'   preferred candidate excludes zero).
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' rpv_gap(fit)
#' @export
rpv_gap <- function(object, group = NULL, reference = NULL, cand = NULL, ci_size = 0.95) {
  est <- object$estimates
  ds <- object$district_samples
  if (is.null(ds) || is.null(est)) stop("`object` needs `estimates` and `district_samples`.", call. = FALSE)
  races <- unique(est$race)
  cands <- unique(est$cand)
  if (is.null(reference)) reference <- races[length(races)]
  if (is.null(group)) group <- setdiff(races, reference)
  if (!is.null(cand)) cands <- intersect(cands, cand)
  if (!reference %in% races) stop("`reference` not found among the groups.", call. = FALSE)
  lo <- (1 - ci_size) / 2
  top <- function(r) {
    e <- est[est$race == r & est$cand %in% unique(est$cand), ]
    e$cand[which.max(e$mean)]
  }
  ref_pref <- top(reference)
  rows <- list()
  for (g in group) {
    gp <- top(g)
    for (c in cands) {
      d <- ds[[paste(c, g, sep = "_")]] - ds[[paste(c, reference, sep = "_")]]
      if (is.null(d) || !length(d)) next
      ci <- stats::quantile(d, c(lo, 1 - lo))
      rows[[length(rows) + 1]] <- data.frame(
        cand = c, group = g, reference = reference, gap = mean(d), ci_lower = ci[[1]],
        ci_upper = ci[[2]], prob_positive = mean(d > 0), group_prefers = gp,
        reference_prefers = ref_pref, stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out$polarized <- out$group_prefers != out$reference_prefers & out$cand == out$group_prefers & out$ci_lower > 0
  rownames(out) <- NULL
  out
}
