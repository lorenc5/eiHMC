#' Build an rpvDF table from estimates (for eiExpand and eiCompare plots)
#'
#' Reshapes an `estimates` table (columns `cand`, `race`, `mean`, `ci_lower`,
#' `ci_upper`, on the 0-1 scale) into the racially polarized voting data frame
#' ("rpvDF") layout used by `eiExpand::rpv_plot()` and `eiCompare::rpv_coef_plot()`,
#' with estimates and bounds in percent. Exported so other packages (for example
#' `eiNominate`) can produce identical tables.
#'
#' @param est An estimates data.frame.
#' @param model Label for the `Model` column (e.g., `"RxC-HMC"`).
#' @param contest Contest name.
#' @param candidates Optional named vector of candidate display names (names match `cand`).
#' @param race_labels Optional named vector of group display names (names match `race`).
#' @param year,jurisdiction,election_type,party Optional descriptors. `party` may be
#'   a named vector by candidate.
#' @return A data.frame with `original_name`, `Model`, `Election_Type`, `Year`,
#'   `Jurisdiction`, `Contest`, `Candidate`, `Party`, `Preferred_Candidate` (the
#'   group giving the candidate the most support), `Voter_Race`, `Estimate`,
#'   `Lower_Bound`, `Upper_Bound`.
#' @examples
#' est <- data.frame(
#'   cand = c("a", "a", "b", "b"), race = c("min", "wht", "min", "wht"),
#'   mean = c(.8, .2, .2, .8), ci_lower = c(.7, .15, .1, .75), ci_upper = c(.9, .25, .3, .85)
#' )
#' rpvDF_build(est, model = "RxC-HMC", contest = "Example")
#' @export
rpvDF_build <- function(est, model = "RxC-HMC", contest = "", candidates = NULL, race_labels = NULL,
                        year = NA, jurisdiction = NA, election_type = NA, party = NA) {
  need <- c("cand", "race", "mean", "ci_lower", "ci_upper")
  if (!all(need %in% names(est))) stop("`est` needs columns: ", paste(need, collapse = ", "), call. = FALSE)
  cc <- unique(est$cand)
  nm <- if (is.null(candidates)) stats::setNames(cc, cc) else candidates
  rl <- if (is.null(race_labels)) stats::setNames(unique(est$race), unique(est$race)) else race_labels
  lab <- function(v, map) ifelse(v %in% names(map), map[v], v)
  pref <- vapply(cc, function(x) {
    e <- est[est$cand == x, ]
    lab(e$race[which.max(e$mean)], rl)
  }, character(1))
  pty <- if (length(party) > 1) unname(party[est$cand]) else party
  out <- data.frame(
    original_name = est$cand, Model = model, Election_Type = election_type, Year = year,
    Jurisdiction = jurisdiction, Contest = contest, Candidate = unname(lab(est$cand, nm)), Party = pty,
    Preferred_Candidate = unname(pref[est$cand]), Voter_Race = unname(lab(est$race, rl)),
    Estimate = 100 * est$mean, Lower_Bound = 100 * est$ci_lower, Upper_Bound = 100 * est$ci_upper,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' Convert ei_hmc() results for eiExpand::rpv_plot()
#'
#' Produces the rpvDF layout used by `eiExpand::rpv_plot()` and
#' `eiCompare::rpv_coef_plot()`. Pass several fits (for example from `ei_hmc()`,
#' `eiCompare::ei_iter()` and `eiCompare::ei_rxc()`) as a named list to stack them for
#' `rpv_plot(panelBy = "Model")`.
#'
#' @param fit An `ei_hmc()` fit, or a named list of `eiCompare`-style fits (names
#'   become the `Model` labels).
#' @inheritParams rpvDF_build
#' @param drop_other Logical. Drop the residual `other_choice` (default `TRUE`).
#' @return An rpvDF data.frame (see [rpvDF_build()]).
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' rpv <- hmc_rpvDF(fit,
#'   contest = "Toy contest",
#'   candidates = c(cand_a = "Candidate A", cand_b = "Candidate B"),
#'   race_labels = c(minority = "Minority", white = "White")
#' )
#' rpv
#' \donttest{
#' if (requireNamespace("eiExpand", quietly = TRUE)) eiExpand::rpv_plot(rpv)
#' }
#' @export
hmc_rpvDF <- function(fit, contest = "", candidates = NULL, race_labels = NULL, year = NA,
                      jurisdiction = NA, election_type = NA, party = NA, drop_other = TRUE) {
  fits <- if (!is.null(fit$estimates)) stats::setNames(list(fit), if (!is.null(fit$type)) fit$type else "RxC-HMC") else fit
  if (is.null(names(fits))) stop("Supply a named list of fits.", call. = FALSE)
  out <- do.call(rbind, lapply(names(fits), function(nm) {
    e <- standardize_estimates(fits[[nm]])
    if (drop_other) e <- e[e$cand != "other_choice", ]
    rpvDF_build(e,
      model = nm, contest = contest, candidates = candidates, race_labels = race_labels,
      year = year, jurisdiction = jurisdiction, election_type = election_type, party = party
    )
  }))
  rownames(out) <- NULL
  out
}

#' Side-by-side table of estimates from several methods
#'
#' Lines up district estimates from several fits (for example [ei_hmc()],
#' `eiCompare::ei_iter()`, `eiCompare::ei_rxc()`, and Goodman regression) so methods
#' can be triangulated, as recommended for RPV analysis. Estimates are reported in
#' percent with credible intervals where available.
#'
#' @param fits A named list of fits with `estimates` tables (names become column labels).
#' @param digits Rounding.
#' @return A data.frame with `cand`, `race` and, for each method, the estimate and
#'   interval as text, plus the numeric estimates in columns `est_<method>`.
#' @examples
#' data(toy_rxc)
#' f1 <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' f2 <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   model = "logistic", samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' ei_compare_table(list(Dirichlet = f1, Logistic = f2))
#' @export
ei_compare_table <- function(fits, digits = 1) {
  if (is.null(names(fits))) stop("`fits` must be a named list.", call. = FALSE)
  tabs <- lapply(names(fits), function(nm) {
    e <- standardize_estimates(fits[[nm]])
    txt <- ifelse(is.na(e$ci_lower), formatC(100 * e$mean, format = "f", digits = digits),
      sprintf(
        "%s [%s, %s]", formatC(100 * e$mean, format = "f", digits = digits),
        formatC(100 * e$ci_lower, format = "f", digits = digits), formatC(100 * e$ci_upper, format = "f", digits = digits)
      )
    )
    d <- data.frame(cand = e$cand, race = e$race, txt, 100 * e$mean, stringsAsFactors = FALSE)
    names(d)[3:4] <- c(nm, paste0("est_", nm))
    d
  })
  out <- Reduce(function(a, b) merge(a, b, by = c("cand", "race"), all = TRUE), tabs)
  out[order(out$cand, out$race), ]
}

#' @noRd
standardize_estimates <- function(fit) {
  e <- fit$estimates
  if (is.null(e)) stop("Fit has no `estimates`.", call. = FALSE)
  if (!"ci_lower" %in% names(e)) e$ci_lower <- NA_real_
  if (!"ci_upper" %in% names(e)) e$ci_upper <- NA_real_
  # eiCompare ei_iter/ei_rxc may report percentages
  if (max(e$mean, na.rm = TRUE) > 1.5) {
    e$mean <- e$mean / 100
    e$ci_lower <- e$ci_lower / 100
    e$ci_upper <- e$ci_upper / 100
  }
  e[, c("cand", "race", "mean", "ci_lower", "ci_upper")]
}
