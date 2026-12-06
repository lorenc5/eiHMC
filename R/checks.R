#' Check precinct data before ecological inference
#'
#' Screens precinct-level data for problems that make ecological inference fail or
#' mislead, and reports them in plain language. [ei_hmc()] and [ei_bounds()] call it
#' automatically (as does `eiNominate::ei_nominate()`); run it yourself to inspect
#' a dataset before fitting.
#'
#' **Errors** (the data cannot be fit as they are):
#' * missing values in candidate, group or totals columns;
#' * negative values. Negative group shares or counts usually come from
#'   survey-based estimates such as citizen voting-age population (CVAP) or other ACS
#'   tables, whose margins of error, or the subtraction of one estimate from another
#'   (e.g., "other" = total - white - Black - Latino), can produce values below zero.
#'   They can also come from errors when merging BISG estimates or election returns.
#'   Fix the source, or set the values to zero and rescale the shares;
#' * candidate or group values above 1 (the columns look like counts, not proportions;
#'   see [stdize_shares()]);
#' * fewer than two groups;
#' * for single-vote contests, candidate shares that sum to well above 1 in some
#'   precinct (a vote-for-N contest);
#' * group shares that do not sum to 1 (beyond `tol`) in some precinct. This is often
#'   a data error the analyst has not noticed: a group left out of `race_cols` (e.g.,
#'   "other"), shares taken from different sources or years (CVAP vs. BISG), or a
#'   bad merge. The message lists the precincts and how to fix them. To fit anyway by
#'   rescaling each precinct's shares to sum to 1, set `rescale = TRUE` (a warning
#'   then reports the rescaling). Deviations within `tol` are treated as rounding.
#'
#' **Warnings** (the model can still be fit):
#' * candidate shares that sum to less than 1 (write-ins, undervotes, candidates not
#'   included): the message lists the precincts and what to check; the remainder is
#'   modeled as an extra choice, `other_choice`, if it exceeds 2% of a precinct's
#'   voters, and is otherwise treated as rounding;
#' * candidate shares that sum to slightly more than 1 (within `tol`): treated as
#'   rounding;
#' * precincts with zero voters, which contribute nothing to the estimates.
#'
#' @param data A data.frame of precinct-level data.
#' @param cand_cols Candidate vote-share columns (proportions).
#' @param race_cols Group share columns (proportions).
#' @param totals_col Column with total voters (or ballots) per precinct.
#' @param tol Tolerance for shares summing to 1 (default 0.01).
#' @param single_vote Logical. `TRUE` (default) for single-vote contests, where
#'   candidate shares should sum to at most 1. `FALSE` for vote-for-N contests, where
#'   they can sum to more than 1 and the candidate-sum checks are skipped.
#' @param rescale Logical. If `TRUE`, group shares that do not sum to 1 are rescaled
#'   within each precinct (with a warning) instead of stopping. Default `FALSE`.
#' @param id_col Optional column used to name precincts in messages (defaults to
#'   `precinct` if present, otherwise row numbers).
#' @param warn Logical. Issue warnings (default `TRUE`); errors are always raised.
#' @return Invisibly, a list with `ok` (`TRUE` if no warnings), `warnings` (character
#'   vector) and per-precinct sums `race_sum` and `cand_sum`.
#' @examples
#' data(toy_rxc)
#' check_ei_data(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total")
#'
#' # a negative CVAP-based share stops with an explanation
#' bad <- toy_rxc$data
#' bad$minority[3] <- -0.02
#' try(check_ei_data(bad, c("cand_a", "cand_b"), c("minority", "white"), "total"))
#' @export
check_ei_data <- function(data, cand_cols, race_cols, totals_col, tol = 0.01, single_vote = TRUE,
                          rescale = FALSE, id_col = NULL, warn = TRUE) {
  if (!is.data.frame(data)) stop("`data` must be a data.frame.", call. = FALSE)
  miss <- setdiff(c(cand_cols, race_cols, totals_col), names(data))
  if (length(miss)) stop("Columns not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)
  if (length(race_cols) < 2) stop("`race_cols` needs at least two groups.", call. = FALSE)
  if (length(cand_cols) < 1) stop("`cand_cols` needs at least one candidate.", call. = FALSE)
  if (is.null(id_col) && "precinct" %in% names(data)) id_col <- "precinct"
  ids <- if (!is.null(id_col) && id_col %in% names(data)) as.character(data[[id_col]]) else as.character(seq_len(nrow(data)))
  where <- function(rows, n = 10) {
    s <- paste(utils::head(ids[rows], n), collapse = ", ")
    if (length(rows) > n) s <- paste0(s, ", ... (", length(rows), " in all)")
    s
  }
  cols <- c(cand_cols, race_cols, totals_col)
  for (cl in cols) {
    if (!is.numeric(data[[cl]])) stop("Column `", cl, "` is not numeric.", call. = FALSE)
  }

  # ---- errors ----
  na_rows <- which(!stats::complete.cases(data[, cols, drop = FALSE]))
  if (length(na_rows)) {
    stop("Missing values in candidate, group or totals columns in precinct(s): ", where(na_rows),
      ". Remove these precincts or fill in the missing values.",
      call. = FALSE
    )
  }
  neg <- vapply(cols, function(cl) any(data[[cl]] < 0), logical(1))
  if (any(neg)) {
    msg <- vapply(cols[neg], function(cl) {
      r <- which(data[[cl]] < 0)
      sprintf("  `%s`: %d precinct(s) (%s), minimum %s", cl, length(r), where(r, 5), signif(min(data[[cl]]), 3))
    }, character(1))
    stop("Negative values in the precinct data:\n", paste(msg, collapse = "\n"),
      "\nShares and counts cannot be negative. Negative group values usually come from survey-based ",
      "estimates such as CVAP/ACS (margins of error, or computing a group as total minus other groups), ",
      "or from errors when merging BISG estimates or election returns. Fix the source, or set the values ",
      "to 0 and rescale the shares so they sum to 1, then refit.",
      call. = FALSE
    )
  }
  big <- vapply(c(cand_cols, race_cols), function(cl) any(data[[cl]] > 1 + 1e-8), logical(1))
  if (any(big)) {
    stop("Candidate and group columns must be proportions between 0 and 1, but these have values above 1: ",
      paste(c(cand_cols, race_cols)[big], collapse = ", "),
      ". They look like counts; convert them with stdize_shares().",
      call. = FALSE
    )
  }
  tot <- data[[totals_col]]
  cand_sum <- rowSums(data[, cand_cols, drop = FALSE])
  race_sum <- rowSums(data[, race_cols, drop = FALSE])
  if (single_vote) {
    over <- which(cand_sum > 1 + tol)
    if (length(over)) {
      stop(sprintf(
        "Candidate shares sum to more than 1 (up to %.3f) in %d precinct(s): %s. A single-vote model needs shares that sum to at most 1. If this is a vote-for-N (multi-seat) contest, fit one model per candidate (candidate vs. not); otherwise check the vote shares.",
        max(cand_sum), length(over), where(over)
      ), call. = FALSE)
    }
  }

  # ---- warnings ----
  w <- character()
  zero <- which(tot <= 0 | race_sum <= 0)
  if (length(zero)) {
    w <- c(w, sprintf("%d precinct(s) have zero voters and contribute nothing to the estimates: %s.", length(zero), where(zero)))
  }
  rdev <- which(abs(race_sum - 1) > tol & race_sum > 0)
  if (length(rdev)) {
    head_msg <- sprintf(
      "Group shares (%s) do not sum to 1 in %d of %d precincts (sums range from %.3f to %.3f): %s.",
      paste(race_cols, collapse = ", "), length(rdev), nrow(data), min(race_sum[rdev]), max(race_sum[rdev]), where(rdev)
    )
    if (!rescale) {
      stop(head_msg,
        "\nThis is often a data error. Check that:\n",
        "  * every group is included in `race_cols` (sums below 1 often mean a missing group, e.g., 'other' or 'Asian');\n",
        "  * the shares come from one source and year (mixing CVAP, ACS and BISG estimates gives sums that are off);\n",
        "  * the precinct merge matched the right rows, and shares are not double counted (sums above 1).\n",
        "Fix the data, or set rescale = TRUE to rescale each precinct's shares to sum to 1 and fit anyway.",
        call. = FALSE
      )
    }
    w <- c(w, paste(head_msg, "Rescaled to sum to 1 within each precinct because rescale = TRUE."))
  }
  if (single_vote) {
    under <- which(cand_sum < 1 - tol & tot > 0)
    if (length(under)) {
      big_rest <- any((1 - cand_sum) > 0.02 & tot > 0)
      w <- c(w, sprintf(
        "Candidate shares (%s) sum to less than 1 in %d of %d precincts (as low as %.3f): %s. %s Check that every candidate in the contest is in `cand_cols`, and that the shares were computed on the same base (all ballots or all candidate votes) as `%s`. If the remainder is write-ins or undervotes, no action is needed.",
        paste(cand_cols, collapse = ", "), length(under), nrow(data), min(cand_sum[under]), where(under),
        if (big_rest) {
          "The remainder is modeled as an extra choice, 'other_choice', and the fit proceeds."
        } else {
          "The remainder is small and is treated as rounding; the fit proceeds."
        },
        totals_col
      ))
    }
    slight <- which(cand_sum > 1 + 1e-8 & cand_sum <= 1 + tol)
    if (length(slight)) {
      w <- c(w, sprintf(
        "Candidate shares sum to slightly more than 1 (up to %.4f) in %d precinct(s); treated as rounding.",
        max(cand_sum[slight]), length(slight)
      ))
    }
  }
  if (warn) for (m in w) warning(m, call. = FALSE)
  invisible(list(ok = !length(w), warnings = w, race_sum = race_sum, cand_sum = cand_sum))
}
