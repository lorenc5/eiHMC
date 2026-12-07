# Okabe-Ito palette (colorblind-safe), assigned to groups in a fixed order
.ei_palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")

#' @noRd
ei_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "top",
      plot.title.position = "plot",
      strip.text = ggplot2::element_text(face = "bold")
    )
}

#' Plot district-level estimates
#'
#' Point-and-interval plot of each group's estimated support for each candidate.
#' Works on any `eiCompare`-style object with an `estimates` table (for example
#' [ei_hmc()], `eiCompare::ei_rxc()`, `eiCompare::ei_iter()` with a matching layout,
#' or `eiNominate::ei_nominate()`), or on a list of such objects to compare methods
#' side by side.
#'
#' @param object A fit, or a named list of fits (names become the method labels).
#' @param cand Optional subset of candidates.
#' @param race_labels Optional named vector of display names for the groups.
#' @param cand_labels Optional named vector of display names for the candidates.
#' @param title Plot title.
#' @return A `ggplot` object.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' plot_estimates(fit)
#' @export
plot_estimates <- function(object, cand = NULL, race_labels = NULL, cand_labels = NULL,
                           title = "Estimated support by group") {
  fits <- if (inherits(object, "eiCompare") || !is.null(object$estimates)) list(object) else object
  if (is.null(names(fits))) names(fits) <- vapply(fits, function(f) if (!is.null(f$type)) f$type else "estimate", character(1))
  d <- do.call(rbind, lapply(names(fits), function(nm) {
    e <- fits[[nm]]$estimates
    e$method <- nm
    e[, c("cand", "race", "mean", "ci_lower", "ci_upper", "method")]
  }))
  if (!is.null(cand)) d <- d[d$cand %in% cand, ]
  if (!is.null(race_labels)) d$race <- ifelse(d$race %in% names(race_labels), race_labels[d$race], d$race)
  if (!is.null(cand_labels)) d$cand <- ifelse(d$cand %in% names(cand_labels), cand_labels[d$cand], d$cand)
  d$race <- factor(d$race, levels = unique(d$race))
  nm <- length(unique(d$method))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = mean, y = race, colour = race)) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = 0, linewidth = 0.8) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = .ei_palette, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = "Estimated support (posterior mean and credible interval)", y = NULL, title = title) +
    ei_theme()
  if (nm > 1) p + ggplot2::facet_grid(method ~ cand) else p + ggplot2::facet_wrap(~cand)
}

#' Plot precinct-level estimates against group share
#'
#' For one group and candidate, plots each precinct's estimated support (posterior
#' mean and interval) against the group's share of the precinct's voters, with the
#' district estimate as a dashed line. Precincts where the group is a small share of
#' voters carry little information and shrink toward the district estimate, with
#' wide intervals; precincts where the group is concentrated are estimated
#' precisely. Optionally overlays the deterministic bounds.
#'
#' @param object A `model = "precinct"` or `"dirichlet"` fit from [ei_hmc()].
#' @param race,cand The group and candidate to plot.
#' @param bounds Logical. Overlay each precinct's deterministic bounds (grey bars).
#' @param title Optional title.
#' @return A `ggplot` object.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' plot_precinct(fit, race = "minority", cand = "cand_a")
#' @export
plot_precinct <- function(object, race, cand, bounds = TRUE, title = NULL) {
  pe <- precinct_estimates(object, race = race, cand = cand)
  dist <- object$estimates$mean[object$estimates$race == race & object$estimates$cand == cand]
  p <- ggplot2::ggplot(pe, ggplot2::aes(x = group_share, y = mean))
  if (bounds && cand %in% object$inputs$cand_cols) {
    bd <- ei_bounds_from_inputs(object)
    bd <- bd[bd$race == race & bd$cand == cand, ]
    bd$group_share <- pe$group_share[match(bd$precinct, pe$precinct)]
    p <- p + ggplot2::geom_linerange(
      data = bd, ggplot2::aes(x = group_share, ymin = lower, ymax = upper),
      inherit.aes = FALSE, colour = "grey85", linewidth = 3
    )
  }
  p + ggplot2::geom_hline(yintercept = dist, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), colour = .ei_palette[1], linewidth = 0.8) +
    ggplot2::geom_point(colour = .ei_palette[1], size = 2.4) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(
      x = paste0(race, " share of precinct voters"), y = paste0(race, " support for ", cand),
      title = if (is.null(title)) paste0("Precinct estimates: ", race, " support for ", cand) else title,
      subtitle = if (bounds) "Points and lines: posterior mean and interval; grey bars: deterministic bounds; dashed: district estimate" else "Dashed line: district estimate"
    ) +
    ei_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92"))
}

#' Plot the posterior of between-group gaps
#'
#' Density of the posterior difference in support between each group and the
#' reference group, for one candidate. Mass to the right of zero means the group
#' supports the candidate more than the reference group does.
#'
#' @inheritParams rpv_gap
#' @param cand The candidate (defaults to the first group's preferred candidate).
#' @return A `ggplot` object.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' plot_gap(fit)
#' @export
plot_gap <- function(object, cand = NULL, group = NULL, reference = NULL) {
  g <- rpv_gap(object, group = group, reference = reference)
  if (is.null(cand)) cand <- g$group_prefers[1]
  ref <- g$reference[1]
  ds <- object$district_samples
  d <- do.call(rbind, lapply(unique(g$group), function(r) {
    data.frame(group = r, gap = ds[[paste(cand, r, sep = "_")]] - ds[[paste(cand, ref, sep = "_")]])
  }))
  ggplot2::ggplot(d, ggplot2::aes(x = gap, fill = group)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_density(alpha = 0.55, colour = NA) +
    ggplot2::scale_fill_manual(values = .ei_palette) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), " pts")) +
    ggplot2::labs(
      x = paste0("Difference in support for ", cand, " (group minus ", ref, ")"), y = "Posterior density",
      fill = NULL, title = paste0("Posterior gap in support for ", cand)
    ) +
    ei_theme()
}

#' Trace plots of district estimates
#'
#' Trace plots of the post-warmup draws of district support, one line per chain, for
#' visual convergence checks. Well-mixed chains overlap and look like noise around a
#' common level.
#'
#' @param object A fit from [ei_hmc()] with `ret_mcmc = TRUE`.
#' @param cand,race Optional subsets.
#' @return A `ggplot` object.
#' @examples
#' data(toy_rxc)
#' fit <- ei_hmc(toy_rxc$data, c("cand_a", "cand_b"), c("minority", "white"), "total",
#'   samples = 300, burnin = 300, n_chains = 2, seed = 1
#' )
#' plot_trace(fit, cand = "cand_a")
#' @export
plot_trace <- function(object, cand = NULL, race = NULL) {
  if (is.null(object$stat_objects)) stop("No stanfit stored: refit with ret_mcmc = TRUE.", call. = FALSE)
  arr <- rstan::extract(object$stat_objects, pars = "beta", permuted = FALSE)
  pn <- dimnames(arr)[[3]]
  ki <- as.integer(sub("beta\\[(\\d+),(\\d+)\\]", "\\1", pn))
  ci <- as.integer(sub("beta\\[(\\d+),(\\d+)\\]", "\\2", pn))
  lab <- paste(colnames(object$inputs$y)[ci], object$inputs$race_cols[ki], sep = " | ")
  keep <- rep(TRUE, length(pn))
  if (!is.null(cand)) keep <- keep & colnames(object$inputs$y)[ci] %in% cand
  if (!is.null(race)) keep <- keep & object$inputs$race_cols[ki] %in% race
  d <- do.call(rbind, lapply(which(keep), function(p) {
    data.frame(
      iteration = rep(seq_len(dim(arr)[1]), dim(arr)[2]), chain = factor(rep(seq_len(dim(arr)[2]), each = dim(arr)[1])),
      value = as.vector(arr[, , p]), parameter = lab[p]
    )
  }))
  ggplot2::ggplot(d, ggplot2::aes(x = iteration, y = value, colour = chain)) +
    ggplot2::geom_line(linewidth = 0.3, alpha = 0.8) +
    ggplot2::facet_wrap(~parameter, scales = "free_y") +
    ggplot2::scale_colour_manual(values = .ei_palette) +
    ggplot2::labs(x = "Post-warmup iteration", y = "District support", colour = "Chain", title = "Trace plots") +
    ei_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92"))
}

#' @noRd
ei_bounds_from_inputs <- function(object) {
  N <- object$inputs$N
  cc <- object$inputs$cand_cols
  Y <- object$inputs$y[, cc, drop = FALSE]
  tot <- rowSums(N)
  do.call(rbind, lapply(seq_len(ncol(N)), function(k) {
    do.call(rbind, lapply(seq_along(cc), function(c) {
      nk <- N[, k]
      data.frame(
        precinct = object$inputs$precinct_id, race = object$inputs$race_cols[k], cand = cc[c],
        lower = ifelse(nk > 0, pmax(0, (Y[, c] - (tot - nk)) / nk), NA),
        upper = ifelse(nk > 0, pmin(1, Y[, c] / nk), NA), stringsAsFactors = FALSE
      )
    }))
  }))
}

#' @rdname plot_estimates
#' @param x An `eiHMC` object.
#' @param type For `plot()`: `"estimates"` (default), `"precinct"`, `"gap"` or `"trace"`.
#' @param ... Passed to the underlying plotting function.
#' @export
plot.eiHMC <- function(x, type = c("estimates", "precinct", "gap", "trace"), ...) {
  type <- match.arg(type)
  p <- switch(type,
    estimates = plot_estimates(x, ...),
    precinct = plot_precinct(x, ...),
    gap = plot_gap(x, ...),
    trace = plot_trace(x, ...)
  )
  print(p)
  invisible(p)
}
