# Loren Collingwood -- tests for eiHMC
data(toy_rxc)
d <- toy_rxc$data
cc <- c("cand_a", "cand_b")
rc <- c("minority", "white")

fit <- suppressWarnings(ei_hmc(d, cc, rc, "total", samples = 300, burnin = 300, n_chains = 2, seed = 11))

test_that("ei_hmc returns an eiCompare-style object", {
  expect_s3_class(fit, c("eiHMC", "eiCompare"))
  expect_named(fit$estimates, c("cand", "race", "mean", "sd", "ci_lower", "ci_upper"))
  expect_equal(nrow(fit$estimates), 4)
  expect_true(all(fit$estimates$mean >= 0 & fit$estimates$mean <= 1))
  sums <- tapply(fit$estimates$mean, fit$estimates$race, sum)
  expect_true(all(abs(sums - 1) < 1e-6))
  expect_equal(ncol(fit$district_samples), 4)
})

test_that("estimates recover the simulated truth and the polarization", {
  e <- fit$estimates
  m <- e$mean[e$cand == "cand_a" & e$race == "minority"]
  w <- e$mean[e$cand == "cand_a" & e$race == "white"]
  expect_gt(m, 0.5)
  expect_lt(w, 0.5)
  g <- rpv_gap(fit)
  expect_type(g$polarized, "logical")
  expect_gt(g$prob_positive[g$cand == "cand_a"], 0.8)
})

test_that("diagnostics and precinct estimates work", {
  dg <- ei_hmc_diag(fit)
  expect_s3_class(dg, "ei_hmc_diag")
  expect_true(all(c("R-hat", "Divergent transitions") %in% dg$checks$check))
  pe <- precinct_estimates(fit, cand = "cand_a")
  expect_equal(nrow(pe), nrow(d) * 2)
  expect_true(all(pe$ci_lower <= pe$mean & pe$mean <= pe$ci_upper))
  w <- precinct_estimates(fit, wide = TRUE)
  expect_equal(nrow(w), nrow(d))
  expect_type(check_convergence(fit), "logical")
})

test_that("logistic model fits; 'precinct' is an alias; no precinct draws on request", {
  expect_message(
    f <- suppressWarnings(ei_hmc(d, cc, rc, "total", model = "precinct", samples = 300, burnin = 300, n_chains = 2, seed = 3, precinct = FALSE)),
    "logistic"
  )
  expect_equal(f$type, "RxC-HMC (logistic)")
  expect_null(f$precinct_samples)
  expect_error(precinct_estimates(f), "No precinct draws")
})

test_that("residual choice is added when shares sum below one", {
  d2 <- d
  d2$cand_a <- d2$cand_a * 0.9
  f <- suppressWarnings(ei_hmc(d2, cc, rc, "total", samples = 200, burnin = 200, n_chains = 2, seed = 4, precinct = FALSE))
  expect_true("other_choice" %in% colnames(f$inputs$y))
  expect_false("other_choice" %in% f$estimates$cand)
})

test_that("bounds, homogeneous precincts, lumping and interop helpers work", {
  b <- ei_bounds(d, cc, rc, "total")
  expect_true(all(b$district$lower <= b$district$upper))
  rpv <- hmc_rpvDF(fit, contest = "Toy")
  expect_true(all(c("Model", "Voter_Race", "Estimate", "Lower_Bound", "Upper_Bound") %in% names(rpv)))
  expect_equal(max(rpv$Estimate) > 1, TRUE)
  tab <- ei_compare_table(list(A = fit, B = fit))
  expect_true(all(c("A", "B") %in% names(tab)))
  dd <- data.frame(a = c(.5, .6), b = c(.3, .25), c = c(.12, .1), e = c(.08, .05), total = c(500, 400))
  l <- lump_candidates(dd, c("a", "b", "c", "e"), "total", threshold = 0.12)
  expect_equal(l$lumped, c("c", "e"))
  s <- stdize_shares(data.frame(a = c(3, 2), b = c(1, 2), x = c(2, 2), y = c(2, 2)), c("a", "b"), c("x", "y"))
  expect_equal(s$a, c(.75, .5))
})

test_that("input checks catch bad data", {
  expect_error(ei_hmc(d, "nope", rc, "total"), "not found")
  bad <- d
  bad$cand_a <- bad$cand_a * 100
  expect_error(ei_hmc(bad, cc, rc, "total"), "proportions")
})

test_that("plots return ggplot objects", {
  expect_s3_class(plot_estimates(fit), "ggplot")
  expect_s3_class(plot_precinct(fit, "minority", "cand_a"), "ggplot")
  expect_s3_class(plot_gap(fit), "ggplot")
  expect_s3_class(plot_trace(fit, cand = "cand_a"), "ggplot")
})

test_that("simulator returns consistent data", {
  s <- sim_rxc(n_precincts = 10, seed = 1)
  expect_equal(nrow(s$data), 10)
  expect_true(all(abs(rowSums(s$data[, c("cand_a", "cand_b")]) - 1) < 1e-8))
  s3 <- sim_rxc(10, truth = rbind(b = c(x = .6, y = .3, z = .1), l = c(.5, .3, .2), w = c(.2, .6, .2)), seed = 2)
  expect_equal(dim(s3$truth), c(3, 3))
})

test_that("check_ei_data stops on negative, missing and count values", {
  bad <- d
  bad$minority[3] <- -0.02
  expect_error(check_ei_data(bad, cc, rc, "total"), "Negative values")
  expect_error(check_ei_data(bad, cc, rc, "total"), "CVAP")
  expect_error(ei_hmc(bad, cc, rc, "total"), "Negative values")
  bad2 <- d
  bad2$total[2] <- -5
  expect_error(check_ei_data(bad2, cc, rc, "total"), "`total`")
  bad3 <- d
  bad3$cand_a[1] <- NA
  expect_error(check_ei_data(bad3, cc, rc, "total"), "Missing values")
  bad4 <- d
  bad4$white <- bad4$white * 500
  expect_error(check_ei_data(bad4, cc, rc, "total"), "stdize_shares")
  bad5 <- d
  bad5$cand_a <- bad5$cand_a + 0.3
  expect_error(check_ei_data(bad5, cc, rc, "total"), "vote-for-N")
  expect_silent(check_ei_data(bad5, cc, rc, "total", single_vote = FALSE))
})

test_that("group shares off stop (or rescale on request); candidate shortfalls warn", {
  expect_silent(check_ei_data(d, cc, rc, "total"))
  r1 <- d
  r1$minority <- r1$minority * 0.9
  expect_error(check_ei_data(r1, cc, rc, "total"), "do not sum to 1")
  expect_error(check_ei_data(r1, cc, rc, "total"), "rescale = TRUE")
  expect_error(ei_hmc(r1, cc, rc, "total"), "do not sum to 1")
  expect_warning(check_ei_data(r1, cc, rc, "total", rescale = TRUE), "Rescaled")
  c1 <- d
  c1$cand_a <- c1$cand_a * 0.9
  expect_warning(check_ei_data(c1, cc, rc, "total"), "other_choice")
  z <- d
  z$total[1] <- 0
  expect_warning(check_ei_data(z, cc, rc, "total"), "zero voters")
  rep <- suppressWarnings(check_ei_data(r1, cc, rc, "total", rescale = TRUE))
  expect_false(rep$ok)
  expect_length(rep$warnings, 1)
})

test_that("logistic-model estimates do not depend on the order of the candidates", {
  tr <- rbind(minority = c(a = .60, b = .25, c = .15), white = c(a = .20, b = .45, c = .35))
  s3 <- sim_rxc(n_precincts = 15, truth = tr, heterogeneity = "low", seed = 11)$data
  fa <- suppressWarnings(ei_hmc(s3, c("a", "b", "c"), rc, "total", model = "logistic", seed = 1, n_chains = 2, samples = 1500, precinct = FALSE))
  fb <- suppressWarnings(ei_hmc(s3, c("c", "a", "b"), rc, "total", model = "logistic", seed = 1, n_chains = 2, samples = 1500, precinct = FALSE))
  ea <- fa$estimates[order(fa$estimates$race, fa$estimates$cand), "mean"]
  eb <- fb$estimates[order(fb$estimates$race, fb$estimates$cand), "mean"]
  expect_lt(max(abs(ea - eb)), 0.02)
})

test_that("the default is the Dirichlet model and it supports the downstream tools", {
  fd <- fit
  expect_equal(fd$type, "RxC-HMC (Dirichlet)")
  expect_true(all(c("phi_conc", "kappa_shape", "kappa_rate", "alpha_floor") %in% names(fd$inputs$priors)))
  sums <- tapply(fd$estimates$mean, fd$estimates$race, sum)
  expect_true(all(abs(sums - 1) < 1e-6))
  e <- fd$estimates
  expect_gt(e$mean[e$cand == "cand_a" & e$race == "minority"], 0.5)
  expect_equal(nrow(precinct_estimates(fd, cand = "cand_a")), nrow(d) * 2)
  expect_s3_class(ei_hmc_diag(fd), "ei_hmc_diag")
  expect_type(rpv_gap(fd)$polarized, "logical")
})

test_that("sim_rxc max_share sets the most-minority precinct", {
  s <- sim_rxc(n_precincts = 25, max_share = 0.45, profile = "spread", seed = 3)
  expect_equal(max(s$data$minority), 0.45, tolerance = 0.01)
  expect_equal(rowSums(s$data[, c("minority", "white")]), rep(1, 25))
  o <- sim_rxc(n_precincts = 25, max_share = 0.55, profile = "outlier", seed = 3)
  sh <- sort(o$data$minority, decreasing = TRUE)
  expect_equal(sh[1], 0.55, tolerance = 0.01)
  expect_lte(sh[2], 0.55 / 2 + 0.01)
  expect_error(
    sim_rxc(10, truth = rbind(a = c(.5, .5), b = c(.5, .5), c = c(.5, .5), d = c(.5, .5)), max_share = .4),
    "two or three groups"
  )
})

test_that("sim_rxc max_share works with three groups", {
  th <- rbind(m = c(a = .65, b = .20, c = .15), m2 = c(.335, .41, .255), w = c(.20, .50, .30))
  s <- sim_rxc(n_precincts = 25, truth = th, max_share = 0.45, seed = 4)
  expect_equal(max(s$data$m), 0.45, tolerance = 0.01)
  expect_true(all(s$data$m2 >= 0 & s$data$m2 <= 0.30 + 0.01))
  expect_true(all(s$data$m + s$data$m2 <= 0.95 + 0.01))
  expect_equal(rowSums(s$data[, c("m", "m2", "w")]), rep(1, 25))
  expect_equal(dim(s$truth), c(3, 3))
  expect_equal(unname(rowSums(s$truth)), rep(1, 3))
  # two-group draws are unchanged by the three-group option
  expect_identical(sim_rxc(12, max_share = .35, seed = 9), sim_rxc(12, max_share = .35, seed = 9, second_share = c(0, .5)))
})

test_that("corona2014 is a valid six-candidate, three-group data set", {
  data(corona2014, package = "eiHMC")
  expect_equal(dim(corona2014), c(46L, 11L))
  expect_equal(unname(rowSums(corona2014[c("hispanic", "asian", "white")])), rep(1, 46), tolerance = 1e-6)
  cands <- c("husted", "spiegel", "ruth", "button", "montanez", "fox")
  expect_equal(unname(rowSums(corona2014[cands])), rep(1, 46), tolerance = 1e-6)
  share <- colSums(corona2014[cands] * corona2014$total) / sum(corona2014$total)
  expect_true(all(share > 0.10))
})

test_that("bounded model keeps every draw within the bounds and works with the downstream tools", {
  fc <- suppressWarnings(ei_hmc(d, cc, rc, "total",
    model = "bounded", samples = 300, burnin = 300,
    n_chains = 2, thin = 5, seed = 12
  ))
  expect_equal(fc$type, "RxC (Dirichlet, bounded)")
  expect_equal(fc$model, "bounded")
  expect_equal(fc$inputs$thin, 5)
  expect_named(fc$inputs$priors, c("phi_conc", "kappa_shape", "kappa_rate"))
  sums <- tapply(fc$estimates$mean, fc$estimates$race, sum)
  expect_true(all(abs(sums - 1) < 1e-6))
  e <- fc$estimates
  expect_gt(e$mean[e$cand == "cand_a" & e$race == "minority"], 0.5)
  expect_lt(e$mean[e$cand == "cand_a" & e$race == "white"], 0.5)
  # district support comes from imputed counts that match each precinct's totals, so every
  # draw lies within the district-level bounds
  b <- ei_bounds(d, cc, rc, "total")$district
  ds <- fc$district_samples
  for (i in seq_len(nrow(b))) {
    x <- ds[[paste(b$cand[i], b$race[i], sep = "_")]]
    expect_true(all(x >= b$lower[i] - 1e-3 & x <= b$upper[i] + 1e-3)) # allow for rounding to counts
  }
  expect_equal(dim(fc$precinct_samples), c(600, nrow(d), 2, 2))
  expect_equal(nrow(precinct_estimates(fc, cand = "cand_a")), nrow(d) * 2)
  dg <- ei_hmc_diag(fc)
  expect_equal(nrow(dg$parameters), 4)
  expect_s3_class(plot_trace(fc, cand = "cand_a"), "ggplot")
  expect_type(rpv_gap(fc)$polarized, "logical")
  # same seed, same draws, with or without precinct draws; global RNG left alone
  set.seed(5)
  r0 <- runif(1)
  set.seed(5)
  fc2 <- suppressWarnings(ei_hmc(d, cc, rc, "total",
    model = "bounded", samples = 300, burnin = 300,
    n_chains = 2, thin = 5, seed = 12, precinct = FALSE
  ))
  expect_identical(runif(1), r0)
  expect_equal(fc2$estimates, fc$estimates)
  expect_null(fc2$precinct_samples)
  # "counts", the name in eiHMC 0.3.0, is an alias for "bounded"
  fc3 <- suppressWarnings(ei_hmc(d, cc, rc, "total",
    model = "counts", samples = 300, burnin = 300,
    n_chains = 2, thin = 5, seed = 12, precinct = FALSE
  ))
  expect_equal(fc3$model, "bounded")
  expect_equal(fc3$estimates, fc2$estimates)
})

test_that("samples counts kept draws per chain for every model", {
  for (m in c("dirichlet", "logistic")) {
    f <- suppressWarnings(ei_hmc(d, cc, rc, "total",
      model = m, samples = 150, burnin = 300,
      n_chains = 2, thin = 2, seed = 13, precinct = FALSE
    ))
    expect_equal(nrow(f$district_samples), 300)
    expect_equal(f$inputs$thin, 2L)
  }
  expect_error(ei_hmc(d, cc, rc, "total", thin = 0), "positive integer")
  expect_error(ei_hmc(d, cc, rc, "total", thin = 1.5), "positive integer")
})

# support that varies with x: group slopes 1 and -1 per standard deviation, reference cand_b
sim_cov <- function(slope, seed = 21, J = 40) {
  set.seed(seed)
  x <- rnorm(J)
  z <- (x - mean(x)) / sd(x)
  tot <- round(runif(J, 400, 900))
  m <- round(tot * runif(J, 0.05, 0.95))
  pm <- plogis(1 + slope[1] * z)
  pw <- plogis(-1 + slope[2] * z)
  va <- rbinom(J, m, pm) + rbinom(J, tot - m, pw)
  data.frame(cand_a = va / tot, cand_b = 1 - va / tot, minority = m / tot, white = 1 - m / tot, total = tot, x = 100 + 20 * x)
}

test_that("covariate fits recover the slopes and work with the downstream tools", {
  dc <- sim_cov(c(1, -1))
  for (m in c("dirichlet", "bounded")) {
    f <- suppressWarnings(ei_hmc(dc, cc, rc, "total",
      model = m, covariate = ~x, samples = 300, burnin = 300,
      n_chains = 2, thin = if (m == "bounded") 5 else 1, seed = 22
    ))
    expect_match(f$type, "covariate")
    sl <- f$covariate$slopes
    expect_named(sl, c("cand", "race", "reference", "mean", "sd", "ci_lower", "ci_upper", "prob_positive"))
    expect_equal(sl$reference, c("cand_b", "cand_b"))
    expect_gt(sl$ci_lower[sl$race == "minority"], 0)
    expect_lt(sl$ci_upper[sl$race == "white"], 0)
    expect_named(f$covariate$slope_samples, c("cand_a_minority", "cand_a_white"))
    expect_equal(nrow(f$covariate$slope_samples), nrow(f$district_samples))
    expect_equal(f$covariate$scale, sd(dc$x))
    expect_equal(f$inputs$priors[["delta_sd"]], 1)
    sums <- tapply(f$estimates$mean, f$estimates$race, sum)
    expect_true(all(abs(sums - 1) < 1e-6))
    expect_equal(nrow(precinct_estimates(f, cand = "cand_a")), nrow(dc) * 2)
    expect_s3_class(ei_hmc_diag(f), "ei_hmc_diag")
    expect_type(rpv_gap(f)$polarized, "logical")
    expect_s3_class(plot_trace(f, cand = "cand_a"), "ggplot")
    expect_output(print(f), "Covariate: x")
    expect_output(summary(f), "Slopes")
    expect_true("Estimate" %in% names(hmc_rpvDF(f)))
  }
  # a column name gives the same fit as the formula; the unit of the covariate does not matter
  f2 <- suppressWarnings(ei_hmc(transform(dc, x = x / 1000), cc, rc, "total",
    model = "bounded", covariate = "x",
    samples = 300, burnin = 300, n_chains = 2, thin = 5, seed = 22, precinct = FALSE
  ))
  expect_equal(f2$estimates, f$estimates, tolerance = 1e-3)
  ps <- suppressWarnings(prior_sensitivity(f, dc,
    grid = data.frame(delta_sd = c(0.5, 2)), samples = 50,
    burnin = 50, n_chains = 2, seed = 1
  ))
  expect_equal(unique(ps$delta_sd), c(0.5, 2))
})

test_that("a tight slope prior at zero gives the model without a covariate", {
  dc <- sim_cov(c(0, 0), seed = 23)
  a <- list(dc, cc, rc, "total", model = "bounded", samples = 1000, burnin = 200, n_chains = 2, thin = 10, seed = 24, precinct = FALSE)
  f0 <- suppressWarnings(do.call(ei_hmc, a))
  f1 <- suppressWarnings(do.call(ei_hmc, c(a, list(covariate = ~x, delta_sd = 1e-3))))
  expect_lt(max(abs(f0$estimates$mean - f1$estimates$mean)), 0.01)
  expect_null(f0$covariate)
  expect_false("delta_sd" %in% names(f0$inputs$priors))
})

test_that("a covariate close to a group's share gives a warning", {
  dc <- sim_cov(c(0, 0))
  w <- capture_warnings(ei_hmc(dc, cc, rc, "total",
    covariate = ~minority, model = "bounded",
    samples = 50, burnin = 20, thin = 2, n_chains = 2, seed = 1, precinct = FALSE
  ))
  expect_true(any(grepl("strongly correlated", w)))
})

test_that("covariate input is checked", {
  dc <- sim_cov(c(0, 0))
  dc$g <- "a"
  dc$const <- 3
  dc$miss <- replace(dc$x, 2, NA)
  fc <- function(cv, ...) ei_hmc(dc, cc, rc, "total", covariate = cv, ...)
  expect_error(fc(~nope), "not found")
  expect_error(fc("nope"), "not found")
  expect_error(fc(~g), "numeric")
  expect_error(fc(~miss), "missing or infinite")
  expect_error(fc(~const), "does not vary")
  expect_error(fc(~ x + minority), "one term")
  expect_error(fc(~1), "one term")
  expect_error(fc(c("x", "minority")), "one covariate")
  expect_error(fc(cand_a ~ x), "one-sided")
  expect_error(fc(3), "one-sided formula")
  expect_error(fc(~x, model = "logistic"), "not available")
  expect_error(fc(~x, delta_sd = 0), "delta_sd")
})
