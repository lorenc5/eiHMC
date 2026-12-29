#' Fit the bounded model (model = "bounded") by Gibbs and slice sampling
#'
#' Runs `n_chains` chains of the C++ sampler in `src/counts_gibbs.cpp`. Each chain keeps
#' `samples` draws, taken every `thin` iterations after `burnin * thin` warmup iterations.
#' The global random number state is left unchanged.
#' With a scaled covariate `x` (precincts x groups) it runs the covariate version of the sampler.
#' @return A list with `beta` (draws x K x C, chains stacked), `b` (draws x J x K x C or
#'   `NULL`), `delta` (slopes, draws x K x (C - 1), or `NULL`) and `arr` (kept iterations x chains x parameters, for diagnostics).
#' @noRd
fit_counts <- function(inp, phi_conc, kappa_shape, kappa_rate, samples, burnin, thin,
                       n_chains, seed, cores, precinct, x = NULL, delta_sd = NULL) {
  N <- inp$N
  Y <- inp$y
  storage.mode(N) <- "integer"
  storage.mode(Y) <- "integer"
  if (any(rowSums(N) != rowSums(Y))) stop("Group and candidate totals differ in some precinct.", call. = FALSE)
  J <- nrow(N)
  K <- ncol(N)
  C <- ncol(Y)
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  })
  run_chain <- function(i) {
    set.seed((seed + i - 1) %% .Machine$integer.max, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    kap <- stats::rgamma(K, kappa_shape, kappa_rate)
    phi <- matrix(stats::rgamma(K * C, 1), K)
    phi <- phi / rowSums(phi)
    if (!is.null(x)) {
      return(counts_gibbs_cov_cpp(
        N, Y, x, as.integer((burnin + samples) * thin), as.integer(burnin * thin), as.integer(thin),
        phi_conc, kappa_shape, kappa_rate, delta_sd, as.numeric(t(log(kap * phi))),
        stats::rnorm(K * (C - 1), 0, delta_sd / 2), precinct
      ))
    }
    counts_gibbs_cpp(
      N, Y, as.integer((burnin + samples) * thin), as.integer(burnin * thin), as.integer(thin),
      phi_conc, kappa_shape, kappa_rate, as.numeric(t(log(kap * phi))), precinct
    )
  }
  ch <- if (cores > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(n_chains), run_chain, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(n_chains), run_chain)
  }
  bad <- vapply(ch, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) stop("A chain of the bounded model's sampler failed: ", as.character(ch[[which(bad)[1]]]), call. = FALSE)
  S <- nrow(ch[[1]]$beta)
  bn <- paste0("beta[", rep(seq_len(K), each = C), ",", rep(seq_len(C), K), "]")
  pn <- paste0("phi[", rep(seq_len(K), each = C), ",", rep(seq_len(C), K), "]")
  kn <- paste0("kappa[", seq_len(K), "]")
  dn <- if (!is.null(x)) paste0("delta[", rep(seq_len(K), each = C - 1), ",", rep(seq_len(C - 1), K), "]")
  arr <- array(NA_real_, c(S, n_chains, length(bn) + length(pn) + K + length(dn)),
    dimnames = list(
      iterations = NULL, chains = paste0("chain:", seq_len(n_chains)),
      parameters = c(bn, pn, kn, dn)
    )
  )
  for (i in seq_len(n_chains)) {
    a <- exp(ch[[i]]$lalpha)
    kap <- vapply(seq_len(K), function(k) rowSums(a[, (k - 1) * C + seq_len(C), drop = FALSE]), numeric(S))
    kap <- matrix(kap, nrow = S)
    arr[, i, ] <- cbind(ch[[i]]$beta, a / kap[, rep(seq_len(K), each = C)], kap, ch[[i]]$delta)
  }
  bmat <- do.call(rbind, lapply(ch, `[[`, "beta"))
  beta <- array(NA_real_, c(nrow(bmat), K, C))
  for (k in seq_len(K)) beta[, k, ] <- bmat[, (k - 1) * C + seq_len(C)]
  b <- NULL
  if (precinct) {
    b <- do.call(abind_draws, lapply(ch, function(x) aperm(array(x$b, c(C, K, J, S)), c(4, 3, 2, 1))))
  }
  delta <- NULL
  if (!is.null(x)) {
    dmat <- do.call(rbind, lapply(ch, `[[`, "delta"))
    delta <- array(NA_real_, c(nrow(dmat), K, C - 1))
    for (k in seq_len(K)) delta[, k, ] <- dmat[, (k - 1) * (C - 1) + seq_len(C - 1)]
  }
  list(beta = beta, b = b, arr = arr, delta = delta)
}

#' Stack draws x J x K x C arrays along the draw dimension
#' @noRd
abind_draws <- function(...) {
  xs <- list(...)
  d <- dim(xs[[1]])
  out <- array(NA_real_, c(sum(vapply(xs, function(x) dim(x)[1], numeric(1))), d[-1]))
  at <- 0
  for (x in xs) {
    n <- dim(x)[1]
    out[at + seq_len(n), , , ] <- x
    at <- at + n
  }
  out
}

#' Convergence summaries for the bounded model's sampler, in the format of stan_diagnostics()
#' @noRd
counts_diagnostics <- function(arr, secs = NA_real_) {
  m <- function(f) apply(arr, 3, f)
  data.frame(
    max_rhat = max(m(rstan::Rhat), na.rm = TRUE),
    min_ess_bulk = min(m(rstan::ess_bulk), na.rm = TRUE),
    min_ess_tail = min(m(rstan::ess_tail), na.rm = TRUE),
    divergences = 0,
    max_treedepth_hits = 0,
    min_ebfmi = NA_real_,
    seconds = secs
  )
}

#' District-support draws as iterations x chains x parameters, for either fit type
#' @noRd
beta_array <- function(object) {
  so <- object$stat_objects
  if (inherits(so, "stanfit")) {
    rstan::extract(so, pars = "beta", permuted = FALSE)
  } else {
    so[, , grep("^beta\\[", dimnames(so)[[3]]), drop = FALSE]
  }
}
