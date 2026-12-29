# eiHMC

<!-- badges: start -->
[![R-CMD-check](https://github.com/lorenc5/eiHMC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/lorenc5/eiHMC/actions/workflows/R-CMD-check.yaml)
[![style](https://github.com/lorenc5/eiHMC/actions/workflows/style.yaml/badge.svg)](https://github.com/lorenc5/eiHMC/actions/workflows/style.yaml)
<!-- badges: end -->

**Precinct-level Bayesian R x C ecological inference with Hamiltonian Monte Carlo**

Author: Loren Collingwood

`eiHMC` implements **RxC-HMC**, precinct-level R x C ecological inference for racially
polarized voting (RPV) analysis, fit by Hamiltonian Monte Carlo in Stan. It keeps the
R x C framework (all groups and candidates in one model, bounded estimates that sum to
100%, precinct-level estimates by group) but:

* replaces `eiPack`'s default prior, which pulls every group's support toward an equal
  split across candidates and so understates minority cohesion in small or racially
  similar jurisdictions, with a uniform prior on each group's average support; and
* samples with Stan's Hamiltonian Monte Carlo, so a standard run converges and reports
  when it has not.

`model = "dirichlet"` (default) approximates the multinomial-Dirichlet model, with the uniform
prior on each group's average support and a logistic-normal approximation to the Dirichlet
for precinct-level support; `model = "bounded"` fits the same hierarchy with exact precinct
Dirichlets by imputing each precinct's group-by-candidate vote counts, so every draw satisfies
the deterministic bounds.

Both models accept one precinct-level covariate, `ei_hmc(..., covariate = ~ x)`, as
`eiPack::ei.MD.bayes()` does. Compare the fit with and without it; see `?ei_hmc` for how the
covariate enters and for its limits when it is correlated with a group's share of the precinct.

## Installation

```r
# install.packages("devtools")
devtools::install_github("lorenc5/eiHMC", build_vignettes = TRUE)
```

The Stan models are compiled when the package is installed, which takes a few minutes.

## Example

```r
library(eiHMC)
data(ramapo2017)
seat2 <- subset(ramapo2017, seat == 2)

fit <- ei_hmc(seat2,
  cand_cols = c("goodwin", "grossman"),
  race_cols = c("black", "other", "white"),
  totals_col = "total", seed = 2017)

fit                                  # district estimates (eiCompare layout)
ei_hmc_diag(fit)                     # convergence checks with advice
rpv_gap(fit, group = "black")        # Black - white gap, interval, P(gap > 0)
precinct_estimates(fit, race = "black", cand = "goodwin")
plot_precinct(fit, race = "black", cand = "goodwin")
hmc_rpvDF(fit, contest = "Seat 2")   # for eiExpand::rpv_plot()
```

## Plotting with eiExpand and eiCompare

`hmc_rpvDF()` turns a fit (or a named list of fits from `ei_hmc()`,
`eiCompare::ei_iter()` and `eiCompare::ei_rxc()`) into the rpvDF layout used by
`eiExpand::rpv_plot()` and `eiCompare::rpv_coef_plot()`.

```r
labs_cand <- c(goodwin = "Goodwin", grossman = "Grossman")
labs_race <- c(black = "Black", other = "Other", white = "White")

# one fit -> eiExpand plot
rpv <- hmc_rpvDF(fit, contest = "School Board Seat 2", year = 2017,
  candidates = labs_cand, race_labels = labs_race)
eiExpand::rpv_plot(rpv[rpv$Voter_Race %in% c("Black", "White"), ], includeErrorBand = TRUE)

# compare methods side by side (eiPack needs shares that sum exactly to 1)
library(eiCompare)
cc <- c("goodwin", "grossman"); rc <- c("black", "other", "white")
s2 <- seat2
s2[, cc] <- s2[, cc] / rowSums(s2[, cc])
s2[, rc] <- s2[, rc] / rowSums(s2[, rc])
fits <- list(
  `EI iterative` = ei_iter(s2, cc, c("black", "white"), "total"),
  `RxC (eiPack)` = ei_rxc(s2, cc, rc, "total", seed = 2017),
  `RxC-HMC`      = ei_hmc(s2, cc, rc, "total", seed = 2017)
)
ei_compare_table(fits)
rpv_m <- hmc_rpvDF(fits, contest = "School Board Seat 2", year = 2017,
  candidates = labs_cand, race_labels = labs_race)
eiExpand::rpv_plot(rpv_m[rpv_m$Voter_Race %in% c("Black", "White"), ],
  panelBy = "Model", includeErrorBand = TRUE)

# coefficient plot across contests: one candidate per contest, set via `party =`
rpv_p <- hmc_rpvDF(fit, contest = "Seat 2", year = 2017, race_labels = labs_race,
  candidates = labs_cand,
  party = c(goodwin = "Black-preferred", grossman = "White-preferred"))
eiCompare::rpv_coef_plot(rpv_p[rpv_p$Party == "Black-preferred", ])
```

The vignette (`vignette("eiHMC")`) runs these with all three 2017 East Ramapo seats.

## Functions

| Task | Functions |
|---|---|
| Estimation | `ei_hmc()` (`model = "dirichlet"` or `"bounded"`) |
| Diagnostics | `ei_hmc_diag()`, `check_convergence()`, `stan_diagnostics()`, `plot_trace()` |
| Precinct estimates and draws | `precinct_estimates()`, `district_draws()` |
| Polarization | `rpv_gap()`, `plot_gap()` |
| Model-free checks | `ei_bounds()`, `ei_homogeneous()` |
| Robustness | `prior_sensitivity()`, `lump_candidates()` |
| Data | `check_ei_data()` (stops on negative or missing values and group shares not summing to 1; warns on candidate shortfalls), `stdize_shares()`, `sim_rxc()`, `ramapo2017`, `toy_rxc` |
| Plots | `plot_estimates()`, `plot_precinct()`, `plot_gap()`, `plot_trace()`, `plot()` |
| eiCompare / eiExpand | `hmc_rpvDF()`, `rpvDF_build()`, `ei_compare_table()` |

## Related packages

* [`eiCompare`](https://github.com/RPVote/eiCompare): iterative EI, R x C (`eiPack`), Goodman, and comparison tools.
* `eiExpand`: RPV plots (`rpv_plot()`) and performance analysis.
* `eiNominate`: petition-augmented EI; uses `eiHMC`'s diagnostics, gap tests, plots and rpvDF tools.
