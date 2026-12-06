# eiHMC

<!-- badges: start -->
[![R-CMD-check](https://github.com/lorenc5/eiHMC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/lorenc5/eiHMC/actions/workflows/R-CMD-check.yaml)
[![style](https://github.com/lorenc5/eiHMC/actions/workflows/style.yaml/badge.svg)](https://github.com/lorenc5/eiHMC/actions/workflows/style.yaml)
<!-- badges: end -->

**Precinct-level Bayesian R x C ecological inference with Hamiltonian Monte Carlo**

Author: Loren Collingwood

`eiHMC` implements **RxC-HMC**, an R x C ecological inference model for racially
polarized voting (RPV) analysis. It keeps the R x C framework (all groups and
candidates in one model, bounded estimates that sum to 100%, precinct-level estimates
by group) but:

* pools racial groups toward each other and toward the jurisdiction's observed level
  of support, instead of toward an equal split across candidates (the `eiPack`
  default that understates minority cohesion in small or racially similar
  jurisdictions); and
* integrates out the unobserved cell counts and samples with Stan's Hamiltonian
  Monte Carlo, so a standard run converges and reports when it has not.

In simulations based on Collingwood, Oskooii and Barreto's design, RxC-HMC raised the
share of contests in which R x C correctly identified RPV from 64% to 91% and had the
lowest error of any method compared (Goodman, iterative EI, `eiPack` R x C).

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
  race_cols = c("black", "latino", "other", "white"),
  totals_col = "total", seed = 2017)

fit                                  # district estimates (eiCompare layout)
ei_hmc_diag(fit)                     # convergence checks with advice
rpv_gap(fit, group = "black")        # Black - white gap, interval, P(gap > 0)
precinct_estimates(fit, race = "black", cand = "goodwin")
plot_precinct(fit, race = "black", cand = "goodwin")
hmc_rpvDF(fit, contest = "Seat 2")   # for eiExpand::rpv_plot()
```

## Functions

| Task | Functions |
|---|---|
| Estimation | `ei_hmc()` (`model = "precinct"` or `"fast"`) |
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
