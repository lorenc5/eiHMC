#' East Ramapo school board election, 2017
#'
#' Precinct-level returns for the three seats on the 2017 East Ramapo Central
#' School District (New York) board election, with the racial composition of each
#' precinct's actual voters, estimated with Bayesian Improved Surname Geocoding
#' (BISG; `wru`, block level) on the 2017 voter file. East Ramapo has only 10 polling
#' precincts, the setting in which precinct-based ecological inference struggles.
#' Rows are precinct-by-seat; candidate columns are `NA` for seats in which the
#' candidate did not run. (The same data ship with the `eiNominate` package; here
#' Latino voters are combined with other voters.)
#'
#' @format A data.frame with 30 rows and 13 columns:
#' \describe{
#'   \item{seat}{Board seat (1, 2, 3).}
#'   \item{precinct, name}{Precinct number and name.}
#'   \item{total}{Ballots cast in the seat's contest.}
#'   \item{white, black, other}{Group shares of the precinct's voters (BISG). `other`
#'     combines Latino, Asian and all other voters.}
#'   \item{manigo, berkowitz}{Seat 1 vote shares.}
#'   \item{goodwin, grossman}{Seat 2 vote shares.}
#'   \item{freilich, dosreis}{Seat 3 vote shares.}
#' }
#' @source East Ramapo CSD election returns; 2017 voter file with BISG race estimates.
#' @examples
#' data(ramapo2017)
#' subset(ramapo2017, seat == 2)
"ramapo2017"

#' Simulated example election
#'
#' A simulated 15-precinct, two-group, two-candidate contest with low minority
#' heterogeneity (no precinct is majority minority), generated with
#' `sim_rxc(n_precincts = 15, heterogeneity = "low", seed = 2024)`. Minority voters
#' strongly prefer `cand_a`, white voters `cand_b`.
#'
#' @format A list with
#' \describe{
#'   \item{data}{data.frame with `precinct`, `total`, `cand_a`, `cand_b` (vote
#'     shares), `minority`, `white` (group shares).}
#'   \item{truth}{realized group support (groups by candidates).}
#'   \item{theta}{generating support.}
#' }
#' @examples
#' data(toy_rxc)
#' toy_rxc$truth
"toy_rxc"
