# Loren Collingwood -- example data for eiHMC
# ramapo2017: copied from the eiNominate package (East Ramapo CSD 2017 returns with BISG voter composition).
# corona2014: copied from the eiCompare package (`corona`), with short column names.
# toy_rxc: simulated with sim_rxc(); 15 precincts, low minority heterogeneity, polarized two-candidate contest.
setwd("~/Dropbox/eiHMC")
load("../eiNominate/data/ramapo2017.rda")
# three groups: Black, white, and all other voters (Latino voters combined with the other category)
ramapo2017$other <- ramapo2017$other + ramapo2017$latino
ramapo2017$latino <- NULL
source("R/tools.R")
toy_rxc <- sim_rxc(n_precincts = 15, heterogeneity = "low", seed = 2024)
save(ramapo2017, file = "data/ramapo2017.rda", compress = "xz")
save(toy_rxc, file = "data/toy_rxc.rda", compress = "xz")
data(corona, package = "eiCompare")
corona2014 <- with(corona, data.frame(
  precinct = precinct, total = totvote, hispanic = pct_hisp, asian = pct_asian, white = pct_white,
  husted = pct_husted, spiegel = pct_spiegel, ruth = pct_ruth, button = pct_button,
  montanez = pct_montanez, fox = pct_fox
))
save(corona2014, file = "data/corona2014.rda", compress = "xz")
