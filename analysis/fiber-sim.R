# fiber-sim.R
# Author: Gina Cuomo-Dannenburg
# Date: 2026-12-04
# Purpose: Implementing the outputs of the systematic review and logistic regression into the fiber modelling for epidemic trajectory impact
# Input: Parameter estimates from previous analysis
# Output: Simulations estimating the impact of the different contact tracing prioritisation strategies

library(tidyverse)
library(ggplot2)
require(remotes)

# install the package developed by Charlie's team
remotes::install_github("petal-code/fiberplus")

library(fiber)

out <- branching_process_main(
  # Transmission: average contacts per case and per-contact transmission risk
  mn_contacts_genPop = 15,
  overdisp_contacts_genPop = 2,
  baseline_risk_genPop = 0.10,
  Tg_shape_genPop = 2,
  Tg_rate_genPop = 0.2,
  
  # Natural history distributions: replace with your chosen assumptions
  incubation_period = function(n) rgamma(n, shape = 8, rate = 8 / 8.5),
  onset_to_hospitalisation = function(n) rgamma(n, shape = 2, rate = 2 / 5),
  onset_to_death = function(n) rgamma(n, shape = 2, rate = 2 / 10),
  onset_to_recovery = function(n) rgamma(n, shape = 2, rate = 2 / 14),
  hospitalisation_to_death = function(n) rgamma(n, shape = 2, rate = 2 / 7),
  hospitalisation_to_recovery = function(n) rgamma(n, shape = 2, rate = 2 / 10),
  
  prob_symptomatic = 0.8,
  prob_hospitalised_genPop = 0.5,
  prob_death_comm = 0.7,
  prob_death_hosp = 0.3,
  
  prop_etu = 0.8,
  etu_efficacy = 0.8,
  general_hospital_quarantine_efficacy = 0.7,
  ppe_efficacy = 0.85,
  
  population = 1e6,
  check_final_size = 3000,
  seeding_cases = 1,
  seed = 42
)

out$tdf       # simulated infections and outcomes
out$sim_info  # run settings and stopping reason
out$contact_log