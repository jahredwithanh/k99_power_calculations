################################################################################
# author: jahred m. liddie
# purpose: power calculations for Aim 1 of jml's K99/R00 proposal
################################################################################

library(here)
library(EnvStats)
library(tidyverse)

source("power_functions_script.R")

set.seed(2026)

################################################################################

# Aim 2: . I will use a log-linear regression model to quantify average proportional changes in PFAS concentrations from UCMR 3 to 5. Because temporal changes may be different along the conditional distribution of PFAS concentrations, I will also use quantile regression, with uncertainty quantified via bootstrapping methods. 

# Because a large number of PFAS (up to 23) were not included in UCMR 3 but are included only in UCMR 5, I will also investigate the cross-sectional, relative probabilities of detecting each PFAS above the MRLs using modified Poisson regression models.68 For each PFAS detected in more than 10% of total CWS in UCMR 5, these models will be specified per the following: log⁡〖(〖"Detect" 〗_it)〗=β_0  + β_1 I("UCMR3 " 〖"detection" 〗_i) + δ_i  , where 〖"Detect" 〗_it refers to detection of a given analyte for CWS i in sample t during UCMR 5; 〖"UCMR3 detection" 〗_i is an indicator variable referring to prior detection of PFAS in earlier UCMR 3 monitoring for CWS i; and δ_i is a vector of fixed-effects for each CWS[L. 

# Aim 2: staggered diff-in-diff methods.

# Specifically, I will quantify proportional changes in concentrations pre- and post-adoption of effective treatment adoption, controlled for temporal trends in the larger group of CWS without prior detections in UCMR 3, while allowing for staggered, evolving changes post-adoption. I will estimate the following specification: log⁡(Y_it)=γ_i+λ_t+Σ_(k≠0) β_k·I[t-T_(s(i))=k]+X_i^T δ_t+ε_it, where γ_i and λ_t are CWS and year fixed effects, and T_(s(i)) is the adoption year for CWS i (undefined for never-adopting CWS), X_i^⊤ is a vector of baseline CWS-level covariates interacted with year so that estimates do not condition on changes that follow adoption, and ε_it is the error term. 