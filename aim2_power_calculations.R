################################################################################
# author: jahred m. liddie
# purpose: power calculations for Aim 2 of jml's K99/R00 proposal
################################################################################

library(here)
library(EnvStats)
library(tidyverse)

source("power_functions_script.R")

set.seed(2026)

################################################################################
##### Calculation 1: Temporal change between UCMR 3 and 5 evaluated with 
  # log-linear Tobit regression model. Several values below were informed 
  # by preliminary estimates based on UCMR 3 and 5.
reps <- 1:1000

aim2a_b0 <- 3.2 # intercept (estimate, above 20 ng/L on log scale)
aim2a_sample_size <- 180 # approx. sample size
aim2a_minimum1 <- 20 # UCMR 4 reporting limit (on ng/L scale)
aim2a_minimum2 <- 4 # UCMR 5 reporting limit (on ng/L scale)

# scenarios for effect size and geometric standard deviation
aim2a_proportional_effect_set <- c(1-0.95, 1-0.9, 1-0.8, 1-0.5, 1-0.3, 
                                   1-0.2, 1-0.1, 1-0.05, 1-0.02, 1-0.01)
aim2a_sdlog_set <- seq(0.1, 0.5, by = 0.1)
aim2a_grid <- expand.grid(
  reps = reps, 
  # note: effects are prior to censoring below MRLs
  aim2a_proportional_effect_set = aim2a_proportional_effect_set, 
  aim2a_sdlog_set = aim2a_sdlog_set
)

aim2a_power <- pmap_dfr(
  list(
    x = aim2a_grid$reps,
    y = aim2a_grid$aim2a_proportional_effect_set,
    z = aim2a_grid$aim2a_sdlog_set
  ),
  .f = \(x, y, z) power_proportional_changes.f(
    b0 = aim2a_b0,
    proportional_effect = y,
    aim2a_sample_size = aim2a_sample_size,
    concentration_min1 = aim2a_minimum1,
    concentration_min2 = aim2a_minimum2,
    concentration_sdlog = z
  ),
  .id = "run"
)

aim2a_power_summary <- aim2a_power %>%
  group_by(term, effect, concentration_sdlog) %>%
  # otherwise, there is no comparison group, so filter before plotting
  filter(pct_cens_ucmr5 < 1) %>% 
  dplyr::summarise(n_reps = n(),
                   report_out = mean(estimate),
                   power = sum(p.value < 0.05)/n(),
                   mean_cens = mean(pct_cens_ucmr5)) %>%
  ungroup()

ggplot(aim2a_power_summary %>% filter(term == "x_bin"), 
       aes(x = 1 - exp(effect), y = power)) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~concentration_sdlog) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "SD shown as strip/facet text.",
       x = "% reduction (relative to UCMR 3)") +
  theme_bw()

ggsave(here("figures", "aim2", "power_aim2a.png"), width = 8, height = 6)

################################################################################
##### Calculation 2: TBD staggered DiD model power calculation
