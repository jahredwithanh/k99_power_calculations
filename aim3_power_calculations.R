################################################################################
# author: jahred m. liddie
# purpose: power calculations for Aim 3 of jml's K99/R00 proposal
################################################################################

library(here)
library(EnvStats)
library(tidyverse)

source("power_functions_script.R")

set.seed(2026)

################################################################################
##### Calculation 1: Association between drinking water detections and plasma
  # concentrations
reps <- 1:1000

aim3a_geometric_mean <- 3.21 # Chang et al., 2026; weighted geo mean for PFOA [ng/mL]
aim3a_sample_size <- 3900 # approx. sample size
aim3a_minimum <- 0 # plasma conc minimum [ng/mL]

# scenarios for effect size and geometric standard deviation
aim3a_effect_set <- c(0.8, 0.9, 1.05, 1.1, 1.2, 1.3, 1.5)
aim3a_sdlog_set <- seq(0.1, 1, by = 0.2)
aim3a_detection_probabilities <- c(0.05, 0.10, 0.15)

aim3a_grid <- expand.grid(
  reps = reps, 
  aim3a_effect_set = aim3a_effect_set, 
  aim3a_sdlog_set = aim3a_sdlog_set,
  aim3a_detection_probabilities = aim3a_detection_probabilities
  )

aim3a_power <- pmap_dfr(
  list(
    x = aim3a_grid$reps,
    y = aim3a_grid$aim3a_effect_set,
    z = aim3a_grid$aim3a_sdlog_set,
    a = aim3a_grid$aim3a_detection_probabilities
  ),
  .f = \(x, y, z, a) power_aim3a_linear.f(
    b0 = aim3a_geometric_mean,
    effect = y,
    sample_size = aim3a_sample_size,
    plasma_min = aim3a_minimum,
    prob_detection = a,
    plasma_sdlog = z
  ),
  .id = "run"
)

aim3a_power_summary <- aim3a_power %>%
  group_by(term, effect, plasma_sdlog, detection_probability) %>%
  dplyr::summarise(n_reps = n(),
                   report_out = mean(estimate),
                   power = sum(p.value < 0.05)/n()) %>%
  ungroup()

ggplot(aim3a_power_summary %>% filter(term == "x_drinking_water_detection"), 
       aes(x = effect - 1, y = power, color = as.factor(detection_probability))) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~plasma_sdlog) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_color_manual(name = "Detection probability [0-1]",
                     values = MetBrewer::met.brewer(name = "Egypt", n = 3)) + 
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "Plasma geometric SD shown as strip/facet text.",
       x = "% change due to drinking water detection") +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(title.position = "top"))

ggsave(here("figures", "aim3", "power_aim3a.png"), width = 8, height = 6)

################################################################################
##### Calculation 2: Differential temporal trends in plasma from t0 to t1
reps <- 1:1000

# weighted geometric mean in Chang et al., 2026 is similar to median in Chang et al., 2025
aim3b_t0_geometric_mean <- 3.21 # Chang et al., 2026; weighted geo mean for PFOA [ng/mL]
aim3b_sample_size <- 200 # approx. sample size
aim3b_minimum <- 0 # plasma conc minimum [ng/mL]
aim3b_intercept_effect <- 1.2 # estimate of shift at baseline due to DW detection
# approx. 40% decrease in median PFOA and PFOS in Chang et al., 2025
aim3b_t0_to_t1_change <- 1 - 0.6

# scenarios for effect size and geometric standard deviation
aim3b_sdlog_set <- seq(0.1, 1, by = 0.2)
aim3b_detection_probabilities <- c(0.05, 0.10, 0.15)
aim3b_trend_proportional_difference <- c(1.8, 1.4, 1.2, 1.05, 0.95, 0.90, 0.60, 0.2)

aim3b_grid <- expand.grid(
  reps = reps, 
  aim3b_trend_proportional_difference = aim3b_trend_proportional_difference, 
  aim3b_sdlog_set = aim3b_sdlog_set,
  aim3b_detection_probabilities = aim3b_detection_probabilities
)

aim3b_power <- pmap_dfr(
  list(
    x = aim3b_grid$reps,
    y = aim3b_grid$aim3b_trend_proportional_difference,
    z = aim3b_grid$aim3b_sdlog_set,
    a = aim3b_grid$aim3b_detection_probabilities
  ),
  .f = \(x, y, z, a) power_aim3b_trend.f(
    t0_geometric_mean = aim3b_t0_geometric_mean,
    intercept_effect = aim3b_intercept_effect,
    t0_to_t1_change = aim3b_t0_to_t1_change,
    trend_proportional_difference = y,
    sample_size = aim3b_sample_size,
    plasma_min = aim3b_minimum,
    prob_detection = a,
    plasma_sdlog = z
  ),
  .id = "run"
)

aim3b_power_summary <- aim3b_power %>%
  group_by(term, trend_proportional_difference, plasma_sdlog, detection_probability) %>%
  dplyr::summarise(n_reps = n(),
                   report_out = exp(mean(estimate, na.rm = T)),
                   power = sum(p.value < 0.05, na.rm = T)/n()) %>%
  ungroup()

ggplot(aim3b_power_summary %>% filter(term == "x_drinking_water_detection:timepointt1"), 
       aes(x = trend_proportional_difference - 1, y = power, color = as.factor(detection_probability))) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~plasma_sdlog) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_color_manual(name = "Detection probability [0-1]",
                     values = MetBrewer::met.brewer(name = "Egypt", n = 3)) + 
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "Plasma geometric SD shown as strip/facet text.",
       x = "% change in t0 vs t1 trend due to drinking water detection") +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(title.position = "top"))

ggsave(here("figures", "aim3", "power_aim3b.png"), width = 8, height = 6)
