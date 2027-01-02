################################################################################
# author: jahred m. liddie
# purpose: power calculations for Aim 3 of jml's K99/R00 proposal
################################################################################

library(here)
library(lmtest)
library(sandwich)
library(tidyverse)

source("power_functions_script.R")

set.seed(2026)

################################################################################
##### Calculation 1: Association between drinking water detections and
  # binary (hypertension) outcomes at baseline
reps <- 1:1000

aim4a_sample_size <- 50800 # baseline enrollment study
b0 <- 0.32 # approx. baseline prevalence in Lunyera et al., 2021

# scenarios for effect size and detection prevalence in study sample
aim4a_multiplicative_effect_set <- c(1.02, 1.05, 1.0625, 1.075, 1.1, 1.15)
aim4a_detection_probabilities <- c(0.05, 0.10, 0.15)
confounder_strength_z_x <- 1.1 # on PR scale
confounder_strength_z_y <- 1.1 # on PR scale
include_confounder <- c(TRUE, FALSE)

aim4a_grid <- expand.grid(
  reps = reps, 
  aim4a_multiplicative_effect_set = aim4a_multiplicative_effect_set, 
  aim4a_detection_probabilities = aim4a_detection_probabilities,
  include_confounder = include_confounder
)

aim4a_binary_power <- pmap_dfr(
  list(
    x = aim4a_grid$reps,
    y = aim4a_grid$aim4a_multiplicative_effect_set,
    z = aim4a_grid$aim4a_detection_probabilities,
    a = aim4a_grid$include_confounder
  ),
  .f = \(x, y, z, a) power_aim4a_binary.f(
    b0 = b0,
    effect = y,
    include_confounder = a,
    sample_size = aim4a_sample_size,
    confounder_strength_z_y = confounder_strength_z_y,
    confounder_strength_z_x = confounder_strength_z_x,
    prob_detection = z
  ),
  .id = "run"
)

aim4a_binary_power_summary <- aim4a_binary_power %>%
  group_by(effect, detection_probability, include_confounder) %>%
  dplyr::summarise(n_reps = n(),
                   report_out = mean(PR_estimate - 1),
                   power = sum(estimate_pvalue < 0.05)/n()) %>%
  ungroup() %>%
  mutate(include_confounder = ifelse(include_confounder, "Include confounder", "No confounder"))

ggplot(aim4a_binary_power_summary, 
       aes(x = effect - 1, y = power, color = as.factor(detection_probability))) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~include_confounder) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_color_manual(name = "Detection probability [0-1]",
                     values = MetBrewer::met.brewer(name = "Egypt", n = 3)) + 
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(x = "% change in prevalence due to drinking water detection") +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(title.position = "top"))

ggsave(here("figures", "aim4", "power_aim4a_binary.png"), width = 8, height = 6)

################################################################################
##### Calculation 2: Association between drinking water detections and
  # continuous (BP measures) outcomes at baseline
reps <- 1:1000

aim4b_sample_size <- 50800 # baseline enrollment study
b0 <- 115 # approx. baseline SBP mean in Chan et al., 2015

# scenarios for effect size and detection prevalence in study sample
aim4b_effect_set <- c(0.25, 0.5, 1, 2)
aim4b_detection_probabilities <- c(0.05, 0.10, 0.15)
aim4b_BP_sd <- c(7, 14, 20) # 14 mmHg is the SD for SBP reported in Chan 2015
include_confounder <- c(TRUE, FALSE)
confounder_strength_z_x <- 1 # on BP scale
confounder_strength_z_y <- 1  # on BP scale

aim4b_grid <- expand.grid(
  reps = reps, 
  aim4b_effect_set = aim4b_effect_set, 
  aim4b_detection_probabilities = aim4b_detection_probabilities,
  aim4b_BP_sd = aim4b_BP_sd,
  include_confounder = include_confounder
)

aim4b_continuous_SBP_power <- pmap_dfr(
  list(
    x = aim4b_grid$reps,
    y = aim4b_grid$aim4b_effect_set,
    z = aim4b_grid$aim4b_detection_probabilities,
    a = aim4b_grid$include_confounder,
    b = aim4b_grid$aim4b_BP_sd
  ),
  .f = \(x, y, z, a, b) power_aim4b_continuous.f(
    b0 = b0,
    effect = y,
    include_confounder = a,
    confounder_strength_z_y = confounder_strength_z_y,
    confounder_strength_z_x = confounder_strength_z_x,
    sample_size = aim4b_sample_size,
    BP_sd = b,
    prob_detection = z
  ),
  .id = "run"
)

aim4b_continuous_SBP_power_summary <- aim4b_continuous_SBP_power %>%
  group_by(effect, detection_probability, include_confounder, BP_sd) %>%
  dplyr::summarise(n_reps = n(),
                   report_out = mean(estimate),
                   power = sum(p.value < 0.05)/n()) %>%
  ungroup() %>%
  mutate(include_confounder = ifelse(include_confounder, "Include confounder", "No confounder"))

ggplot(aim4b_continuous_SBP_power_summary, 
       aes(x = effect, y = power, color = as.factor(detection_probability))) + 
  geom_point() + 
  geom_line() + 
  facet_grid(include_confounder~BP_sd) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(name = "Detection probability [0-1]",
                     values = MetBrewer::met.brewer(name = "Egypt", n = 3)) + 
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "SBP SD shown as strip/facet text.",
       x = "Change in SBP due to drinking water detection") +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(title.position = "top"))

ggsave(here("figures", "aim4", "power_aim4b_continuous_SBP.png"), width = 8, height = 6)

b0 <- 72 # approx. baseline DBP mean in Chan et al., 2015
aim4b_BP_sd <- c(4.5, 9, 18) # 9 mmHg is the SD for DBP reported in Chan 2015

aim4b_grid <- expand.grid(
  reps = reps, 
  aim4b_effect_set = aim4b_effect_set, 
  aim4b_detection_probabilities = aim4b_detection_probabilities,
  aim4b_BP_sd = aim4b_BP_sd,
  include_confounder = include_confounder
)

aim4b_continuous_DBP_power <- pmap_dfr(
  list(
    x = aim4b_grid$reps,
    y = aim4b_grid$aim4b_effect_set,
    z = aim4b_grid$aim4b_detection_probabilities,
    a = aim4b_grid$include_confounder,
    b = aim4b_grid$aim4b_BP_sd
  ),
  .f = \(x, y, z, a, b) power_aim4b_continuous.f(
    b0 = b0,
    effect = y,
    include_confounder = a,
    confounder_strength_z_y = confounder_strength_z_y,
    confounder_strength_z_x = confounder_strength_z_x,
    sample_size = aim4b_sample_size,
    BP_sd = b,
    prob_detection = z
  ),
  .id = "run"
)

aim4b_continuous_DBP_power_summary <- aim4b_continuous_DBP_power %>%
  group_by(effect, detection_probability, include_confounder, BP_sd) %>%
  dplyr::summarise(n_reps = n(),
                   report_out = mean(estimate),
                   power = sum(p.value < 0.05)/n()) %>%
  ungroup() %>%
  mutate(include_confounder = ifelse(include_confounder, "Include confounder", "No confounder"))

ggplot(aim4b_continuous_DBP_power_summary, 
       aes(x = effect, y = power, color = as.factor(detection_probability))) + 
  geom_point() + 
  geom_line() + 
  facet_grid(include_confounder~BP_sd) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(name = "Detection probability [0-1]",
                     values = MetBrewer::met.brewer(name = "Egypt", n = 3)) + 
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "DBP SD shown as strip/facet text.",
       x = "Change in DBP due to drinking water detection") +
  theme_bw() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(title.position = "top"))

ggsave(here("figures", "aim4", "power_aim4b_continuous_DBP.png"), width = 8, height = 6)
