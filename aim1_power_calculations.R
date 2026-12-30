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
##### Calculation 1: Validation for estimated <-> reported total populations.
  # Several values below were informed by preliminary estimates generated with 
  # versions 2.1 and 3.0 of the EPA's SAB datasets.
reps <- 1:100

test_b0 <- 700 # intercept (estimate)
test_validation_sample_size <- 44600 # approx. sample size, based on SAB dataset
test_validation_meanlog <- 6.5 # approx. empirical geometric mean
test_validation_min <- 25 # federal minimum (lowest possible for small systems)
test_validation_max <- 8.2e6 # approx. empirical max

# scenarios for effect size and geometric standard deviation
test_validation_effect1_set <- seq(0.95, 1.05, by = 0.01)
test_validation_sdlog_set <- seq(0.5, 3.75, by = 0.75)
test_validation_grid <- expand.grid(
  reps = reps, 
  test_validation_effect1_set = test_validation_effect1_set, 
  test_validation_sdlog_set = test_validation_sdlog_set
  )

test_validation_power <- pmap_dfr(
  list(
    x = test_validation_grid$reps,
    y = test_validation_grid$test_validation_effect1_set,
    z = test_validation_grid$test_validation_sdlog_set
  ),
  .f = \(x, y, z) power_validation_linear.f(
    b0 = test_b0,
    validation_effect1 = y,
    validation_sample_size = test_validation_sample_size,
    validation_meanlog = test_validation_meanlog,
    validation_min = test_validation_min,
    validation_max = test_validation_max,
    validation_sdlog = z
  ),
  .id = "run"
)

validation_test_summary <- test_validation_power %>%
  group_by(term, effect, sdlog) %>%
  filter(dete)
  dplyr::summarise(n_reps = n(),
                   report_out = mean(estimate),
                   power = sum(p.value < 0.05)/n()) %>%
  ungroup()

ggplot(validation_test_summary %>% filter(term == "x"), 
       aes(x = effect, y = power)) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~sdlog) +
  scale_y_continuous(limits = c(0.75, 1)) +
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "SD shown as strip/facet text.") +
  theme_bw()

ggsave(here("figures", "aim1", "power_aim1a.png"), width = 8, height = 6)

################################################################################
##### Calculation 2: Comparison between two proportional variables, generated 
  # w/ different geospatial techniques. Power is based on a slope of no 
  # difference of 1, so all effect sizes are thus differenced by 1 
  # before calculating power to detect a slope ≠ 1.
# Several values below were informed by preliminary estimates generated with 
# versions 2.1 and 3.0 of the EPA's SAB datasets.

test_b0 <- 0 # assumption of zero intercept
test_comparison_sample_size <- 44600 # approx. sample size, based on SAB data
test_comparison_mean <- 70 # approx. mean of % White
test_comparison_min <- 0 # minimum possible
test_comparison_max <- 100 # maximum possible

# scenarios for effect size and geometric standard deviation
test_comparison_effect1_set <- seq(0.96, 1.04, by = 0.01)
test_comparison_sd_set <- c(2, 4, 10, 20)
test_comparison_grid <- expand.grid(
  reps = reps, 
  test_comparison_effect1_set = test_comparison_effect1_set, 
  test_comparison_sd_set = test_comparison_sd_set
  )

test_comparison_power <- pmap_dfr(
  list(
    x = test_comparison_grid$reps,
    y = test_comparison_grid$test_comparison_effect1_set,
    z = test_comparison_grid$test_comparison_sd_set
  ),
  .f = \(x, y, z) power_comparison_linear.f(
    b0 = test_b0,
    comparison_effect1 = y,
    comparison_sample_size = test_comparison_sample_size,
    comparison_mean = test_comparison_mean,
    comparison_min = test_comparison_min,
    comparison_max = test_comparison_max,
    comparison_sd = z
  ),
  .id = "run"
)

comparison_test_summary <- test_comparison_power %>%
  group_by(term, effect, sd) %>%
  dplyr::summarise(n_reps = n(),
                   estimate = mean(estimate),
                   power = sum(p_vs_1 < 0.05)/n()) %>%
  ungroup()

ggplot(comparison_test_summary %>% filter(term == "x"), 
       aes(x = effect, y = power)) + 
  geom_point() + 
  geom_line() + 
  facet_wrap(~sd) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_hline(yintercept = 0.8, color = "darkgrey", linetype = "dashed") +
  geom_vline(xintercept = 1, color = "darkgrey", linetype = "dashed") +
  labs(subtitle = "SD shown as strip/facet text.") +
  theme_bw()

ggsave(here("figures", "aim1", "power_aim1b.png"), width = 8, height = 6)
