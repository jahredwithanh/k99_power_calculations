################################################################################
# author: jahred m. liddie
# purpose: power calculation functions for jml's K99/R00 proposal
################################################################################
##### Aim 1:
### Validation between estimated and reported total populations
power_validation_linear.f <- function(b0 = NULL, validation_effect1 = NULL,
                                      validation_sample_size = 44300,
                                      validation_min = test_validation_min,
                                      validation_max = test_validation_max,
                                      validation_meanlog = NULL, validation_sdlog = NULL) {
  
  # assuming log-normal distribution since this is not constrained
  validation_data <- tibble(
    x = rlnormTrunc(n = validation_sample_size,
                    meanlog = validation_meanlog, 
                    min = 0,
                    max = validation_max,
                    sdlog = validation_sdlog)
  )
  
  # SDWIS reported population served as truncated log-normal distribution
  validation_data <- validation_data %>%
    mutate(
      y = rlnormTrunc(n = validation_sample_size, 
                      # correction for log-normal distributed outcome:
                      meanlog = log(b0 + validation_effect1 * x) - (validation_sdlog^2) / 2, 
                      min = validation_min, max = validation_max,
                      sdlog = validation_sdlog)
    )
  
  validation_model1 <- lm(y ~ x, data = validation_data)
  
  summary_validation_model1 <- broom::tidy(validation_model1)
  
  summary_validation_model1$effect <- validation_effect1
  summary_validation_model1$sdlog <- validation_sdlog
  
  return(summary_validation_model1)
  
}

### Comparison between two proportional sociodemographic variables
power_comparison_linear.f <- function(b0 = test_b0, comparison_effect1 = NULL,
                                      comparison_sample_size = test_comparison_sample_size,
                                      comparison_min = test_comparison_min,
                                      comparison_max = test_comparison_max,
                                      comparison_mean = NULL, comparison_sd = NULL) {
  # assuming truncated normal
  comparison_data <- tibble(
    x = rnormTrunc(n = comparison_sample_size,
                   mean = comparison_mean, 
                   min = comparison_min,
                   max = comparison_max,
                   sd = comparison_sd)
  )
  
  comparison_data <- comparison_data %>%
    mutate(
      y = rnormTrunc(n = comparison_sample_size, 
                     mean = b0 + comparison_effect1 * x, 
                     min = comparison_min,
                     max = comparison_max,
                     sd = comparison_sd)
    )
  
  comparison_model1 <- lm(y ~ x, data = comparison_data)
  
  summary_comparison_model1 <- broom::tidy(comparison_model1)
  
  summary_comparison_model1 <- summary_comparison_model1 %>%
    mutate(t_vs_1 = (estimate - 1) / std.error,
           p_vs_1 = 2 * pt(-abs(t_vs_1), df = df.residual(comparison_model1)),
           effect = comparison_effect1,
           sd = comparison_sd)
  
  return(summary_comparison_model1)
  
}

##### Aim 2:
### Temporal (proportional) change between UCMR 3 and 5 w/ Tobit regression
power_proportional_changes.f <- function(b0 = NULL, 
                                         proportional_effect = NULL,
                                         aim2a_sample_size = NULL,
                                         concentration_min1 = aim2a_minimum1,
                                         concentration_min2 = aim2a_minimum2,
                                         concentration_sdlog = NULL) {
  
  ucmr_concentrations <- tibble(
    x = rep(c("UCMR 3", "UCMR 5"), aim2a_sample_size),
    x_bin = rep(c(0, 1), aim2a_sample_size),
    limit = ifelse(x_bin == 0, concentration_min1, concentration_min2),
    # simulate the true underlying (uncensored) log-normal concentration;
      # this still is truncated in UCMR 3 due to focus on systems w/ detectable levels
    y_true = rlnormTrunc(
      n = aim2a_sample_size * 2,
      min = ifelse(x_bin == 0, concentration_min1, 0),
      meanlog = b0 + x_bin * log(proportional_effect),
      sdlog = concentration_sdlog
    ),
    # left-censoring at each group's reporting limit (MRL)
    detected = if_else(y_true > limit, 1, 0),
    y_obs = pmax(y_true, limit)
  )
  
  # fit Gaussian Tobit model w/ log transformed y_obs
  aim2a_tobit_model <- survreg(
    Surv(log(y_obs), detected, type = "left") ~ x_bin,
    data = ucmr_concentrations,
    dist = "gaussian"
  )
  
  # assuming truncated normal w/o Tobit:
  # ucmr_concentrations <- tibble(
  #   x = rep(c("UCMR 3", "UCMR 5"), aim2a_sample_size),
  #   x_bin = rep(c(0, 1), aim2a_sample_size),
  #   y = rlnormTrunc(n = aim2a_sample_size * 2,
  #                   meanlog = aim2a_intercept + x_bin * log(proportional_effect), 
  #                   min = ifelse(x_bin == 0, 0, 0),
  #                   sdlog = concentration_sdlog)
  # )
  # 
  # aim2a_proportional_model1 <- lm(log(y) ~ x_bin, data = ucmr_concentrations)
  
  # summary_aim2a_proportional_model <- broom::tidy(aim2a_proportional_model1)
   
  summary_aim2a_proportional_model <- broom::tidy(aim2a_tobit_model) %>%
    mutate(
      effect = log(proportional_effect),
      report_out = exp(estimate),
      concentration_sdlog = concentration_sdlog,
      pct_cens_ucmr3 = mean(ucmr_concentrations$detected[ucmr_concentrations$x_bin == 0] == 0),
      pct_cens_ucmr5 = mean(ucmr_concentrations$detected[ucmr_concentrations$x_bin == 1] == 0)
    )
  
  return(summary_aim2a_proportional_model)
  
}

##### Aim 3:
### Assoc between drinking water detections and plasma concentrations
power_aim3a_linear.f <- function(b0 = aim3a_geometric_mean, 
                                 effect = NULL,
                                 sample_size = aim3a_sample_size,
                                 plasma_min = aim3a_minimum,
                                 prob_detection = NULL,
                                 plasma_sdlog = NULL) {
  # assuming truncated normal
  aim3a_data <- tibble(
    x_drinking_water_detection = rbinom(n = aim3a_sample_size,
                                        size = 1, 
                                        prob = prob_detection)
  )
  
  aim3a_data <- aim3a_data %>%
    mutate(
      y = rlnormTrunc(n = aim3a_sample_size, 
                      mean = b0 + log(effect) * x_drinking_water_detection, 
                      min = aim3a_minimum,
                      sdlog = plasma_sdlog)
    )
  
  aim3a_model <- lm(log(y) ~ x_drinking_water_detection, data = aim3a_data)
  
  summary_aim3a_model <- broom::tidy(aim3a_model)
  
  summary_aim3a_model <- summary_aim3a_model %>%
    mutate(
      effect = effect,
      report_out = exp(estimate),
      plasma_sdlog = plasma_sdlog,
      detection_probability = prob_detection
    )
  
  return(summary_aim3a_model)
  
}

### Trends in plasma declines
power_aim3b_trend.f <- function(t0_geometric_mean = aim3a_geometric_mean, 
                                t0_to_t1_change = NULL,
                                intercept_effect = NULL,
                                trend_proportional_difference = NULL,
                                sample_size = aim3b_sample_size,
                                plasma_min = aim3b_minimum,
                                prob_detection = NULL,
                                plasma_sdlog = NULL) {
  
  # assuming truncated normal at t0 and t1
  aim3b_data <- tibble(
    x_drinking_water_detection = rbinom(n = aim3b_sample_size,
                                        size = 1, 
                                        prob = prob_detection)
  )
  
  aim3b_data <- aim3b_data %>%
    mutate(
      t0 = rlnormTrunc(n = aim3b_sample_size, 
                       mean = t0_geometric_mean + 
                         log(intercept_effect) * x_drinking_water_detection, 
                       min = aim3b_minimum,
                       sdlog = plasma_sdlog),
      t1 = rlnormTrunc(n = aim3b_sample_size, 
                       mean = t0_geometric_mean + 
                         log(intercept_effect) * x_drinking_water_detection +
                         log(t0_to_t1_change) + 
                         log(trend_proportional_difference) * x_drinking_water_detection, 
                       min = aim3b_minimum,
                       sdlog = plasma_sdlog),
      id = as.factor(1:aim3b_sample_size))
  
  aim3b_data_long <- pivot_longer(aim3b_data, 
                                  cols = c(t0, t1),
                                  names_to = "timepoint",
                                  values_to = "y")
  
  aim3b_model <- lm(log(y) ~ x_drinking_water_detection * timepoint, 
                    data = aim3b_data_long)
  
  summary_aim3b_model <- broom::tidy(aim3b_model)
  
  summary_aim3b_model <- summary_aim3b_model %>%
    mutate(effect = intercept_effect,
           trend_proportional_difference = trend_proportional_difference,
           report_out = exp(estimate),
           plasma_sdlog = plasma_sdlog,
           detection_probability = prob_detection)
  
  return(summary_aim3b_model)
  
}

##### Aim 4
### Assoc between drinking water detections and hypertension
power_aim4a_binary.f <- function(b0 = NULL, 
                                 effect = NULL,
                                 include_confounder = FALSE,
                                 confounder_strength_z_x = 1.1,
                                 confounder_strength_z_y = 1.1,
                                 sample_size = aim4a_sample_size,
                                 prob_detection = NULL) {
  
  if (include_confounder == FALSE) {
    
  aim4a_data <- tibble(
    x_drinking_water_detection = rbinom(n = aim4a_sample_size,
                                        size = 1, 
                                        prob = prob_detection)
  )
  
  aim4a_data <- aim4a_data %>%
    mutate(
      y = rbinom(n = aim4a_sample_size, 
                 size = 1,
                 prob = exp(log(b0) + 
                              x_drinking_water_detection * log(effect)))
      )
  
  aim4a_model <- glm(y ~ x_drinking_water_detection, 
                     data = aim4a_data,
                     family = "poisson")
  
  aim4a_model_robust <- coeftest(aim4a_model, 
                                 vcov = vcovHC(aim4a_model, type = "HC1"))
  
  summary_aim4a_model <- tibble(
    estimate = aim4a_model_robust["x_drinking_water_detection", "Estimate"],
    estimate_SE = aim4a_model_robust["x_drinking_water_detection", "Std. Error"],
    estimate_pvalue = aim4a_model_robust["x_drinking_water_detection", "Pr(>|z|)"],
    PR_estimate = exp(estimate),
    effect = effect,
    detection_probability = prob_detection,
    include_confounder = include_confounder
  )
  
  }
  
  else {
    
    aim4a_data <- tibble(
      z = rnorm(n = aim4a_sample_size, mean = 0, sd = 1)
    )
    
    z_y_effect <- confounder_strength_z_y
    z_x_effect <- confounder_strength_z_x
    
    aim4a_data <- aim4a_data %>%
      mutate(x_drinking_water_detection = rbinom(n = aim4a_sample_size,
                                                 size = 1,
                                                 prob = exp(log(prob_detection) +
                                                            z * log(z_x_effect))),
             y = rbinom(n = aim4a_sample_size, 
                        size = 1,
                        prob = exp(log(b0) + z * log(z_y_effect) +
                                     x_drinking_water_detection * log(effect)))
             )
    
    aim4a_model <- glm(y ~ x_drinking_water_detection + z, 
                       data = aim4a_data,
                       family = "poisson")
    
    aim4a_model_robust <- coeftest(aim4a_model, 
                                   vcov = vcovHC(aim4a_model, type = "HC1"))
    
    summary_aim4a_model <- tibble(
      estimate = aim4a_model_robust["x_drinking_water_detection", "Estimate"],
      estimate_SE = aim4a_model_robust["x_drinking_water_detection", "Std. Error"],
      estimate_pvalue = aim4a_model_robust["x_drinking_water_detection", "Pr(>|z|)"],
      PR_estimate = exp(estimate),
      effect = effect,
      detection_probability = prob_detection,
      include_confounder = include_confounder
    )
  }
  
  return(summary_aim4a_model)
  
}

power_aim4b_continuous.f <- function(b0 = NULL, 
                                     effect = NULL,
                                     include_confounder = FALSE,
                                     confounder_strength_z_x = 1.1,
                                     confounder_strength_z_y = 1.1,
                                     sample_size = aim4b_sample_size,
                                     prob_detection = NULL,
                                     BP_sd = NULL) {
  
  if (include_confounder == FALSE) {
    
    aim4b_data <- tibble(
      x_drinking_water_detection = rbinom(n = aim4b_sample_size,
                                          size = 1, 
                                          prob = prob_detection)
    )
    
    aim4b_data <- aim4b_data %>%
      mutate(y = rnorm(n = aim4b_sample_size, 
                       # min = aim4b_minimum, # could also adapt for truncation
                       mean = b0 + effect * x_drinking_water_detection,
                       sd = BP_sd))
    
    aim4b_model <- lm(y ~ x_drinking_water_detection, data = aim4b_data)
    
    summary_aim4b_model <- broom::tidy(aim4b_model)
    
    summary_aim4b_model <- summary_aim4b_model %>%
      mutate(effect = effect,
             BP_sd = BP_sd,
             include_confounder = include_confounder,
             detection_probability = prob_detection)

  }
  
  else {
    
    aim4b_data <- tibble(
      z = rnorm(n = aim4b_sample_size, mean = 0, sd = 1)
    )
    
    z_y_effect <- confounder_strength_z_y
    z_x_effect <- confounder_strength_z_x
    
    aim4b_data <- aim4b_data %>%
      mutate(x_drinking_water_detection = rbinom(n = aim4b_sample_size,
                                                 size = 1,
                                                 prob = exp(log(prob_detection) +
                                                              z * log(z_x_effect))),
    
             y = rnorm(n = aim4a_sample_size, 
                       # min = aim4b_minimum, # see above
                       mean = b0 + z * z_y_effect +
                         x_drinking_water_detection * effect,
                       sd = BP_sd)
      )
    
    aim4b_model <- lm(y ~ x_drinking_water_detection + z, data = aim4b_data)
    
    summary_aim4b_model <- broom::tidy(aim4b_model)
    
    summary_aim4b_model <- summary_aim4b_model %>%
      mutate(effect = effect,
             BP_sd = BP_sd,
             include_confounder = include_confounder,
             detection_probability = prob_detection)
  }
  
  return(summary_aim4b_model)
  
}
