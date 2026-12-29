################################################################################
# author: jahred m. liddie
# purpose: power calculation functions jml's K99/R00 proposal
################################################################################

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
    x = rlnorm(n = validation_sample_size,
               meanlog = validation_meanlog, 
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
