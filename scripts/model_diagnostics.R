library(LaMa)
library(dplyr)
library(lubridate)

source("functions/ssm_functions.R")

# Load final model
fit <- readRDS("results/final_model/results.rds")

model_data <- fit$data
grid <- fit$grid
par_hat <- fit$model$estimate

y <- model_data$volume_usd

x <- as.matrix(
  model_data[c("sin_hour", "cos_hour", "weekend")]
)

z <- x

stopifnot(
  length(par_hat) == 12,
  !anyNA(y), !anyNA(x), !anyNA(z),
  all(y >= 0)
)

# Model parameters
mu <- par_hat[2]
sigma <- exp(par_hat[3])
phi <- tanh(par_hat[4])
sigma_s <- exp(par_hat[5])
gamma_zero <- par_hat[12]

eta <- as.vector(mu + x %*% par_hat[6:8])
logit_pi <- as.vector(par_hat[1] + z %*% par_hat[9:11])

gamma <- ar1_transition(phi, sigma_s, grid)
predicted <- as.vector(LaMa::stationary(gamma))

# One-step-ahead quantile residuals
set.seed(123)

pit <- numeric(length(y))
residuals <- numeric(length(y))

pit_positive <- rep(NA_real_, length(y))
residuals_positive <- rep(NA_real_, length(y))

pred_zero <- numeric(length(y))
zero_residuals <- numeric(length(y))

probs <- c(0.5, 0.95, 0.99, 0.998, 0.9994)

pred_quantiles <- matrix(
  NA_real_,
  nrow = length(y),
  ncol = length(probs)
)

colnames(pred_quantiles) <- c(
  "q50", "q95", "q99", "q998", "q9994"
)

predictive_quantile <- function(p, weights, pi_state,
                                meanlog, sdlog) {
  
  p_zero <- sum(weights * pi_state)
  
  if (p <= p_zero) {
    return(0)
  }
  
  cdf <- function(log_q) {
    p_zero + sum(
      weights * (1 - pi_state) *
        pnorm(log_q, meanlog, sdlog)
    )
  }
  
  lower <- min(meanlog) - 10 * sdlog
  upper <- max(meanlog) + 10 * sdlog
  
  root <- uniroot(
    function(log_q) cdf(log_q) - p,
    interval = c(lower, upper),
    tol = 1e-8
  )$root
  
  exp(root)
}

for (t in seq_along(y)) {
  
  pi_state <- plogis(logit_pi[t] + gamma_zero * grid)
  
  pred_zero[t] <- sum(predicted * pi_state)
  
  pred_quantiles[t, ] <- vapply(
    probs,
    predictive_quantile,
    numeric(1),
    weights = predicted,
    pi_state = pi_state,
    meanlog = eta[t] + grid,
    sdlog = sigma
  )
  
  if (y[t] == 0) {
    
    lower <- 0
    upper <- pred_zero[t]
    likelihood <- pi_state
    
  } else {
    
    cdf <- plnorm(
      y[t],
      meanlog = eta[t] + grid,
      sdlog = sigma
    )
    
    positive_cdf <- sum(
      predicted * (1 - pi_state) * cdf
    )
    
    upper <- pred_zero[t] + positive_cdf
    lower <- upper
    
    positive_prob <- sum(
      predicted * (1 - pi_state)
    )
    
    pit_positive[t] <- positive_cdf / positive_prob
    
    residuals_positive[t] <- qnorm(
      pmin(pmax(pit_positive[t], 1e-10), 1 - 1e-10)
    )
    
    likelihood <- (1 - pi_state) *
      dlnorm(
        y[t],
        meanlog = eta[t] + grid,
        sdlog = sigma
      )
  }
  
  u <- runif(1, lower, upper)
  
  pit[t] <- u
  
  residuals[t] <- qnorm(
    pmin(pmax(u, 1e-10), 1 - 1e-10)
  )
  
  zero_residuals[t] <- as.integer(y[t] == 0) - pred_zero[t]
  
  filtered <- predicted * likelihood
  
  stopifnot(
    is.finite(sum(filtered)),
    sum(filtered) > 0
  )
  
  filtered <- filtered / sum(filtered)
  
  predicted <- as.vector(filtered %*% gamma)
}


# Residual diagnostics
cat("\nResidual Diagnostics: Full Distribution\n")

cat("Observations:", length(y), "\n")
cat("Mean:", round(mean(residuals), 4), "\n")
cat("SD:", round(sd(residuals), 4), "\n")
cat("Median:", round(median(residuals), 4), "\n")

cat("Share |residual| > 2:",
    round(mean(abs(residuals) > 2), 4), "\n")

cat("Share |residual| > 3:",
    round(mean(abs(residuals) > 3), 4), "\n")


res_positive <- residuals_positive[y > 0]

cat("\nResidual Diagnostics: Positive Volume\n")

cat("Observations:", length(res_positive), "\n")
cat("Mean:", round(mean(res_positive), 4), "\n")
cat("SD:", round(sd(res_positive), 4), "\n")
cat("Median:", round(median(res_positive), 4), "\n")

cat("Share |residual| > 2:",
    round(mean(abs(res_positive) > 2), 4), "\n")

cat("Share |residual| > 3:",
    round(mean(abs(res_positive) > 3), 4), "\n")


cat("\nZero Volume Calibration\n")

cat("Observed zero share:",
    round(mean(y == 0), 4), "\n")

cat("Predicted zero share:",
    round(mean(pred_zero), 4), "\n")

cat("Mean zero residual:",
    round(mean(zero_residuals), 4), "\n")


acf_values <- acf(
  residuals,
  lag.max = 72,
  plot = FALSE
)$acf

cat("\nResidual Autocorrelation\n")

cat("ACF lag 1:", round(acf_values[2], 4), "\n")
cat("ACF lag 24:", round(acf_values[25], 4), "\n")
cat("ACF lag 72:", round(acf_values[73], 4), "\n")


# Predictive quantile calibration
quantile_calibration <- tibble(
  quantile = probs,
  expected_exceedance = 1 - probs,
  observed_exceedance = colMeans(y > pred_quantiles),
  n_exceedances = colSums(y > pred_quantiles)
)

cat("\nPredictive Quantile Calibration\n")
print(quantile_calibration, width = Inf)


# Diagnostic plots
dir.create(
  "results/diagnostics",
  recursive = TRUE,
  showWarnings = FALSE
)

show_and_save <- function(filename, plot_fun,
                          width = 900, height = 550) {
  
  plot_fun()
  
  png(
    file.path("results/diagnostics", filename),
    width = width,
    height = height
  )
  
  plot_fun()
  dev.off()
}


show_and_save("residual_histogram.png", function() {
  
  hist(
    residuals,
    breaks = 50,
    probability = TRUE,
    main = "Randomized Quantile Residuals",
    xlab = "Residual"
  )
  
  curve(dnorm(x), add = TRUE, col = "red", lwd = 2)
})


show_and_save("residual_qqplot.png", function() {
  
  qqnorm(
    residuals,
    main = "Normal Q-Q Plot"
  )
  
  qqline(residuals, col = "red", lwd = 2)
})


show_and_save("residual_acf.png", function() {
  
  acf(
    residuals,
    lag.max = 72,
    main = "ACF of Quantile Residuals"
  )
})


show_and_save("residual_timeseries.png", function() {
  
  plot(
    model_data$hour,
    residuals,
    type = "l",
    xlab = "Time",
    ylab = "Quantile Residual",
    main = "Residuals Over Time"
  )
  
  abline(h = 0, col = "red")
  
}, width = 1100)


show_and_save("zero_acf.png", function() {
  
  acf(
    zero_residuals,
    lag.max = 72,
    main = "ACF of Zero Indicator Residuals"
  )
})


show_and_save("positive_residual_histogram.png", function() {
  
  hist(
    res_positive,
    breaks = 50,
    probability = TRUE,
    main = "Quantile Residuals - Positive Volume",
    xlab = "Residual"
  )
  
  curve(dnorm(x), add = TRUE, col = "red", lwd = 2)
})


show_and_save("positive_residual_qqplot.png", function() {
  
  qqnorm(
    res_positive,
    main = "Normal Q-Q Plot - Positive Volume"
  )
  
  qqline(res_positive, col = "red", lwd = 2)
})


show_and_save("positive_residual_timeseries.png", function() {
  
  plot(
    model_data$hour,
    residuals_positive,
    type = "p",
    pch = 16,
    cex = 0.5,
    xlab = "Time",
    ylab = "Quantile Residual",
    main = "Residuals Over Time - Positive Volume"
  )
  
  abline(h = 0, col = "red")
  
}, width = 1100)


# Zero probability calibration
calibration <- model_data |>
  mutate(
    pi_zero = pred_zero,
    hour_utc = hour(hour)
  ) |>
  group_by(weekend, hour_utc) |>
  summarise(
    observed = mean(volume_usd == 0),
    estimated = mean(pi_zero),
    .groups = "drop"
  )

calibration_summary <- model_data |>
  mutate(pi_zero = pred_zero) |>
  group_by(weekend) |>
  summarise(
    observed = mean(volume_usd == 0),
    estimated = mean(pi_zero),
    .groups = "drop"
  )

cat("\nZero Calibration by Weekend\n")
print(calibration_summary)

cat("\nZero Calibration by Hour\n")
print(calibration, n = Inf)


show_and_save("zero_calibration_weekdays.png", function() {
  
  dat <- calibration |> filter(weekend == 0)
  
  plot(
    dat$hour_utc,
    dat$estimated,
    type = "l",
    lwd = 2,
    ylim = range(c(dat$observed, dat$estimated)),
    xlab = "Hour (UTC)",
    ylab = "Probability of Zero Volume",
    main = "Zero Calibration - Weekdays"
  )
  
  points(dat$hour_utc, dat$observed, pch = 16)
  
  legend(
    "topright",
    legend = c("Estimated", "Observed"),
    lty = c(1, NA),
    pch = c(NA, 16),
    bty = "n"
  )
})


show_and_save("zero_calibration_weekend.png", function() {
  
  dat <- calibration |> filter(weekend == 1)
  
  plot(
    dat$hour_utc,
    dat$estimated,
    type = "l",
    lwd = 2,
    ylim = range(c(dat$observed, dat$estimated)),
    xlab = "Hour (UTC)",
    ylab = "Probability of Zero Volume",
    main = "Zero Calibration - Weekend"
  )
  
  points(dat$hour_utc, dat$observed, pch = 16)
  
  legend(
    "topright",
    legend = c("Estimated", "Observed"),
    lty = c(1, NA),
    pch = c(NA, 16),
    bty = "n"
  )
})


# Save results
diagnostics <- data.frame(
  hour = model_data$hour,
  volume_usd = y,
  residual = residuals,
  zero_residual = zero_residuals,
  pi_zero = pred_zero,
  pit = pit,
  pit_positive = pit_positive,
  residual_positive = residuals_positive,
  pred_quantiles
)

saveRDS(
  diagnostics,
  "results/diagnostics/residuals.rds"
)