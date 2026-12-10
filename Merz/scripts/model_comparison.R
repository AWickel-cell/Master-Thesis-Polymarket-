library(dplyr)
library(readr)
library(lubridate)
library(LaMa)

source("functions/ssm_functions.R")

# Prepare model data
model_data <- read_csv(
  "merz/data/volume_hourly.csv",
  show_col_types = FALSE
) |>
  arrange(hour) |>
  mutate(
    hour_of_day = lubridate::hour(hour),
    sin_hour = sin(2 * pi * hour_of_day / 24),
    cos_hour = cos(2 * pi * hour_of_day / 24),
    weekend = as.integer(wday(hour, week_start = 1) >= 6)
  )

y <- model_data$volume_usd

x <- as.matrix(
  model_data[c("sin_hour", "cos_hour", "weekend")]
)

z <- x

grid <- seq(-5, 5, length.out = 151)

stopifnot(
  length(y) == nrow(x),
  length(y) == nrow(z),
  !anyNA(y),
  !anyNA(x),
  all(y >= 0)
)

# Baseline: zero-adjusted log-Gaussian
nll_baseline <- function(par, y) {
  pi_zero <- plogis(par[1])
  mu <- par[2]
  sigma <- exp(par[3])
  
  zero <- y == 0
  positive <- !zero
  
  -(sum(zero) * log(pi_zero) +
      sum(log1p(-pi_zero) +
            dlnorm(y[positive], mu, sigma, log = TRUE)))
}

# Regression without latent process
nll_regression <- function(par, y, x, z) {
  mu <- par[2]
  sigma <- exp(par[3])
  
  eta <- as.vector(mu + x %*% par[4:6])
  pi_zero <- plogis(as.vector(par[1] + z %*% par[7:9]))
  
  zero <- y == 0
  positive <- !zero
  
  -(sum(log(pi_zero[zero])) +
      sum(log1p(-pi_zero[positive]) +
            dlnorm(y[positive], eta[positive],
                   sigma, log = TRUE)))
}

# Starting values
log_y <- log(y[y > 0])
p0 <- pmin(pmax(mean(y == 0), 1e-4), 1 - 1e-4)

start_baseline <- c(
  qlogis(p0),
  mean(log_y),
  log(sd(log_y))
)

# Fit baseline
cat("\nFitting baseline...\n")

mod_baseline <- nlm(
  nll_baseline,
  p = start_baseline,
  y = y,
  iterlim = 500,
  hessian = TRUE
)

# Fit baseline SSM
cat("\nFitting baseline SSM...\n")

mod_baseline_ssm <- nlm(
  nll_ssm,
  p = c(
    mod_baseline$estimate,
    atanh(0.95),
    log(0.2)
  ),
  y = y,
  grid = grid,
  iterlim = 500,
  hessian = TRUE
)

# Fit regression
cat("\nFitting regression...\n")

mod_regression <- nlm(
  nll_regression,
  p = c(mod_baseline$estimate, rep(0, 6)),
  y = y,
  x = x,
  z = z,
  iterlim = 500,
  hessian = TRUE
)

# Fit SSM with state-independent zeros
cat("\nFitting SSM with state-independent zeros...\n")

start_cov_ssm <- c(
  mod_regression$estimate[1:3],
  mod_baseline_ssm$estimate[4:5],
  mod_regression$estimate[4:9]
)

mod_cov_ssm <- nlm(
  nll_ssm_zero_cov,
  p = start_cov_ssm,
  y = y,
  x = x,
  z = z,
  grid = grid,
  iterlim = 500,
  hessian = TRUE
)

# Fit SSM with state-dependent zeros
cat("\nFitting SSM with state-dependent zeros...\n")

mod_final <- nlm(
  nll_ssm_state_zero,
  p = c(mod_cov_ssm$estimate, 0),
  y = y,
  x = x,
  z = z,
  grid = grid,
  iterlim = 500,
  hessian = TRUE
)

# Model comparison
models <- list(
  "Baseline" = mod_baseline,
  "Baseline SSM" = mod_baseline_ssm,
  "Regression without latent process" = mod_regression,
  "SSM with state-independent zeros" = mod_cov_ssm,
  "Final SSM with state-dependent zeros" = mod_final
)

comparison <- data.frame(
  model = names(models),
  loglik = -sapply(models, function(m) m$minimum),
  parameters = sapply(models, function(m) length(m$estimate)),
  aic = sapply(models, function(m)
    2 * m$minimum + 2 * length(m$estimate)),
  bic = sapply(models, function(m)
    2 * m$minimum + log(length(y)) * length(m$estimate)),
  convergence = sapply(models, function(m) m$code),
  row.names = NULL
) |>
  mutate(
    delta_aic = aic - min(aic),
    delta_bic = bic - min(bic)
  )

cat("\nObservations:", length(y), "\n")
cat("Zero share:", round(mean(y == 0), 4), "\n")

cat("\nModel comparison:\n")
print(comparison)

# Latent parameter comparison
latent_parameters <- data.frame(
  model = c(
    "Baseline SSM",
    "SSM with state-independent zeros",
    "Final SSM with state-dependent zeros"
  ),
  phi = sapply(
    list(mod_baseline_ssm, mod_cov_ssm, mod_final),
    function(m) tanh(m$estimate[4])
  ),
  sigma_s = sapply(
    list(mod_baseline_ssm, mod_cov_ssm, mod_final),
    function(m) exp(m$estimate[5])
  )
)

cat("\nLatent parameters:\n")
print(latent_parameters)

# Save results
dir.create(
  "merz/results/model_comparison",
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  comparison,
  "merz/results/model_comparison/comparison.csv"
)

write_csv(
  latent_parameters,
  "merz/results/model_comparison/latent_parameters.csv"
)

saveRDS(
  list(
    models = models,
    data = model_data,
    grid = grid,
    comparison = comparison,
    latent_parameters = latent_parameters
  ),
  "merz/results/model_comparison/results.rds"
)