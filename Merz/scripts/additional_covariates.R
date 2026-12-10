library(dplyr)
library(tidyr)
library(lubridate)
library(readr)
library(ggplot2)
library(LaMa)

source("functions/ssm_functions.R")

output_dir <- "merz/results/covariate_comparison"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Load data

final <- readRDS(
  "merz/results/final_model/results.rds"
)

trades <- read_csv(
  "merz/data/trades_raw_v2.csv",
  col_types = cols(
    proxy_wallet = col_character(),
    token_id = col_character(),
    condition_id = col_character(),
    transaction_hash = col_character(),
    .default = col_guess()
  ),
  show_col_types = FALSE
) |>
  mutate(
    datetime = as_datetime(timestamp, tz = "UTC"),
    hour = floor_date(datetime, "hour"),
    yes_price = case_when(
      outcome == "Yes" ~ price,
      outcome == "No" ~ 1 - price,
      TRUE ~ NA_real_
    )
  )

stopifnot(
  !anyNA(trades$yes_price),
  all(trades$yes_price >= 0),
  all(trades$yes_price <= 1)
)

# Hourly prices and covariates

hourly_prices <- trades |>
  arrange(datetime) |>
  group_by(hour) |>
  summarise(
    yes_price = last(yes_price),
    .groups = "drop"
  )

data <- final$data |>
  arrange(hour) |>
  left_join(hourly_prices, by = "hour") |>
  fill(yes_price, .direction = "down") |>
  mutate(
    lag_price = lag(yes_price),
    uncertainty = 4 * lag_price * (1 - lag_price),
    price_change = abs(lag(yes_price) - lag(yes_price, 2))
  ) |>
  filter(
    !is.na(uncertainty),
    !is.na(price_change)
  )

stopifnot(
  all(as.numeric(diff(data$hour), units = "hours") == 1),
  sd(data$uncertainty) > 0,
  sd(data$price_change) > 0
)

cat("Original observations:", nrow(final$data), "\n")
cat("Remaining observations:", nrow(data), "\n")
cat("Start:", format(min(data$hour)), "UTC\n")
cat("End:", format(max(data$hour)), "UTC\n")

covariate_summary <- data |>
  summarise(
    mean_price = mean(yes_price),
    min_price = min(yes_price),
    max_price = max(yes_price),
    mean_uncertainty = mean(uncertainty),
    sd_uncertainty = sd(uncertainty),
    mean_price_change = mean(price_change),
    sd_price_change = sd(price_change),
    zero_price_change_share = mean(price_change == 0),
    correlation = cor(uncertainty, price_change)
  )

print(covariate_summary, width = Inf)

# Covariate plots

plot_data <- data |>
  select(
    hour,
    yes_price,
    uncertainty,
    price_change
  ) |>
  pivot_longer(
    cols = -hour,
    names_to = "variable",
    values_to = "value"
  ) |>
  mutate(
    variable = factor(
      variable,
      levels = c(
        "yes_price",
        "uncertainty",
        "price_change"
      ),
      labels = c(
        "Yes price",
        "Market uncertainty",
        "Lagged absolute price change"
      )
    )
  )

p_covariates <- ggplot(
  plot_data,
  aes(hour, value)
) +
  geom_line(
    color = "#4C78A8",
    linewidth = 0.4
  ) +
  facet_wrap(
    ~ variable,
    ncol = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank()
  )

print(p_covariates)

ggsave(
  file.path(output_dir, "covariates.png"),
  p_covariates,
  width = 9,
  height = 6,
  dpi = 300
)

# Standardisation

data <- data |>
  mutate(
    uncertainty_scaled = as.numeric(scale(uncertainty)),
    price_change_scaled = as.numeric(scale(price_change))
  )

# Model matrices

y <- data$volume_usd
grid <- final$grid

x0 <- data |>
  select(sin_hour, cos_hour, weekend) |>
  as.matrix()

z <- x0

x1 <- cbind(
  x0,
  uncertainty = data$uncertainty_scaled
)

x2 <- cbind(
  x0,
  price_change = data$price_change_scaled
)

x3 <- cbind(
  x0,
  uncertainty = data$uncertainty_scaled,
  price_change = data$price_change_scaled
)

# Starting values

start0 <- final$model$estimate

stopifnot(length(start0) == 12)

extend_start <- function(par, n_new) {
  
  c(
    par[1:8],
    rep(0, n_new),
    par[9:12]
  )
}

# Model fitting

fit_model <- function(start, x, model_name) {
  
  cat("\nFitting:", model_name, "\n")
  
  runtime <- system.time({
    
    fit <- nlm(
      f = nll_ssm_state_zero,
      p = start,
      y = y,
      x = x,
      z = z,
      grid = grid,
      hessian = TRUE,
      iterlim = 500
    )
    
  })
  
  cat("Convergence code:", fit$code, "\n")
  cat("Negative log-likelihood:", fit$minimum, "\n")
  cat("Runtime:", runtime["elapsed"], "seconds\n")
  
  fit$runtime <- unname(runtime["elapsed"])
  
  fit
}

model0 <- fit_model(
  start = start0,
  x = x0,
  model_name = "Current model"
)

model1 <- fit_model(
  start = extend_start(model0$estimate, 1),
  x = x1,
  model_name = "Market uncertainty"
)

model2 <- fit_model(
  start = extend_start(model0$estimate, 1),
  x = x2,
  model_name = "Absolute price change"
)

model3 <- fit_model(
  start = extend_start(model0$estimate, 2),
  x = x3,
  model_name = "Both covariates"
)

models <- list(
  "Current model" = model0,
  "Market uncertainty" = model1,
  "Absolute price change" = model2,
  "Both covariates" = model3
)

# Model comparison

comparison <- bind_rows(
  lapply(names(models), function(name) {
    
    fit <- models[[name]]
    
    k <- length(fit$estimate)
    loglik <- -fit$minimum
    
    tibble(
      model = name,
      n_parameters = k,
      logLik = loglik,
      AIC = -2 * loglik + 2 * k,
      BIC = -2 * loglik + log(length(y)) * k,
      convergence = fit$code,
      runtime = fit$runtime
    )
  })
) |>
  mutate(
    delta_AIC = AIC - min(AIC),
    delta_BIC = BIC - min(BIC),
    AIC_improvement = AIC[1] - AIC,
    BIC_improvement = BIC[1] - BIC
  )

print(comparison, width = Inf)

# Parameter estimates

extract_parameters <- function(fit, x, model_name) {
  
  parameter_names <- c(
    "alpha0",
    "mu",
    "log_sigma",
    "atanh_phi",
    "log_sigma_s",
    paste0("beta_", colnames(x)),
    paste0("alpha_", colnames(z)),
    "gamma_zero"
  )
  
  estimates <- fit$estimate
  
  se <- tryCatch({
    
    chol(fit$hessian)
    
    sqrt(diag(solve(fit$hessian)))
    
  }, error = function(e) {
    
    warning(
      paste("Hessian problem:", model_name)
    )
    
    rep(NA_real_, length(estimates))
  })
  
  tibble(
    model = model_name,
    parameter = parameter_names,
    estimate = estimates,
    std_error = se,
    z_value = estimates / se,
    p_value = 2 * pnorm(
      abs(estimates / se),
      lower.tail = FALSE
    ),
    lower_95 = estimates - 1.96 * se,
    upper_95 = estimates + 1.96 * se
  )
}

parameters <- bind_rows(
  extract_parameters(
    model0, x0, "Current model"
  ),
  extract_parameters(
    model1, x1, "Market uncertainty"
  ),
  extract_parameters(
    model2, x2, "Absolute price change"
  ),
  extract_parameters(
    model3, x3, "Both covariates"
  )
)

new_covariates <- parameters |>
  filter(
    parameter %in% c(
      "beta_uncertainty",
      "beta_price_change"
    )
  ) |>
  mutate(
    volume_change_pct = 100 * (exp(estimate) - 1),
    lower_pct = 100 * (exp(lower_95) - 1),
    upper_pct = 100 * (exp(upper_95) - 1)
  )

print(new_covariates, width = Inf)

# Latent parameters

latent_parameters <- bind_rows(
  lapply(names(models), function(name) {
    
    par <- models[[name]]$estimate
    
    tibble(
      model = name,
      sigma = exp(par[3]),
      phi = tanh(par[4]),
      sigma_s = exp(par[5]),
      gamma_zero = tail(par, 1)
    )
  })
)

print(latent_parameters, width = Inf)

# Save results

write_csv(
  data,
  file.path(output_dir, "data_covariates.csv")
)

write_csv(
  covariate_summary,
  file.path(output_dir, "covariate_summary.csv")
)

write_csv(
  comparison,
  file.path(output_dir, "comparison.csv")
)

write_csv(
  parameters,
  file.path(output_dir, "parameters.csv")
)

write_csv(
  new_covariates,
  file.path(output_dir, "new_covariates.csv")
)

write_csv(
  latent_parameters,
  file.path(output_dir, "latent_parameters.csv")
)

saveRDS(
  list(
    models = models,
    data = data,
    grid = grid,
    comparison = comparison,
    parameters = parameters,
    new_covariates = new_covariates,
    latent_parameters = latent_parameters,
    covariate_summary = covariate_summary
  ),
  file.path(output_dir, "results.rds")
)

cat("\nCovariate comparison completed.\n")


library(dplyr)
library(readr)
library(LaMa)

source("functions/ssm_functions.R")

output_dir <- "merz/results/covariate_comparison"

previous <- readRDS(
  file.path(output_dir, "results.rds")
)

data <- previous$data
grid <- previous$grid
models <- previous$models

y <- data$volume_usd

x <- as.matrix(
  data |> select(
    sin_hour,
    cos_hour,
    weekend,
    uncertainty_scaled
  )
)

colnames(x)[4] <- "uncertainty"

z <- as.matrix(
  data |> select(
    sin_hour,
    cos_hour,
    weekend
  )
)

D <- data$price_change_scaled

nll_ssm_latent_cov <- function(par, y, x, z, D, grid) {
  
  if (!all(is.finite(par))) return(1e12)
  
  alpha0 <- par[1]
  mu <- par[2]
  sigma <- exp(par[3])
  phi <- tanh(par[4])
  sigma_s <- exp(par[5])
  
  if (
    sigma < 0.01 ||
    sigma_s < 0.01 ||
    sigma_s > 5 ||
    abs(phi) > 0.999
  ) return(1e12)
  
  n_beta <- ncol(x)
  n_alpha <- ncol(z)
  
  beta <- par[5 + seq_len(n_beta)]
  alpha <- par[5 + n_beta + seq_len(n_alpha)]
  
  gamma_zero <- par[6 + n_beta + n_alpha]
  delta_price <- par[7 + n_beta + n_alpha]
  
  state_mean <- as.numeric(
    stats::filter(
      c(0, delta_price * D[-1]),
      filter = phi,
      method = "recursive",
      init = 0
    )
  )
  
  eta <- as.vector(mu + x %*% beta) + state_mean
  
  logit_pi <- as.vector(
    alpha0 + z %*% alpha
  ) + gamma_zero * state_mean
  
  nll <- tryCatch({
    
    gamma <- ar1_transition(
      phi = phi,
      sigma_s = sigma_s,
      grid = grid
    )
    
    delta <- LaMa::stationary(gamma)
    
    allprobs <- matrix(
      0,
      nrow = length(y),
      ncol = length(grid)
    )
    
    positive <- y > 0
    
    for (j in seq_along(grid)) {
      
      pi_zero <- plogis(
        logit_pi + gamma_zero * grid[j]
      )
      
      allprobs[!positive, j] <- pi_zero[!positive]
      
      allprobs[positive, j] <-
        (1 - pi_zero[positive]) *
        dlnorm(
          y[positive],
          meanlog = eta[positive] + grid[j],
          sdlog = sigma
        )
    }
    
    -LaMa::forward(
      delta = delta,
      Gamma = gamma,
      allprobs = allprobs
    )
    
  }, error = function(e) 1e12)
  
  if (!is.finite(nll)) return(1e12)
  
  nll
}

model1 <- models[["Market uncertainty"]]

start5 <- c(model1$estimate, 0)

nll_check <- nll_ssm_latent_cov(
  par = start5,
  y = y,
  x = x,
  z = z,
  D = D,
  grid = grid
)

cat("M1 negative log-likelihood:", model1$minimum, "\n")
cat("M5 at delta = 0:", nll_check, "\n")

stopifnot(
  abs(nll_check - model1$minimum) < 1e-4
)

cat("\nFitting M5...\n")

runtime5 <- system.time({
  
  model5 <- nlm(
    f = nll_ssm_latent_cov,
    p = start5,
    y = y,
    x = x,
    z = z,
    D = D,
    grid = grid,
    hessian = TRUE,
    iterlim = 500
  )
  
})

model5$runtime <- unname(runtime5["elapsed"])

cat("Convergence:", model5$code, "\n")
cat("Negative log-likelihood:", model5$minimum, "\n")
cat("Runtime:", model5$runtime, "seconds\n")

model_name <- "Uncertainty + latent price change"

models[[model_name]] <- model5

comparison <- bind_rows(
  lapply(names(models), function(name) {
    
    fit <- models[[name]]
    k <- length(fit$estimate)
    
    tibble(
      model = name,
      n_parameters = k,
      logLik = -fit$minimum,
      AIC = 2 * fit$minimum + 2 * k,
      BIC = 2 * fit$minimum + log(length(y)) * k,
      convergence = fit$code,
      runtime = fit$runtime
    )
  })
) |>
  mutate(
    delta_AIC = AIC - min(AIC),
    delta_BIC = BIC - min(BIC),
    AIC_improvement = first(AIC) - AIC,
    BIC_improvement = first(BIC) - BIC
  )

print(comparison, width = Inf)

parameter_names <- c(
  "alpha0",
  "mu",
  "log_sigma",
  "atanh_phi",
  "log_sigma_s",
  paste0("beta_", colnames(x)),
  paste0("alpha_", colnames(z)),
  "gamma_zero",
  "delta_price_change"
)

se <- tryCatch({
  
  chol(model5$hessian)
  
  sqrt(diag(solve(model5$hessian)))
  
}, error = function(e) {
  
  warning("Hessian problem in M5")
  
  rep(NA_real_, length(model5$estimate))
  
})

parameters5 <- tibble(
  model = model_name,
  parameter = parameter_names,
  estimate = model5$estimate,
  std_error = se,
  z_value = estimate / std_error,
  p_value = 2 * pnorm(
    abs(z_value),
    lower.tail = FALSE
  ),
  lower_95 = estimate - 1.96 * std_error,
  upper_95 = estimate + 1.96 * std_error
)

new_covariates5 <- parameters5 |>
  filter(
    parameter %in% c(
      "beta_uncertainty",
      "delta_price_change"
    )
  )

print(new_covariates5, width = Inf)

latent_parameters5 <- tibble(
  model = model_name,
  sigma = exp(model5$estimate[3]),
  phi = tanh(model5$estimate[4]),
  sigma_s = exp(model5$estimate[5]),
  gamma_zero = model5$estimate[13],
  delta_price_change = model5$estimate[14]
) |>
  mutate(
    half_life_hours = log(0.5) / log(phi)
  )

print(latent_parameters5, width = Inf)

write_csv(
  comparison,
  file.path(output_dir, "comparison_extended.csv")
)

write_csv(
  parameters5,
  file.path(output_dir, "parameters_m5.csv")
)

write_csv(
  new_covariates5,
  file.path(output_dir, "new_covariates_m5.csv")
)

write_csv(
  latent_parameters5,
  file.path(output_dir, "latent_parameters_m5.csv")
)

saveRDS(
  list(
    models = models,
    data = data,
    grid = grid,
    comparison = comparison,
    parameters_m5 = parameters5,
    new_covariates_m5 = new_covariates5,
    latent_parameters_m5 = latent_parameters5
  ),
  file.path(output_dir, "results_extended.rds")
)

cat("\nExtended covariate comparison completed.\n")