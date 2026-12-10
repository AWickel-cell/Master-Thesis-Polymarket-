library(dplyr)
library(readr)

source("functions/ssm_functions.R")

# Load model comparison
previous <- readRDS(
  "merz/results/model_comparison/results.rds"
)

model_data <- previous$data
grid <- previous$grid

mod_final <- previous$models[["Final SSM with state-dependent zeros"]]

y <- model_data$volume_usd

x <- as.matrix(
  model_data[c("sin_hour", "cos_hour", "weekend")]
)

z <- x

stopifnot(
  length(mod_final$estimate) == 12,
  length(y) == nrow(x),
  length(y) == nrow(z)
)

# Model summary
comparison <- data.frame(
  model = "State-dependent zero SSM without price",
  loglik = -mod_final$minimum,
  parameters = length(mod_final$estimate),
  aic = 2 * mod_final$minimum +
    2 * length(mod_final$estimate),
  bic = 2 * mod_final$minimum +
    log(length(y)) * length(mod_final$estimate),
  convergence = mod_final$code
)

cat("Hours:", length(y), "\n")
cat("Zero share:", round(mean(y == 0), 4), "\n")

print(comparison)

# Model parameters
par_hat <- mod_final$estimate

parameters <- data.frame(
  parameter = c(
    "alpha_0",
    "mu",
    "sigma",
    "phi",
    "sigma_s",
    "beta_sin",
    "beta_cos",
    "beta_weekend",
    "alpha_sin",
    "alpha_cos",
    "alpha_weekend",
    "gamma_zero"
  ),
  estimate = c(
    par_hat[1:2],
    exp(par_hat[3]),
    tanh(par_hat[4]),
    exp(par_hat[5]),
    par_hat[6:12]
  )
)

print(parameters)

# Save final model
dir.create(
  "merz/results/final_model",
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  parameters,
  "merz/results/final_model/parameters.csv"
)

saveRDS(
  list(
    model = mod_final,
    data = model_data,
    grid = grid,
    comparison = comparison
  ),
  "merz/results/final_model/results.rds"
)