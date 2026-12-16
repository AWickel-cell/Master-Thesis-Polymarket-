library(dplyr)
library(tidyr)
library(lubridate)
library(readr)

add_market_covariates <- function(prepared, data_dir) {
  
  trades <- prepared$trades
  data <- prepared$data
  
  # Construct hourly Yes prices
  
  hourly_prices <- trades |>
    mutate(
      yes_price = case_when(
        outcome == "Yes" ~ price,
        outcome == "No"  ~ 1 - price,
        TRUE ~ NA_real_
      )
    )
  
  if (anyNA(hourly_prices$yes_price)) {
    
    warning(
      "Market uncertainty unavailable: unsupported outcomes."
    )
    
    data$yes_price <- NA_real_
    data$uncertainty <- NA_real_
    data$uncertainty_scaled <- NA_real_
    
  } else {
    
    hourly_prices <- hourly_prices |>
      arrange(datetime) |>
      group_by(hour) |>
      summarise(
        yes_price = last(yes_price),
        .groups = "drop"
      )
    
    # Carry forward the last observed price
    
    data <- data |>
      arrange(hour) |>
      left_join(hourly_prices, by = "hour") |>
      fill(yes_price, .direction = "down") |>
      mutate(
        lag_price = lag(yes_price),
        uncertainty = 4 * lag_price * (1 - lag_price)
      )
    
    # Standardize market uncertainty
    
    uncertainty_sd <- sd(
      data$uncertainty,
      na.rm = TRUE
    )
    
    if (is.finite(uncertainty_sd) &&
        uncertainty_sd > 0) {
      
      data$uncertainty_scaled <- as.numeric(
        scale(data$uncertainty)
      )
      
    } else {
      
      warning(
        "Market uncertainty has insufficient variation."
      )
      
      data$uncertainty_scaled <- NA_real_
    }
  }
  
  # Covariate summary
  
  covariate_summary <- tibble(
    n_observations = nrow(data),
    n_missing_uncertainty = sum(
      is.na(data$uncertainty)
    ),
    mean_uncertainty = if (
      all(is.na(data$uncertainty))
    ) NA_real_ else mean(
      data$uncertainty, na.rm = TRUE
    ),
    sd_uncertainty = sd(
      data$uncertainty, na.rm = TRUE
    ),
    uncertainty_available = any(
      is.finite(data$uncertainty_scaled)
    )
  )
  
  write_csv(
    data,
    file.path(data_dir, "model_data.csv")
  )
  
  write_csv(
    covariate_summary,
    file.path(data_dir, "covariate_summary.csv")
  )
  
  print(covariate_summary, width = Inf)
  
  prepared$data <- data
  prepared$covariate_summary <- covariate_summary
  
  return(prepared)
}