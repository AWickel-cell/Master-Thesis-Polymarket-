library(dplyr)
library(readr)
library(ggplot2)
library(LaMa)


predict_distributions <- function(model_results) {
  
  model_name <- model_results$best_model
  
  if (is.na(model_name)) {
    stop("No successfully fitted model available.")
  }
  
  normalize_weights <- function(weights, tolerance = 1e-12) {
    
    if (any(!is.finite(weights))) {
      stop("Non-finite state probabilities.")
    }
    
    if (any(weights < -tolerance)) {
      stop("Substantially negative state probabilities.")
    }
    
    weights <- pmax(weights, 0)
    total <- sum(weights)
    
    if (!is.finite(total) || total <= 0) {
      stop("Invalid sum of state probabilities.")
    }
    
    weights / total
  }
  
  par <- model_results$model$estimate
  data <- model_results$data
  
  y <- data$volume_usd
  n <- length(y)
  
  latent <- model_name %in% c("M2", "M3", "M4", "M5")
  
  grid <- if (latent) model_results$grid else 0
  m <- length(grid)
  
  sigma <- exp(par[["log_sigma"]])
  
  eta <- rep(par[["mu"]], n)
  logit_pi <- rep(par[["alpha0"]], n)
  
  beta_names <- grep("^beta_", names(par), value = TRUE)
  alpha_names <- grep("^alpha_", names(par), value = TRUE)
  
  for (name in beta_names) {
    
    variable <- sub("^beta_", "", name)
    
    if (variable == "uncertainty") {
      variable <- "uncertainty_scaled"
    }
    
    eta <- eta + par[[name]] * data[[variable]]
  }
  
  for (name in alpha_names) {
    
    variable <- sub("^alpha_", "", name)
    
    logit_pi <- logit_pi + par[[name]] * data[[variable]]
  }
  
  gamma_zero <- if ("gamma_zero" %in% names(par)) {
    par[["gamma_zero"]]
  } else 0
  
  stopifnot(
    all(is.finite(y)),
    all(y >= 0),
    all(is.finite(eta)),
    all(is.finite(logit_pi)),
    is.finite(sigma),
    sigma > 0
  )
  
  if (latent) {
    
    phi <- tanh(par[["atanh_phi"]])
    sigma_s <- exp(par[["log_sigma_s"]])
    
    transition <- ar1_transition(
      phi = phi,
      sigma_s = sigma_s,
      grid = grid
    )
    
    stopifnot(
      all(is.finite(transition)),
      all(transition >= 0),
      max(abs(rowSums(transition) - 1)) < 1e-10
    )
    
    weights <- normalize_weights(
      as.numeric(LaMa::stationary(transition))
    )
    
    stationary_error <- max(
      abs(as.numeric(weights %*% transition) - weights)
    )
    
    if (stationary_error > 1e-10) {
      stop("Invalid stationary distribution.")
    }
    
  } else {
    
    transition <- matrix(1, 1, 1)
    weights <- 1
  }
  
  predicted_weights <- matrix(NA_real_, n, m)
  filtered_weights <- matrix(NA_real_, n, m)
  zero_probabilities <- matrix(NA_real_, n, m)
  
  for (t in seq_len(n)) {
    
    predicted_weights[t, ] <- weights
    
    state_logit <- logit_pi[t] + gamma_zero * grid
    
    zero_probabilities[t, ] <- plogis(state_logit)
    
    log_density <- if (y[t] == 0) {
      
      plogis(state_logit, log.p = TRUE)
      
    } else {
      
      plogis(
        state_logit,
        lower.tail = FALSE,
        log.p = TRUE
      ) +
        dlnorm(
          y[t],
          meanlog = eta[t] + grid,
          sdlog = sigma,
          log = TRUE
        )
    }
    
    log_weights <- log(weights) + log_density
    
    if (anyNA(log_weights) ||
        !any(is.finite(log_weights))) {
      stop("Filtering failed at observation ", t)
    }
    
    updated <- normalize_weights(
      exp(log_weights - max(log_weights))
    )
    
    filtered_weights[t, ] <- updated
    
    weights <- normalize_weights(
      as.numeric(updated %*% transition)
    )
  }
  
  list(
    data = data,
    grid = grid,
    sigma = sigma,
    eta = eta,
    predicted_weights = predicted_weights,
    filtered_weights = filtered_weights,
    zero_probabilities = zero_probabilities
  )
}


predictive_quantile <- function(prob, weights, pi_state,
                                meanlog, sigma) {
  
  p_zero <- sum(weights * pi_state)
  
  if (prob <= p_zero) {
    return(0)
  }
  
  positive_weights <- weights * (1 - pi_state)
  
  cdf <- function(log_q) {
    
    p_zero +
      sum(
        positive_weights *
          pnorm(log_q, meanlog, sigma)
      ) - prob
  }
  
  log_quantile <- uniroot(
    cdf,
    interval = c(
      min(meanlog) - 12 * sigma,
      max(meanlog) + 12 * sigma
    )
  )$root
  
  exp(log_quantile)
}


run_diagnostics <- function(model_results, results_dir,
                            seed = 123) {
  
  diagnostics_dir <- file.path(results_dir, "diagnostics")
  
  dir.create(
    diagnostics_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  predictions <- predict_distributions(model_results)
  
  data <- predictions$data
  grid <- predictions$grid
  sigma <- predictions$sigma
  eta <- predictions$eta
  
  y <- data$volume_usd
  n <- length(y)
  
  pit <- rep(NA_real_, n)
  pit_positive <- rep(NA_real_, n)
  pi_zero <- rep(NA_real_, n)
  zero_residual <- rep(NA_real_, n)
  
  probabilities <- c(0.50, 0.95, 0.99, 0.998, 0.9994)
  
  quantiles <- matrix(
    NA_real_,
    nrow = n,
    ncol = length(probabilities)
  )
  
  colnames(quantiles) <- c(
    "q50", "q95", "q99", "q998", "q9994"
  )
  
  set.seed(seed)
  
  for (t in seq_len(n)) {
    
    weights <- predictions$predicted_weights[t, ]
    pi_state <- predictions$zero_probabilities[t, ]
    
    meanlog <- eta[t] + grid
    
    pi_zero[t] <- sum(weights * pi_state)
    
    positive_weights <- weights * (1 - pi_state)
    
    zero_residual[t] <- if (y[t] == 0) {
      runif(1, 0, pi_zero[t])
    } else {
      runif(1, pi_zero[t], 1)
    }
    
    if (y[t] == 0) {
      
      pit[t] <- runif(1, 0, pi_zero[t])
      
    } else {
      
      positive_cdf <- sum(
        positive_weights *
          plnorm(y[t], meanlog, sigma)
      )
      
      pit[t] <- pi_zero[t] + positive_cdf
      
      pit_positive[t] <- positive_cdf /
        sum(positive_weights)
    }
    
    quantiles[t, ] <- vapply(
      probabilities,
      predictive_quantile,
      numeric(1),
      weights = weights,
      pi_state = pi_state,
      meanlog = meanlog,
      sigma = sigma
    )
  }
  
  to_residual <- function(p) {
    qnorm(pmin(pmax(p, 1e-10), 1 - 1e-10))
  }
  
  residuals <- tibble(
    hour = data$hour,
    volume_usd = y,
    residual = to_residual(pit),
    zero_residual = to_residual(zero_residual),
    pi_zero = pi_zero,
    pit = pit,
    pit_positive = pit_positive,
    residual_positive = to_residual(pit_positive)
  ) |>
    bind_cols(as_tibble(quantiles))
  
  diagnostic_summary <- residuals |>
    summarise(
      n_observations = n(),
      n_positive = sum(volume_usd > 0),
      observed_zero_share = mean(volume_usd == 0),
      predicted_zero_share = mean(pi_zero),
      residual_mean = mean(residual),
      residual_sd = sd(residual),
      positive_residual_mean = mean(
        residual_positive, na.rm = TRUE
      ),
      positive_residual_sd = sd(
        residual_positive, na.rm = TRUE
      )
    )
  
  zero_calibration <- residuals |>
    mutate(
      probability_group = ntile(pi_zero, 10)
    ) |>
    group_by(probability_group) |>
    summarise(
      n = n(),
      predicted = mean(pi_zero),
      observed = mean(volume_usd == 0),
      .groups = "drop"
    )
  
  saveRDS(
    residuals,
    file.path(diagnostics_dir, "residuals.rds")
  )
  
  write_csv(
    diagnostic_summary,
    file.path(diagnostics_dir, "diagnostic_summary.csv")
  )
  
  write_csv(
    zero_calibration,
    file.path(diagnostics_dir, "zero_calibration.csv")
  )
  
  plot_diagnostics(
    residuals,
    zero_calibration,
    diagnostics_dir
  )
  
  print(diagnostic_summary, width = Inf)
  
  cat("\nDiagnostics complete\n")
  
  list(
    residuals = residuals,
    summary = diagnostic_summary,
    zero_calibration = zero_calibration
  )
}


plot_diagnostics <- function(residuals, zero_calibration,
                             diagnostics_dir) {
  
  theme_set(theme_minimal(base_size = 12))
  
  residual_types <- c(
    "residual",
    "residual_positive",
    "zero_residual"
  )
  
  for (variable in residual_types) {
    
    values <- residuals[[variable]]
    values <- values[is.finite(values)]
    
    if (length(values) < 2) next
    
    qq_plot <- ggplot(
      tibble(value = values),
      aes(sample = value)
    ) +
      stat_qq(size = 1, alpha = 0.6) +
      stat_qq_line(color = "#4C78A8") +
      labs(
        title = "Normal Q-Q Plot",
        x = "Theoretical quantiles",
        y = "Empirical quantiles"
      )
    
    ggsave(
      file.path(
        diagnostics_dir,
        paste0(variable, "_qq.png")
      ),
      qq_plot,
      width = 6,
      height = 4,
      dpi = 300
    )
    
    if (sd(values) > 0) {
      
      acf_result <- acf(
        values,
        lag.max = min(72, length(values) - 1),
        plot = FALSE
      )
      
      acf_data <- tibble(
        lag = as.numeric(acf_result$lag),
        acf = as.numeric(acf_result$acf)
      ) |>
        filter(lag > 0)
      
      bound <- qnorm(0.975) / sqrt(length(values))
      
      acf_plot <- ggplot(acf_data, aes(lag, acf)) +
        geom_segment(
          aes(xend = lag, yend = 0),
          color = "#4C78A8"
        ) +
        geom_hline(yintercept = 0) +
        geom_hline(
          yintercept = c(-bound, bound),
          linetype = "dashed"
        ) +
        labs(
          title = "Residual Autocorrelation",
          x = "Lag",
          y = "ACF"
        )
      
      ggsave(
        file.path(
          diagnostics_dir,
          paste0(variable, "_acf.png")
        ),
        acf_plot,
        width = 7,
        height = 4,
        dpi = 300
      )
    }
    
    time_plot <- ggplot(
      residuals,
      aes(hour, .data[[variable]])
    ) +
      geom_point(size = 0.7, alpha = 0.5) +
      geom_hline(
        yintercept = 0,
        color = "#4C78A8"
      ) +
      labs(
        title = "Pseudo-Residuals over Time",
        x = NULL,
        y = "Pseudo-residual"
      )
    
    ggsave(
      file.path(
        diagnostics_dir,
        paste0(variable, "_time_series.png")
      ),
      time_plot,
      width = 9,
      height = 4,
      dpi = 300
    )
  }
  
  calibration_plot <- ggplot(
    zero_calibration,
    aes(predicted, observed)
  ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed"
    ) +
    geom_point(
      color = "#4C78A8",
      size = 2.5
    ) +
    coord_equal() +
    labs(
      title = "Zero Probability Calibration",
      x = "Predicted zero probability",
      y = "Observed zero frequency"
    )
  
  ggsave(
    file.path(diagnostics_dir, "zero_calibration.png"),
    calibration_plot,
    width = 5,
    height = 5,
    dpi = 300
  )
}