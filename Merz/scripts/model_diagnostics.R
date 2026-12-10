library(dplyr)
library(lubridate)
library(ggplot2)
library(LaMa)
library(readr)

source("functions/ssm_functions.R")

fit <- readRDS("merz/results/final_model/results.rds")

model_data <- fit$data
grid <- fit$grid
par_hat <- fit$model$estimate

y <- model_data$volume_usd
n <- length(y)
m <- length(grid)

x <- as.matrix(
  model_data[c("sin_hour", "cos_hour", "weekend")]
)

z <- x

mu <- par_hat[2]
sigma <- exp(par_hat[3])
phi <- tanh(par_hat[4])
sigma_s <- exp(par_hat[5])
gamma_zero <- par_hat[12]

eta <- as.vector(mu + x %*% par_hat[6:8])
logit_pi <- as.vector(par_hat[1] + z %*% par_hat[9:11])

Gamma <- ar1_transition(
  phi = phi,
  sigma_s = sigma_s,
  grid = grid
)

delta <- as.numeric(LaMa::stationary(Gamma))

stopifnot(
  length(par_hat) == 12,
  length(delta) == m,
  all(dim(Gamma) == c(m, m)),
  all(abs(rowSums(Gamma) - 1) < 1e-8),
  all(y >= 0),
  !anyNA(y)
)

set.seed(123)

pit <- rep(NA_real_, n)
pit_positive <- rep(NA_real_, n)
pi_zero <- rep(NA_real_, n)

probs <- c(0.5, 0.95, 0.99, 0.998, 0.9994)

predictive_quantiles <- matrix(
  NA_real_,
  nrow = n,
  ncol = length(probs)
)

colnames(predictive_quantiles) <- c(
  "q50", "q95", "q99", "q998", "q9994"
)

predicted <- delta

# One-step-ahead predictive distributions

for (t in seq_len(n)) {
  
  pi_state <- plogis(
    logit_pi[t] + gamma_zero * grid
  )
  
  meanlog_state <- eta[t] + grid
  
  pred_zero <- sum(predicted * pi_state)
  
  pi_zero[t] <- pred_zero
  
  positive_weights <- predicted * (1 - pi_state)
  
  predictive_cdf <- function(value) {
    
    pred_zero + sum(
      positive_weights *
        plnorm(
          value,
          meanlog = meanlog_state,
          sdlog = sigma
        )
    )
  }
  
  if (y[t] == 0) {
    
    pit[t] <- runif(1, 0, pred_zero)
    
    likelihood <- pi_state
    
  } else {
    
    positive_cdf <- sum(
      positive_weights *
        plnorm(
          y[t],
          meanlog = meanlog_state,
          sdlog = sigma
        )
    )
    
    pit[t] <- pred_zero + positive_cdf
    
    pit_positive[t] <- positive_cdf /
      sum(positive_weights)
    
    likelihood <- (1 - pi_state) *
      dlnorm(
        y[t],
        meanlog = meanlog_state,
        sdlog = sigma
      )
  }
  
  for (j in seq_along(probs)) {
    
    p <- probs[j]
    
    if (p <= pred_zero) {
      
      predictive_quantiles[t, j] <- 0
      
    } else {
      
      upper <- exp(
        max(meanlog_state) +
          sigma * qnorm(p)
      )
      
      predictive_quantiles[t, j] <- uniroot(
        function(value) predictive_cdf(value) - p,
        interval = c(0, upper),
        extendInt = "upX"
      )$root
    }
  }
  
  filtered <- predicted * likelihood
  filtered <- filtered / sum(filtered)
  
  predicted <- as.numeric(filtered %*% Gamma)
}

# Pseudo-residuals

clip <- function(p) {
  pmin(pmax(p, 1e-10), 1 - 1e-10)
}

residual <- qnorm(clip(pit))

residual_positive <- qnorm(
  clip(pit_positive)
)

zero_residual <- (
  as.integer(y == 0) - pi_zero
) / sqrt(pi_zero * (1 - pi_zero))

residuals <- tibble(
  hour = model_data$hour,
  volume_usd = y,
  residual = residual,
  zero_residual = zero_residual,
  pi_zero = pi_zero,
  pit = pit,
  pit_positive = pit_positive,
  residual_positive = residual_positive
) |>
  bind_cols(
    as_tibble(predictive_quantiles)
  )

positive_residuals <- residuals |>
  filter(volume_usd > 0)

# Diagnostic summary

diagnostic_summary <- tibble(
  n_observations = n,
  n_positive = sum(y > 0),
  observed_zero_share = mean(y == 0),
  predicted_zero_share = mean(pi_zero),
  residual_mean = mean(residual),
  residual_sd = sd(residual),
  positive_residual_mean = mean(
    residual_positive,
    na.rm = TRUE
  ),
  positive_residual_sd = sd(
    residual_positive,
    na.rm = TRUE
  )
)

print(diagnostic_summary, width = Inf)

output_dir <- "merz/results/diagnostics"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Full predictive residuals

plot_residual_diagnostics <- function() {
  
  old_par <- par(mfrow = c(2, 2))
  on.exit(par(old_par))
  
  hist(
    residual,
    breaks = 40,
    probability = TRUE,
    main = "Pseudo-residuals",
    xlab = "Residual",
    col = "grey80",
    border = "white"
  )
  
  curve(
    dnorm(x),
    add = TRUE,
    col = "red",
    lwd = 2
  )
  
  qqnorm(
    residual,
    main = "Normal QQ-plot",
    pch = 16,
    cex = 0.5
  )
  
  qqline(residual, col = "red", lwd = 2)
  
  acf(
    residual,
    lag.max = 72,
    main = "ACF of pseudo-residuals"
  )
  
  plot(
    model_data$hour,
    residual,
    type = "l",
    main = "Pseudo-residuals over time",
    xlab = "",
    ylab = "Residual"
  )
  
  abline(h = 0, col = "red")
}

plot_residual_diagnostics()

png(
  file.path(output_dir, "residual_diagnostics.png"),
  width = 1800,
  height = 1400,
  res = 180
)

plot_residual_diagnostics()

dev.off()

# Conditional positive residuals

plot_positive_diagnostics <- function() {
  
  old_par <- par(mfrow = c(2, 2))
  on.exit(par(old_par))
  
  hist(
    positive_residuals$residual_positive,
    breaks = 40,
    probability = TRUE,
    main = "Conditional positive residuals",
    xlab = "Residual",
    col = "grey80",
    border = "white"
  )
  
  curve(
    dnorm(x),
    add = TRUE,
    col = "red",
    lwd = 2
  )
  
  qqnorm(
    positive_residuals$residual_positive,
    main = "Normal QQ-plot",
    pch = 16,
    cex = 0.5
  )
  
  qqline(
    positive_residuals$residual_positive,
    col = "red",
    lwd = 2
  )
  
  plot(
    positive_residuals$hour,
    positive_residuals$residual_positive,
    type = "p",
    pch = 16,
    cex = 0.4,
    main = "Positive residuals over time",
    xlab = "",
    ylab = "Residual"
  )
  
  abline(h = 0, col = "red")
  
  acf(
    zero_residual,
    lag.max = 72,
    main = "ACF of zero residuals"
  )
}

plot_positive_diagnostics()

png(
  file.path(
    output_dir,
    "positive_residual_diagnostics.png"
  ),
  width = 1800,
  height = 1400,
  res = 180
)

plot_positive_diagnostics()

dev.off()

# Zero probability calibration

zero_calibration <- residuals |>
  mutate(
    hour_of_day = lubridate::hour(hour),
    day_type = if_else(
      wday(hour, week_start = 1) >= 6,
      "Weekend",
      "Weekday"
    )
  ) |>
  group_by(day_type, hour_of_day) |>
  summarise(
    observed = mean(volume_usd == 0),
    predicted = mean(pi_zero),
    .groups = "drop"
  )

p_zero <- ggplot(
  zero_calibration,
  aes(hour_of_day)
) +
  geom_line(
    aes(y = observed, color = "Observed"),
    linewidth = 0.8
  ) +
  geom_point(
    aes(y = observed, color = "Observed"),
    size = 1.5
  ) +
  geom_line(
    aes(y = predicted, color = "Predicted"),
    linewidth = 0.8
  ) +
  facet_wrap(~ day_type) +
  scale_color_manual(
    values = c(
      "Observed" = "black",
      "Predicted" = "#2166AC"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 23, by = 4)
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    x = "Hour of day (UTC)",
    y = "Zero probability",
    color = NULL
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

print(p_zero)

ggsave(
  file.path(output_dir, "zero_calibration.png"),
  p_zero,
  width = 8,
  height = 4,
  dpi = 300
)

# Save results

saveRDS(
  residuals,
  file.path(output_dir, "residuals.rds")
)

write_csv(
  diagnostic_summary,
  file.path(output_dir, "diagnostic_summary.csv")
)

write_csv(
  zero_calibration,
  file.path(output_dir, "zero_calibration.csv")
)

cat("\nDiagnostics completed.\n")