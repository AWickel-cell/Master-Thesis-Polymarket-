library(dplyr)
library(ggplot2)
library(LaMa)

source("functions/ssm_functions.R")

# Load final model and previous latent state results
final <- readRDS("results/final_model/results.rds")
latent <- readRDS("results/latent_state/results.rds")

mod <- final$model
model_data <- final$data
grid <- final$grid

y <- model_data$volume_usd
x <- as.matrix(model_data[c("sin_hour", "cos_hour", "weekend")])
z <- x

# Check alignment
stopifnot(
  nrow(latent$plot_data) == nrow(model_data),
  all(latent$plot_data$hour == model_data$hour),
  all(diff(model_data$hour) > 0)
)

# Load previously calculated smoothed latent states
smoothed_state <- latent$plot_data$latent_state

# Model parameters
par <- mod$estimate

mu <- par[2]
sigma <- exp(par[3])
phi <- tanh(par[4])
sigma_s <- exp(par[5])

beta <- par[6:8]
alpha <- par[9:11]
gamma_zero <- par[12]

eta <- as.vector(mu + x %*% beta)
logit_pi <- as.vector(par[1] + z %*% alpha)

# Transition and observation probabilities
Gamma <- ar1_transition(phi, sigma_s, grid)
delta <- LaMa::stationary(Gamma)

n <- length(y)
m <- length(grid)

allprobs <- matrix(0, n, m)
positive <- y > 0

for (j in seq_along(grid)) {
  
  pi_zero <- plogis(logit_pi + gamma_zero * grid[j])
  
  allprobs[!positive, j] <- pi_zero[!positive]
  
  allprobs[positive, j] <- (1 - pi_zero[positive]) *
    dlnorm(
      y[positive],
      meanlog = eta[positive] + grid[j],
      sdlog = sigma
    )
}

# Initialize predicted and filtered probabilities
predicted_probs <- matrix(NA_real_, n, m)
filtered_probs <- matrix(NA_real_, n, m)

# Forward algorithm
for (t in seq_len(n)) {
  
  # Prediction based on previous observations
  if (t == 1) {
    predicted_probs[t, ] <- delta
  } else {
    predicted_probs[t, ] <-
      filtered_probs[t - 1, ] %*% Gamma
  }
  
  # Update using current observation
  weights <- predicted_probs[t, ] * allprobs[t, ]
  
  # Normalize probabilities
  normalizer <- sum(weights)
  
  if (!is.finite(normalizer) || normalizer <= 0) {
    stop("Invalid filtering probabilities at t = ", t)
  }
  
  filtered_probs[t, ] <- weights / normalizer
}

# Expected latent states
predicted_state <- as.vector(predicted_probs %*% grid)
filtered_state <- as.vector(filtered_probs %*% grid)

# Combine results
plot_data <- data.frame(
  hour = model_data$hour,
  volume_usd = y,
  predicted_state = predicted_state,
  filtered_state = filtered_state,
  smoothed_state = smoothed_state
)

# Check probability normalization
summary(rowSums(predicted_probs))
summary(rowSums(filtered_probs))

# Compare final filtered and smoothed states
cat("Final filtered state:", filtered_state[n], "\n")
cat("Final smoothed state:", smoothed_state[n], "\n")
cat(
  "Absolute difference:",
  abs(filtered_state[n] - smoothed_state[n]),
  "\n"
)

# Summary of latent states
summary(
  plot_data[, c(
    "predicted_state",
    "filtered_state",
    "smoothed_state"
  )]
)

# Plot filtered and smoothed states over the full period
p_full <- ggplot(plot_data, aes(x = hour)) +
  geom_line(
    aes(y = filtered_state, color = "Filtered"),
    linewidth = 0.4,
    alpha = 0.8
  ) +
  geom_line(
    aes(y = smoothed_state, color = "Smoothed"),
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = 0,
    color = "grey75",
    linewidth = 0.3
  ) +
  scale_color_manual(
    values = c(
      "Smoothed" = "steelblue",
      "Filtered" = "darkorange"
    )
  ) +
  scale_x_datetime(
    date_breaks = "2 months",
    date_labels = "%b %Y",
    timezone = "UTC"
  ) +
  labs(
    title = "Filtered and smoothed latent states",
    x = "Time (UTC)",
    y = "Estimated latent state",
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    plot.title = element_text(face = "bold")
  )

print(p_full)

# Load preliminary Venezuela event date
event_date <- latent$events$date[
  latent$events$event == "Venezuela strike"
]

stopifnot(length(event_date) == 1, !is.na(event_date))

# Select seven days before and after the event
window_days <- 7

venezuela_data <- plot_data %>%
  filter(
    hour >= event_date - window_days * 24 * 3600,
    hour <= event_date + window_days * 24 * 3600
  )

# Plot filtered and smoothed states around the Venezuela strike
p_venezuela <- ggplot(venezuela_data, aes(x = hour)) +
  geom_line(
    aes(y = smoothed_state, color = "Smoothed"),
    linewidth = 0.8
  ) +
  geom_line(
    aes(y = filtered_state, color = "Filtered"),
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = event_date,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_hline(
    yintercept = 0,
    color = "grey75",
    linewidth = 0.3
  ) +
  scale_color_manual(
    values = c(
      "Smoothed" = "steelblue",
      "Filtered" = "darkorange"
    )
  ) +
  scale_x_datetime(
    date_breaks = "2 days",
    date_labels = "%d %b",
    timezone = "UTC"
  ) +
  labs(
    title = "Latent states around the Venezuela strike",
    x = "Time",
    y = "Estimated latent state",
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    plot.title = element_text(face = "bold")
  )

print(p_venezuela)

# Plot observed trading volume around the Venezuela strike
p_volume <- ggplot(
  venezuela_data,
  aes(x = hour, y = volume_usd)
) +
  geom_col(
    fill = "steelblue",
    width = 3600,
    position = position_nudge(x = 1800)
  ) +
  geom_vline(
    xintercept = event_date,
    linetype = "dashed",
    color = "grey40"
  ) +
  scale_x_datetime(
    date_breaks = "2 days",
    date_labels = "%d %b",
    timezone = "UTC"
  ) +
  labs(
    title = "Trading volume around the Venezuela strike",
    x = "Time",
    y = "Hourly trading volume (USD)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    plot.title = element_text(face = "bold")
  )

print(p_volume)

# Create output directory
dir.create(
  "results/latent_state_filtering",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save plots
ggsave(
  "results/latent_state_filtering/states_full.png",
  p_full,
  width = 13,
  height = 5.5,
  dpi = 300
)

ggsave(
  "results/latent_state_filtering/venezuela_states.png",
  p_venezuela,
  width = 11,
  height = 5,
  dpi = 300
)

ggsave(
  "results/latent_state_filtering/venezuela_volume.png",
  p_volume,
  width = 11,
  height = 5,
  dpi = 300
)

# Save results
saveRDS(
  list(
    plot_data = plot_data,
    predicted_probs = predicted_probs,
    filtered_probs = filtered_probs,
    venezuela_data = venezuela_data,
    event_date = event_date
  ),
  "results/latent_state_filtering/results.rds"
)