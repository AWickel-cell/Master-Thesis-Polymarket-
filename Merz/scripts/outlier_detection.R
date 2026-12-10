library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(readr)
library(scales)

residuals <- readRDS(
  "merz/results/diagnostics/residuals.rds"
) |>
  arrange(hour)

output_dir <- "merz/results/outlier_detection"
collective_dir <- "merz/results/collective_anomaly_detection"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(collective_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(
  theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
)

outlier_colors <- c(
  "Normal" = "grey65",
  "Outlier" = "#E69F00",
  "Extreme outlier" = "#B2182B"
)

stopifnot(
  !anyNA(residuals$residual),
  !anyDuplicated(residuals$hour),
  all(as.numeric(diff(residuals$hour), units = "hours") == 1)
)

# Point outlier detection

outlier_results <- residuals |>
  mutate(
    flagged = volume_usd > 0 & pit > 0.998,
    extreme = volume_usd > 0 & pit > 0.9994,
    flagged_positive = volume_usd > 0 & pit_positive > 0.998,
    extreme_positive = volume_usd > 0 & pit_positive > 0.9994,
    outlier_group = case_when(
      extreme ~ "Extreme outlier",
      flagged ~ "Outlier",
      TRUE ~ "Normal"
    )
  )

outlier_summary <- outlier_results |>
  summarise(
    n_observations = n(),
    n_positive = sum(volume_usd > 0),
    n_flagged = sum(flagged),
    n_extreme = sum(extreme),
    n_flagged_positive = sum(flagged_positive),
    n_extreme_positive = sum(extreme_positive),
    n_flagged_both = sum(flagged & flagged_positive),
    n_flagged_full_only = sum(flagged & !flagged_positive),
    n_flagged_positive_only = sum(!flagged & flagged_positive)
  )

print(outlier_summary, width = Inf)

outliers_full <- outlier_results |>
  filter(flagged) |>
  arrange(desc(residual))

outliers_positive <- outlier_results |>
  filter(flagged_positive) |>
  arrange(desc(residual_positive))

print(
  outliers_full |>
    select(
      hour, volume_usd, residual,
      pit, q998, q9994, extreme
    ),
  n = Inf,
  width = Inf
)

# Point outlier plots

p_outliers <- outlier_results |>
  filter(volume_usd > 0) |>
  ggplot(aes(hour, volume_usd)) +
  geom_point(
    color = "grey65",
    alpha = 0.5,
    size = 0.8
  ) +
  geom_point(
    data = outliers_full,
    aes(color = outlier_group),
    size = 2.2
  ) +
  scale_color_manual(values = outlier_colors) +
  scale_y_log10(labels = label_dollar()) +
  labs(
    title = "Point outliers",
    x = NULL,
    y = "Trading volume (log scale)",
    color = NULL
  )

print(p_outliers)

ggsave(
  file.path(output_dir, "point_outliers.png"),
  p_outliers,
  width = 10,
  height = 4,
  dpi = 300
)

p_residuals <- ggplot(
  outlier_results,
  aes(hour, residual)
) +
  geom_line(
    color = "grey45",
    linewidth = 0.3
  ) +
  geom_hline(
    yintercept = qnorm(0.998),
    color = "#E69F00",
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = qnorm(0.9994),
    color = "#B2182B",
    linetype = "dashed"
  ) +
  geom_point(
    data = outliers_full,
    aes(color = outlier_group),
    size = 2
  ) +
  scale_color_manual(values = outlier_colors) +
  labs(
    title = "Pseudo-residuals and outlier thresholds",
    x = NULL,
    y = "Pseudo-residual",
    color = NULL
  )

print(p_residuals)

ggsave(
  file.path(output_dir, "residual_outliers.png"),
  p_residuals,
  width = 10,
  height = 4,
  dpi = 300
)

qq_data <- outlier_results |>
  arrange(residual) |>
  mutate(
    theoretical = qnorm(ppoints(n()))
  )

p_qq <- ggplot(
  qq_data,
  aes(theoretical, residual)
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(
    aes(color = outlier_group),
    size = 1.2
  ) +
  scale_color_manual(values = outlier_colors) +
  labs(
    title = "QQ-plot with identified outliers",
    x = "Theoretical quantiles",
    y = "Empirical quantiles",
    color = NULL
  )

print(p_qq)

ggsave(
  file.path(output_dir, "qq_outliers.png"),
  p_qq,
  width = 6,
  height = 5,
  dpi = 300
)

# Save point outlier results

write_csv(
  outlier_summary,
  file.path(output_dir, "outlier_summary.csv")
)

write_csv(
  outliers_full,
  file.path(output_dir, "outliers_full.csv")
)

write_csv(
  outliers_positive,
  file.path(output_dir, "outliers_positive.csv")
)

saveRDS(
  outlier_results,
  file.path(output_dir, "outlier_results.rds")
)

# Collective anomaly detection

window_lengths <- c(6, 12, 24, 48)

rolling_scores <- bind_rows(
  lapply(window_lengths, function(k) {
    
    score <- as.numeric(
      stats::filter(
        outlier_results$residual,
        rep(1 / sqrt(k), k),
        sides = 1
      )
    )
    
    empirical_threshold <- quantile(
      score,
      probs = 0.998,
      na.rm = TRUE,
      names = FALSE
    )
    
    tibble(
      hour = outlier_results$hour,
      window = k,
      score = score,
      theoretical_threshold = qnorm(0.998),
      empirical_threshold = empirical_threshold,
      flagged_theoretical = score > qnorm(0.998),
      flagged_empirical = score > empirical_threshold
    )
  })
)

rolling_score_summary <- rolling_scores |>
  group_by(window) |>
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score = sd(score, na.rm = TRUE),
    max_score = max(score, na.rm = TRUE),
    n_exceedances = sum(
      flagged_theoretical,
      na.rm = TRUE
    ),
    empirical_q998 = first(empirical_threshold),
    n_empirical_exceedances = sum(
      flagged_empirical,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(rolling_score_summary, width = Inf)

# Rolling score plots

p_rolling <- rolling_scores |>
  mutate(
    window = factor(
      window,
      levels = window_lengths,
      labels = paste(window_lengths, "hours")
    )
  ) |>
  ggplot(aes(hour, score)) +
  geom_line(
    linewidth = 0.35,
    color = "grey35",
    na.rm = TRUE
  ) +
  geom_hline(
    aes(yintercept = empirical_threshold),
    color = "#B2182B",
    linetype = "dashed"
  ) +
  geom_point(
    data = function(x) {
      x |> filter(flagged_empirical)
    },
    color = "#B2182B",
    size = 1.5
  ) +
  facet_wrap(
    ~ window,
    ncol = 1
  ) +
  labs(
    title = "Collective anomaly detection",
    x = NULL,
    y = "Rolling score"
  )

print(p_rolling)

ggsave(
  file.path(collective_dir, "rolling_scores.png"),
  p_rolling,
  width = 10,
  height = 8,
  dpi = 300
)

# Identify anomaly episodes

identify_episodes <- function(k) {
  
  flagged_windows <- rolling_scores |>
    filter(
      window == k,
      flagged_empirical
    ) |>
    arrange(hour) |>
    mutate(
      window_start = hour - hours(k - 1),
      window_end = hour
    )
  
  if (nrow(flagged_windows) == 0) {
    return(tibble())
  }
  
  flagged_windows |>
    mutate(
      new_episode = coalesce(
        window_start > lag(window_end) + hours(1),
        TRUE
      ),
      episode_id = cumsum(new_episode)
    ) |>
    group_by(episode_id) |>
    summarise(
      window = k,
      episode_start = min(window_start),
      episode_end = max(window_end),
      duration_hours = as.numeric(
        difftime(
          episode_end,
          episode_start,
          units = "hours"
        )
      ) + 1,
      first_flag = min(hour),
      last_flag = max(hour),
      peak_hour = hour[which.max(score)],
      max_score = max(score),
      n_flagged_windows = n(),
      empirical_threshold = first(empirical_threshold),
      .groups = "drop"
    ) |>
    arrange(desc(max_score)) |>
    mutate(rank = row_number()) |>
    select(
      window,
      rank,
      everything(),
      -episode_id
    )
}

anomaly_episodes <- bind_rows(
  lapply(window_lengths, identify_episodes)
)

episode_summary <- anomaly_episodes |>
  group_by(window) |>
  summarise(
    n_episodes = n(),
    mean_duration = mean(duration_hours),
    max_duration = max(duration_hours),
    max_score = max(max_score),
    .groups = "drop"
  )

print(episode_summary, width = Inf)

# Episode details

anomaly_episode_details <- bind_rows(
  lapply(seq_len(nrow(anomaly_episodes)), function(i) {
    
    episode <- anomaly_episodes[i, ]
    
    episode_data <- outlier_results |>
      filter(
        hour >= episode$episode_start,
        hour <= episode$episode_end
      )
    
    episode |>
      mutate(
        total_volume = sum(episode_data$volume_usd),
        mean_volume = mean(episode_data$volume_usd),
        max_volume = max(episode_data$volume_usd),
        n_positive_hours = sum(
          episode_data$volume_usd > 0
        ),
        n_point_outliers = sum(episode_data$flagged),
        n_extreme_outliers = sum(episode_data$extreme)
      )
  })
)

print(
  anomaly_episode_details |>
    select(
      window,
      rank,
      episode_start,
      episode_end,
      duration_hours,
      max_score,
      total_volume,
      n_point_outliers
    ),
  n = Inf,
  width = Inf
)

# Strongest rolling windows

top_windows <- rolling_scores |>
  filter(!is.na(score)) |>
  group_by(window) |>
  slice_max(
    order_by = score,
    n = 10,
    with_ties = FALSE
  ) |>
  arrange(window, desc(score)) |>
  ungroup() |>
  mutate(
    window_start = hour - hours(window - 1),
    window_end = hour
  )

# Episode plot

p_episodes <- ggplot(
  anomaly_episode_details,
  aes(
    x = episode_start,
    xend = episode_end + hours(1),
    y = factor(window),
    yend = factor(window),
    color = max_score
  )
) +
  geom_segment(linewidth = 4) +
  scale_color_viridis_c() +
  labs(
    title = "Identified anomaly episodes",
    x = NULL,
    y = "Window length (hours)",
    color = "Maximum score"
  )

print(p_episodes)

ggsave(
  file.path(collective_dir, "anomaly_episodes.png"),
  p_episodes,
  width = 10,
  height = 4,
  dpi = 300
)

# Save collective anomaly results

write_csv(
  rolling_score_summary,
  file.path(collective_dir, "rolling_score_summary.csv")
)

write_csv(
  top_windows,
  file.path(collective_dir, "top_windows.csv")
)

write_csv(
  anomaly_episodes,
  file.path(collective_dir, "anomaly_episodes.csv")
)

write_csv(
  episode_summary,
  file.path(collective_dir, "episode_summary.csv")
)

write_csv(
  anomaly_episode_details,
  file.path(collective_dir, "anomaly_episode_details.csv")
)

saveRDS(
  list(
    rolling_scores = rolling_scores,
    rolling_score_summary = rolling_score_summary,
    top_windows = top_windows,
    anomaly_episodes = anomaly_episodes,
    episode_summary = episode_summary,
    anomaly_episode_details = anomaly_episode_details
  ),
  file.path(collective_dir, "collective_anomaly_results.rds")
)

cat("\nOutlier and collective anomaly detection completed.\n")