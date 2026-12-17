library(dplyr)
library(readr)
library(ggplot2)
library(zoo)


detect_point_outliers <- function(residuals,
                                  threshold = 0.998,
                                  extreme_threshold = 0.9994) {
  
  residuals |>
    mutate(
      flagged = volume_usd > 0 & pit > threshold,
      extreme = volume_usd > 0 & pit > extreme_threshold,
      flagged_positive = coalesce(
        pit_positive > threshold, FALSE
      ),
      extreme_positive = coalesce(
        pit_positive > extreme_threshold, FALSE
      )
    )
}


calculate_rolling_scores <- function(residuals,
                                     windows = c(6, 12, 24, 48),
                                     threshold = 0.998) {
  
  bind_rows(lapply(windows, function(k) {
    
    if (nrow(residuals) < k) return(NULL)
    
    score <- zoo::rollapplyr(
      residuals$residual,
      width = k,
      FUN = function(x) sum(x) / sqrt(k),
      fill = NA_real_
    )
    
    empirical_threshold <- as.numeric(
      quantile(score, threshold, na.rm = TRUE)
    )
    
    tibble(
      window = k,
      start_time = residuals$hour - (k - 1) * 3600,
      end_time = residuals$hour,
      score = score,
      theoretical_threshold = qnorm(threshold),
      empirical_threshold = empirical_threshold,
      flagged_theoretical = score > qnorm(threshold),
      flagged_empirical = score > empirical_threshold
    ) |>
      filter(is.finite(score))
  }))
}


identify_anomaly_episodes <- function(rolling_scores,
                                      residuals) {
  
  episodes <- rolling_scores |>
    filter(flagged_empirical) |>
    group_by(window) |>
    arrange(start_time, .by_group = TRUE) |>
    mutate(
      previous_end = lag(
        cummax(as.numeric(end_time))
      ),
      new_episode = is.na(previous_end) |
        as.numeric(start_time) > previous_end + 3600,
      episode_id = cumsum(new_episode)
    ) |>
    group_by(window, episode_id) |>
    summarise(
      peak_time = end_time[which.max(score)],
      start_time = min(start_time),
      end_time = max(end_time),
      max_score = max(score),
      n_flagged_windows = n(),
      .groups = "drop"
    ) |>
    mutate(
      duration_hours = as.numeric(
        difftime(end_time, start_time, units = "hours")
      ) + 1
    )
  
  if (nrow(episodes) == 0) {
    
    episodes$total_volume <- numeric(0)
    episodes$mean_volume <- numeric(0)
    episodes$max_volume <- numeric(0)
    episodes$n_point_outliers <- integer(0)
    episodes$n_extreme_outliers <- integer(0)
    
    return(episodes)
  }
  
  episode_details <- bind_rows(
    lapply(seq_len(nrow(episodes)), function(i) {
      
      episode_data <- residuals |>
        filter(
          hour >= episodes$start_time[i],
          hour <= episodes$end_time[i]
        )
      
      tibble(
        total_volume = sum(episode_data$volume_usd),
        mean_volume = mean(episode_data$volume_usd),
        max_volume = max(episode_data$volume_usd),
        n_point_outliers = sum(episode_data$flagged),
        n_extreme_outliers = sum(episode_data$extreme)
      )
    })
  )
  
  bind_cols(episodes, episode_details) |>
    arrange(window, desc(max_score))
}


plot_outliers <- function(residuals, rolling_scores,
                          output_dir) {
  
  theme_set(theme_minimal(base_size = 12))
  
  point_plot <- ggplot(
    residuals,
    aes(hour, residual)
  ) +
    geom_point(
      color = "grey50",
      size = 0.8,
      alpha = 0.6
    ) +
    geom_point(
      data = filter(residuals, flagged & !extreme),
      color = "#E69F00",
      size = 1.8
    ) +
    geom_point(
      data = filter(residuals, extreme),
      color = "#D55E00",
      size = 2
    ) +
    geom_hline(
      yintercept = qnorm(0.998),
      linetype = "dashed",
      color = "#E69F00"
    ) +
    geom_hline(
      yintercept = qnorm(0.9994),
      linetype = "dashed",
      color = "#D55E00"
    ) +
    labs(
      title = "Point Outlier Detection",
      x = NULL,
      y = "Pseudo-residual"
    )
  
  ggsave(
    file.path(output_dir, "point_outliers.png"),
    point_plot,
    width = 10,
    height = 4,
    dpi = 300
  )
  
  volume_plot <- ggplot(
    residuals,
    aes(hour, volume_usd)
  ) +
    geom_point(
      data = filter(residuals, volume_usd > 0),
      color = "grey50",
      size = 0.7,
      alpha = 0.5
    ) +
    geom_line(
      aes(y = ifelse(q998 > 0, q998, NA_real_)),
      color = "#E69F00",
      linewidth = 0.5,
      na.rm = TRUE
    ) +
    geom_line(
      aes(y = ifelse(q9994 > 0, q9994, NA_real_)),
      color = "#D55E00",
      linewidth = 0.5,
      na.rm = TRUE
    ) +
    geom_point(
      data = filter(residuals, flagged & !extreme),
      color = "#E69F00",
      size = 1.8
    ) +
    geom_point(
      data = filter(residuals, extreme),
      color = "#D55E00",
      size = 2
    ) +
    scale_y_log10() +
    labs(
      title = "Trading Volume and Predictive Thresholds",
      x = NULL,
      y = "Trading volume (USD, log scale)"
    )
  
  ggsave(
    file.path(output_dir, "volume_outliers.png"),
    volume_plot,
    width = 10,
    height = 5,
    dpi = 300
  )
  
  threshold_data <- rolling_scores |>
    distinct(
      window,
      theoretical_threshold,
      empirical_threshold
    )
  
  rolling_plot <- ggplot(
    rolling_scores,
    aes(end_time, score)
  ) +
    geom_line(
      color = "#4C78A8",
      linewidth = 0.4
    ) +
    geom_hline(
      data = threshold_data,
      aes(yintercept = theoretical_threshold),
      linetype = "dotted"
    ) +
    geom_hline(
      data = threshold_data,
      aes(yintercept = empirical_threshold),
      color = "#D55E00",
      linetype = "dashed"
    ) +
    geom_point(
      data = filter(rolling_scores, flagged_empirical),
      color = "#D55E00",
      size = 1.2
    ) +
    facet_wrap(
      ~ window,
      ncol = 1,
      scales = "free_y",
      labeller = label_both
    ) +
    labs(
      title = "Collective Anomaly Detection",
      x = NULL,
      y = "Rolling score"
    )
  
  ggsave(
    file.path(output_dir, "rolling_scores.png"),
    rolling_plot,
    width = 10,
    height = 9,
    dpi = 300
  )
}


run_outlier_detection <- function(diagnostics, results_dir) {
  
  output_dir <- file.path(
    results_dir,
    "outlier_detection"
  )
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  residuals <- diagnostics$residuals |>
    arrange(hour)
  
  stopifnot(
    nrow(residuals) >= 6,
    all(is.finite(residuals$residual)),
    all(diff(as.numeric(residuals$hour)) == 3600)
  )
  
  residuals <- detect_point_outliers(residuals)
  
  point_summary <- residuals |>
    summarise(
      n_observations = n(),
      n_positive = sum(volume_usd > 0),
      n_flagged = sum(flagged),
      n_extreme = sum(extreme),
      n_flagged_positive = sum(flagged_positive),
      n_extreme_positive = sum(extreme_positive),
      n_flagged_both = sum(flagged & flagged_positive),
      n_flagged_full_only = sum(
        flagged & !flagged_positive
      ),
      n_flagged_positive_only = sum(
        flagged_positive & !flagged
      )
    )
  
  point_outliers <- residuals |>
    filter(flagged | flagged_positive) |>
    arrange(desc(residual))
  
  rolling_scores <- calculate_rolling_scores(residuals)
  
  rolling_summary <- rolling_scores |>
    group_by(window) |>
    summarise(
      n_windows = n(),
      mean_score = mean(score),
      sd_score = sd(score),
      max_score = max(score),
      theoretical_threshold = first(theoretical_threshold),
      empirical_threshold = first(empirical_threshold),
      n_flagged_theoretical = sum(flagged_theoretical),
      n_flagged_empirical = sum(flagged_empirical),
      .groups = "drop"
    )
  
  anomaly_episodes <- identify_anomaly_episodes(
    rolling_scores,
    residuals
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
  
  write_csv(
    point_summary,
    file.path(output_dir, "point_summary.csv")
  )
  
  write_csv(
    point_outliers,
    file.path(output_dir, "point_outliers.csv")
  )
  
  write_csv(
    rolling_summary,
    file.path(output_dir, "rolling_summary.csv")
  )
  
  write_csv(
    rolling_scores,
    file.path(output_dir, "rolling_scores.csv")
  )
  
  write_csv(
    anomaly_episodes,
    file.path(output_dir, "anomaly_episodes.csv")
  )
  
  write_csv(
    episode_summary,
    file.path(output_dir, "episode_summary.csv")
  )
  
  outlier_results <- list(
    residuals = residuals,
    point_summary = point_summary,
    point_outliers = point_outliers,
    rolling_scores = rolling_scores,
    rolling_summary = rolling_summary,
    anomaly_episodes = anomaly_episodes,
    episode_summary = episode_summary
  )
  
  saveRDS(
    outlier_results,
    file.path(output_dir, "results.rds")
  )
  
  plot_outliers(
    residuals,
    rolling_scores,
    output_dir
  )
  
  cat("\nPoint Outlier Detection:\n\n")
  print(point_summary, width = Inf)
  
  cat("\nCollective Anomaly Detection:\n\n")
  print(rolling_summary, width = Inf)
  
  cat("\nAnomaly Episodes:\n\n")
  print(episode_summary, width = Inf)
  
  cat("\nOutlier detection complete\n")
  
  outlier_results
}