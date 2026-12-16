library(dplyr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(readr)

run_eda <- function(prepared, results_dir) {
  
  data <- prepared$data
  
  eda_dir <- file.path(results_dir, "eda")
  
  dir.create(
    eda_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  theme_set(theme_minimal(base_size = 12))
  
  # Descriptive statistics
  
  positive_volume <- data$volume_usd[
    data$volume_usd > 0
  ]
  
  eda_summary <- tibble(
    n_observations = nrow(data),
    n_positive = length(positive_volume),
    n_zero = sum(data$volume_usd == 0),
    zero_share = mean(data$volume_usd == 0),
    total_volume = sum(data$volume_usd),
    mean_volume = mean(data$volume_usd),
    median_volume = median(data$volume_usd),
    sd_volume = sd(data$volume_usd),
    mean_positive = mean(positive_volume),
    median_positive = median(positive_volume),
    max_volume = max(data$volume_usd)
  )
  
  write_csv(
    eda_summary,
    file.path(eda_dir, "eda_summary.csv")
  )
  
  # Trading volume over time
  
  plot_volume <- data |>
    mutate(
      volume_plot = if_else(
        volume_usd > 0,
        volume_usd,
        NA_real_
      )
    ) |>
    ggplot(aes(x = hour, y = volume_plot)) +
    geom_line(
      color = "#4C78A8",
      linewidth = 0.3,
      na.rm = TRUE
    ) +
    scale_y_log10() +
    labs(
      x = NULL,
      y = "Trading volume (USD, log scale)",
      title = "Hourly trading volume"
    )
  
  ggsave(
    file.path(eda_dir, "volume_time_series.png"),
    plot_volume,
    width = 10,
    height = 4,
    dpi = 300
  )
  
  # Distribution of positive trading volume
  
  plot_distribution <- data |>
    filter(volume_usd > 0) |>
    ggplot(aes(x = volume_usd)) +
    geom_histogram(
      bins = 50,
      fill = "#4C78A8",
      color = "white"
    ) +
    scale_x_log10() +
    labs(
      x = "Positive trading volume (USD, log scale)",
      y = "Frequency",
      title = "Distribution of positive trading volume"
    )
  
  ggsave(
    file.path(eda_dir, "volume_distribution.png"),
    plot_distribution,
    width = 7,
    height = 4,
    dpi = 300
  )
  
  # Autocorrelation
  
  if (nrow(data) > 1 &&
      is.finite(sd(data$volume_usd)) &&
      sd(data$volume_usd) > 0) {
    
    png(
      file.path(eda_dir, "volume_acf.png"),
      width = 2100,
      height = 1200,
      res = 300
    )
    
    acf(
      data$volume_usd,
      lag.max = min(72, nrow(data) - 1),
      main = "ACF of hourly trading volume"
    )
    
    dev.off()
  }
  
  # Intraday patterns
  
  hourly_summary <- data |>
    group_by(hour_of_day) |>
    summarise(
      n = n(),
      mean_volume = mean(volume_usd),
      median_volume = median(volume_usd),
      zero_share = mean(volume_usd == 0),
      .groups = "drop"
    )
  
  plot_hourly <- ggplot(
    hourly_summary,
    aes(x = hour_of_day, y = mean_volume)
  ) +
    geom_line(color = "#4C78A8") +
    geom_point(color = "#4C78A8") +
    scale_x_continuous(breaks = seq(0, 23, 3)) +
    labs(
      x = "Hour of day (UTC)",
      y = "Mean trading volume (USD)",
      title = "Intraday trading patterns"
    )
  
  ggsave(
    file.path(eda_dir, "intraday_patterns.png"),
    plot_hourly,
    width = 7,
    height = 4,
    dpi = 300
  )
  
  # Weekly patterns
  
  weekday_summary <- data |>
    mutate(
      weekday = wday(
        hour,
        label = TRUE,
        abbr = TRUE,
        week_start = 1,
        locale = "C"
      )
    ) |>
    group_by(weekday) |>
    summarise(
      n = n(),
      mean_volume = mean(volume_usd),
      median_volume = median(volume_usd),
      zero_share = mean(volume_usd == 0),
      .groups = "drop"
    )
  
  plot_weekday <- ggplot(
    weekday_summary,
    aes(x = weekday, y = mean_volume)
  ) +
    geom_col(fill = "#4C78A8") +
    labs(
      x = NULL,
      y = "Mean trading volume (USD)",
      title = "Weekly trading patterns"
    )
  
  ggsave(
    file.path(eda_dir, "weekly_patterns.png"),
    plot_weekday,
    width = 7,
    height = 4,
    dpi = 300
  )
  
  # Market uncertainty
  
  if (any(is.finite(data$uncertainty))) {
    
    plot_uncertainty <- ggplot(
      data,
      aes(x = hour, y = uncertainty)
    ) +
      geom_line(
        color = "#4C78A8",
        linewidth = 0.4,
        na.rm = TRUE
      ) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(
        x = NULL,
        y = "Market uncertainty",
        title = "Market uncertainty over time"
      )
    
    ggsave(
      file.path(eda_dir, "market_uncertainty.png"),
      plot_uncertainty,
      width = 10,
      height = 4,
      dpi = 300
    )
  }
  
  # Save results
  
  write_csv(
    hourly_summary,
    file.path(eda_dir, "hourly_summary.csv")
  )
  
  write_csv(
    weekday_summary,
    file.path(eda_dir, "weekday_summary.csv")
  )
  
  eda_results <- list(
    summary = eda_summary,
    hourly_summary = hourly_summary,
    weekday_summary = weekday_summary
  )
  
  saveRDS(
    eda_results,
    file.path(eda_dir, "eda_results.rds")
  )
  
  print(eda_summary, width = Inf)
  
  cat("EDA complete\n")
  
  return(eda_results)
}