library(dplyr)
library(lubridate)

diagnostics <- readRDS(
  "results/outlier_detection/outlier_results.rds"
) |>
  as_tibble()

output_dir <- "results/outlier_detection/case_studies"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

start <- ymd_hms("2025-12-29 00:00:00", tz = "UTC")
end <- ymd_hms("2026-01-07 00:00:00", tz = "UTC")

event_date <- ymd_hms("2026-01-03 00:00:00", tz = "UTC")

venezuela <- diagnostics |>
  filter(hour >= start, hour < end) |>
  arrange(hour)

stopifnot(
  nrow(venezuela) > 0,
  all(c("q50", "q95", "q99", "q998", "q9994") %in%
        names(venezuela))
)

show_and_save <- function(filename, plot_fun,
                          width = 1100, height = 550) {
  
  plot_fun()
  
  png(
    file.path(output_dir, filename),
    width = width,
    height = height
  )
  
  plot_fun()
  dev.off()
}


# Trading volume and predictive quantiles
show_and_save("venezuela_predictive_quantiles.png", function() {
  
  plot(
    venezuela$hour,
    venezuela$volume_usd,
    type = "n",
    ylim = c(0, max(
      venezuela$volume_usd,
      venezuela$q998
    )),
    xlab = "Time (UTC)",
    ylab = "Trading Volume (USD)",
    main = "Observed and Predicted Trading Volume - Venezuela"
  )
  
  polygon(
    c(venezuela$hour, rev(venezuela$hour)),
    c(rep(0, nrow(venezuela)), rev(venezuela$q95)),
    col = adjustcolor("steelblue", alpha.f = 0.15),
    border = NA
  )
  
  lines(
    venezuela$hour,
    venezuela$q50,
    col = "steelblue",
    lwd = 2
  )
  
  lines(
    venezuela$hour,
    venezuela$q99,
    col = "orange",
    lty = 2,
    lwd = 2
  )
  
  lines(
    venezuela$hour,
    venezuela$q998,
    col = "red",
    lty = 2,
    lwd = 2
  )
  
  lines(
    venezuela$hour,
    venezuela$volume_usd,
    col = "black"
  )
  
  points(
    venezuela$hour,
    venezuela$volume_usd,
    pch = 16,
    cex = 0.5
  )
  
  abline(
    v = event_date,
    col = "grey40",
    lty = 3,
    lwd = 2
  )
  
  legend(
    "topleft",
    legend = c(
      "Observed volume",
      "Predictive median",
      "95% upper prediction bound",
      "99% quantile",
      "99.8% quantile",
      "Start of event date (UTC)"
    ),
    col = c(
      "black", "steelblue",
      adjustcolor("steelblue", alpha.f = 0.3),
      "orange", "red", "grey40"
    ),
    lty = c(1, 1, NA, 2, 2, 3),
    pch = c(16, NA, 15, NA, NA, NA),
    bty = "n"
  )
})


# Pseudo-residuals
show_and_save("venezuela_residuals.png", function() {
  
  plot(
    venezuela$hour,
    venezuela$residual,
    type = "o",
    pch = 16,
    cex = 0.5,
    ylim = range(
      venezuela$residual,
      qnorm(0.998),
      qnorm(0.99)
    ),
    xlab = "Time (UTC)",
    ylab = "Pseudo-Residual",
    main = "Pseudo-Residuals - Venezuela"
  )
  
  abline(h = 0, col = "grey50")
  
  abline(
    h = qnorm(0.99),
    col = "orange",
    lty = 2
  )
  
  abline(
    h = qnorm(0.998),
    col = "red",
    lty = 2
  )
  
  abline(
    v = event_date,
    col = "grey40",
    lty = 3,
    lwd = 2
  )
  
  legend(
    "topleft",
    legend = c(
      "Pseudo-residual",
      "99% quantile",
      "99.8% quantile",
      "Start of event date (UTC)"
    ),
    col = c("black", "orange", "red", "grey40"),
    lty = c(1, 2, 2, 3),
    bty = "n"
  )
})


# Daily summary
daily_summary <- venezuela |>
  mutate(date = as.Date(hour, tz = "UTC")) |>
  group_by(date) |>
  summarise(
    n_hours = n(),
    total_volume = sum(volume_usd),
    mean_volume = mean(volume_usd),
    max_volume = max(volume_usd),
    mean_predicted_median = mean(q50),
    mean_residual = mean(residual),
    max_residual = max(residual),
    max_pit = max(pit),
    above_q95 = sum(volume_usd > q95),
    above_q99 = sum(volume_usd > q99),
    above_q998 = sum(volume_usd > q998),
    .groups = "drop"
  )

cat("\nVenezuela: Daily Summary\n")
print(daily_summary, n = Inf, width = Inf)


# Most unusual observations
top_venezuela <- venezuela |>
  filter(volume_usd > 0) |>
  arrange(desc(pit)) |>
  select(
    hour,
    volume_usd,
    q50,
    q95,
    q99,
    q998,
    pi_zero,
    pit,
    residual,
    pit_positive,
    residual_positive
  ) |>
  slice_head(n = 15)

cat("\nVenezuela: Most Unusual Observations\n")
print(top_venezuela, n = Inf, width = Inf)


# Save results
write.csv(
  daily_summary,
  file.path(output_dir, "venezuela_daily_summary.csv"),
  row.names = FALSE
)

write.csv(
  top_venezuela,
  file.path(output_dir, "venezuela_top_observations.csv"),
  row.names = FALSE
)

saveRDS(
  venezuela,
  file.path(output_dir, "venezuela_results.rds")
)


# Collective anomaly detection

diagnostics <- readRDS(
  "results/diagnostics/residuals.rds"
) |>
  as_tibble() |>
  arrange(hour)

output_dir <- "results/collective_anomaly_detection"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  !anyNA(diagnostics$residual),
  all(as.numeric(diff(diagnostics$hour), units = "hours") == 1)
)

windows <- c(6, 12, 24, 48)
prob <- 0.998
threshold <- qnorm(prob)

# Rolling residual sums
for (k in windows) {
  
  diagnostics[[paste0("score_", k)]] <- as.numeric(
    stats::filter(
      diagnostics$residual,
      filter = rep(1 / sqrt(k), k),
      sides = 1
    )
  )
}

empirical_thresholds <- setNames(
  vapply(windows, function(k) {
    
    quantile(
      diagnostics[[paste0("score_", k)]],
      probs = prob,
      na.rm = TRUE,
      names = FALSE
    )
    
  }, numeric(1)),
  windows
)

for (k in windows) {
  
  diagnostics[[paste0("flagged_", k)]] <-
    diagnostics[[paste0("score_", k)]] >
    empirical_thresholds[as.character(k)]
}

event_date <- ymd_hms("2026-01-03 00:00:00", tz = "UTC")

start <- ymd_hms("2025-12-29 00:00:00", tz = "UTC")
end <- ymd_hms("2026-01-07 00:00:00", tz = "UTC")

venezuela <- diagnostics |>
  filter(hour >= start, hour < end)

show_and_save <- function(filename, plot_fun,
                          width = 1200, height = 1000) {
  
  plot_fun()
  
  png(
    file.path(output_dir, filename),
    width = width,
    height = height
  )
  
  plot_fun()
  dev.off()
}

# Rolling score plots
plot_scores <- function(dat, mark_event = FALSE) {
  
  old_par <- par(
    mfrow = c(4, 1),
    mar = c(3, 4, 3, 1),
    oma = c(2, 0, 0, 0)
  )
  
  on.exit(par(old_par))
  
  for (k in windows) {
    
    score <- dat[[paste0("score_", k)]]
    empirical <- empirical_thresholds[as.character(k)]
    
    plot(
      dat$hour,
      score,
      type = "l",
      ylim = range(
        c(score, threshold, empirical),
        na.rm = TRUE
      ),
      xlab = "",
      ylab = "Score",
      main = paste(k, "Hour Rolling Residual Sum")
    )
    
    abline(h = 0, col = "grey70")
    
    abline(
      h = threshold,
      col = "orange",
      lty = 2,
      lwd = 1.5
    )
    
    abline(
      h = empirical,
      col = "red",
      lty = 2,
      lwd = 1.5
    )
    
    flagged <- which(score > empirical)
    
    points(
      dat$hour[flagged],
      score[flagged],
      col = "red",
      pch = 16,
      cex = 0.7
    )
    
    if (mark_event) {
      
      abline(
        v = event_date,
        col = "steelblue",
        lty = 3,
        lwd = 2
      )
    }
    
    if (k == windows[1]) {
      
      legend(
        "topleft",
        legend = c(
          "Theoretical threshold",
          "Empirical threshold"
        ),
        col = c("orange", "red"),
        lty = 2,
        bty = "n",
        cex = 0.8
      )
    }
  }
  
  mtext("Time (UTC)", side = 1, outer = TRUE)
}

show_and_save("rolling_scores_full.png", function() {
  
  plot_scores(diagnostics)
})

show_and_save("rolling_scores_venezuela.png", function() {
  
  plot_scores(venezuela, mark_event = TRUE)
})

# Score summary
score_summary <- bind_rows(
  lapply(windows, function(k) {
    
    score <- diagnostics[[paste0("score_", k)]]
    empirical <- empirical_thresholds[as.character(k)]
    
    tibble(
      window = k,
      mean_score = mean(score, na.rm = TRUE),
      sd_score = sd(score, na.rm = TRUE),
      max_score = max(score, na.rm = TRUE),
      theoretical_threshold = threshold,
      empirical_threshold = empirical,
      n_theoretical = sum(score > threshold, na.rm = TRUE),
      n_empirical = sum(score > empirical, na.rm = TRUE),
      share_theoretical = mean(score > threshold, na.rm = TRUE),
      share_empirical = mean(score > empirical, na.rm = TRUE)
    )
  })
)

cat("\nRolling Score Summary\n")
print(score_summary, width = Inf)

# Venezuela summary
venezuela_summary <- bind_rows(
  lapply(windows, function(k) {
    
    score <- venezuela[[paste0("score_", k)]]
    full_score <- diagnostics[[paste0("score_", k)]]
    empirical <- empirical_thresholds[as.character(k)]
    
    idx <- which.max(score)
    
    tibble(
      window = k,
      max_score = score[idx],
      peak_hour = venezuela$hour[idx],
      n_theoretical = sum(score > threshold, na.rm = TRUE),
      n_empirical = sum(score > empirical, na.rm = TRUE),
      empirical_percentile = mean(
        full_score <= score[idx], na.rm = TRUE
      )
    )
  })
)

cat("\nVenezuela Summary\n")
print(venezuela_summary, width = Inf)

# Most unusual windows
top_windows <- bind_rows(
  lapply(windows, function(k) {
    
    diagnostics |>
      transmute(
        window = k,
        start_hour = hour - hours(k - 1),
        end_hour = hour,
        score = .data[[paste0("score_", k)]]
      ) |>
      filter(!is.na(score)) |>
      arrange(desc(score)) |>
      slice_head(n = 10)
  })
)

cat("\nMost Unusual Windows\n")
print(top_windows, n = Inf, width = Inf)

# Anomaly episodes
extract_episodes <- function(k) {
  
  empirical <- empirical_thresholds[as.character(k)]
  
  flagged_windows <- diagnostics |>
    transmute(
      start_hour = hour - hours(k - 1),
      end_hour = hour,
      score = .data[[paste0("score_", k)]]
    ) |>
    filter(!is.na(score), score > empirical) |>
    arrange(start_hour)
  
  if (nrow(flagged_windows) == 0) {
    return(tibble())
  }
  
  flagged_windows <- flagged_windows |>
    mutate(
      previous_end = lag(
        cummax(as.numeric(end_hour))
      ),
      new_episode = is.na(previous_end) |
        as.numeric(start_hour) > previous_end + 3600,
      episode_id = cumsum(new_episode)
    )
  
  flagged_windows |>
    group_by(episode_id) |>
    summarise(
      window = k,
      episode_start = min(start_hour),
      episode_end = max(end_hour),
      duration_hours = as.numeric(
        difftime(
          episode_end,
          episode_start,
          units = "hours"
        )
      ) + 1,
      first_flag = min(end_hour),
      last_flag = max(end_hour),
      peak_hour = end_hour[which.max(score)],
      max_score = max(score),
      n_flagged_windows = n(),
      empirical_threshold = empirical,
      .groups = "drop"
    ) |>
    select(-episode_id)
}

episodes <- bind_rows(
  lapply(windows, extract_episodes)
) |>
  group_by(window) |>
  arrange(desc(max_score), .by_group = TRUE) |>
  mutate(rank = row_number()) |>
  ungroup() |>
  select(
    window,
    rank,
    episode_start,
    episode_end,
    duration_hours,
    first_flag,
    last_flag,
    peak_hour,
    max_score,
    n_flagged_windows,
    empirical_threshold
  )

cat("\nAnomaly Episodes\n")
print(episodes, n = Inf, width = Inf)

episode_summary <- episodes |>
  group_by(window) |>
  summarise(
    n_episodes = n(),
    mean_duration = mean(duration_hours),
    max_duration = max(duration_hours),
    .groups = "drop"
  )

cat("\nEpisode Summary\n")
print(episode_summary, width = Inf)

# Trading volume within episodes
episode_details <- bind_rows(
  lapply(seq_len(nrow(episodes)), function(i) {
    
    ep <- episodes[i, ]
    
    dat <- diagnostics |>
      filter(
        hour >= ep$episode_start,
        hour <= ep$episode_end
      )
    
    tibble(
      window = ep$window,
      rank = ep$rank,
      episode_start = ep$episode_start,
      episode_end = ep$episode_end,
      duration_hours = ep$duration_hours,
      peak_hour = ep$peak_hour,
      max_score = ep$max_score,
      total_volume = sum(dat$volume_usd),
      mean_volume = mean(dat$volume_usd),
      max_volume = max(dat$volume_usd),
      mean_residual = mean(dat$residual),
      max_residual = max(dat$residual),
      n_point_outliers = sum(dat$residual > threshold)
    )
  })
)

cat("\nAnomaly Episode Details\n")
print(episode_details, n = Inf, width = Inf)

# Save results
write.csv(
  score_summary,
  file.path(output_dir, "rolling_score_summary.csv"),
  row.names = FALSE
)

write.csv(
  venezuela_summary,
  file.path(output_dir, "venezuela_summary.csv"),
  row.names = FALSE
)

write.csv(
  top_windows,
  file.path(output_dir, "top_windows.csv"),
  row.names = FALSE
)

write.csv(
  episodes,
  file.path(output_dir, "anomaly_episodes.csv"),
  row.names = FALSE
)

write.csv(
  episode_summary,
  file.path(output_dir, "episode_summary.csv"),
  row.names = FALSE
)

write.csv(
  episode_details,
  file.path(output_dir, "anomaly_episode_details.csv"),
  row.names = FALSE
)

saveRDS(
  diagnostics,
  file.path(output_dir, "collective_anomaly_results.rds")
)