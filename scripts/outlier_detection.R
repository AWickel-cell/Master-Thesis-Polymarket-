library(dplyr)
library(lubridate)

diagnostics <- readRDS("results/diagnostics/residuals.rds") |>
  as_tibble()

output_dir <- "results/outlier_detection"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Outlier thresholds
threshold <- 0.998
threshold_extreme <- 0.9994

diagnostics <- diagnostics |>
  mutate(
    flagged = volume_usd > 0 & pit > threshold,
    extreme = volume_usd > 0 & pit > threshold_extreme,
    flagged_positive = !is.na(pit_positive) &
      pit_positive > threshold,
    extreme_positive = !is.na(pit_positive) &
      pit_positive > threshold_extreme
  )

# Outlier summary
summary_outliers <- diagnostics |>
  summarise(
    n_observations = n(),
    n_positive = sum(volume_usd > 0),
    n_flagged = sum(flagged),
    n_extreme = sum(extreme),
    n_flagged_positive = sum(flagged_positive),
    n_extreme_positive = sum(extreme_positive),
    n_flagged_both = sum(flagged & flagged_positive),
    n_flagged_full_only = sum(flagged & !flagged_positive),
    n_flagged_positive_only = sum(flagged_positive & !flagged)
  )

print(summary_outliers, width = Inf)

cat("\nExpected exceedances under the model\n")

cat("Full distribution:",
    round(nrow(diagnostics) * (1 - threshold), 2), "\n")

cat("Positive distribution:",
    round(sum(diagnostics$volume_usd > 0) *
            (1 - threshold), 2), "\n")


# Flagged observations
outliers_full <- diagnostics |>
  filter(flagged) |>
  arrange(desc(pit)) |>
  select(
    hour,
    volume_usd,
    pi_zero,
    pit,
    residual,
    pit_positive,
    residual_positive,
    extreme,
    flagged_positive
  )

outliers_positive <- diagnostics |>
  filter(flagged_positive) |>
  arrange(desc(pit_positive)) |>
  select(
    hour,
    volume_usd,
    pi_zero,
    pit,
    residual,
    pit_positive,
    residual_positive,
    extreme_positive,
    flagged
  )

cat("\nFlagged Observations: Full Distribution\n")
print(outliers_full, n = Inf, width = Inf)

cat("\nFlagged Observations: Positive Volume\n")
print(outliers_positive, n = Inf, width = Inf)


# Save plots
show_and_save <- function(filename, plot_fun,
                          width = 900, height = 550) {
  
  plot_fun()
  
  png(
    file.path(output_dir, filename),
    width = width,
    height = height
  )
  
  plot_fun()
  dev.off()
}


# Q-Q plots
plot_qq <- function(residuals, flagged, extreme, title) {
  
  valid <- is.finite(residuals)
  
  residuals <- residuals[valid]
  flagged <- flagged[valid]
  extreme <- extreme[valid]
  
  idx <- order(residuals)
  
  empirical <- residuals[idx]
  theoretical <- qnorm(ppoints(length(empirical)))
  
  flagged <- flagged[idx]
  extreme <- extreme[idx]
  
  plot(
    theoretical,
    empirical,
    type = "n",
    xlab = "Theoretical Quantiles",
    ylab = "Empirical Quantiles",
    main = title
  )
  
  abline(0, 1, col = "grey50", lty = 2)
  
  points(
    theoretical[!flagged],
    empirical[!flagged],
    pch = 16,
    cex = 0.6,
    col = "grey40"
  )
  
  points(
    theoretical[flagged & !extreme],
    empirical[flagged & !extreme],
    pch = 16,
    col = "orange"
  )
  
  points(
    theoretical[extreme],
    empirical[extreme],
    pch = 16,
    col = "red"
  )
  
  legend(
    "topleft",
    legend = c(
      "Observations",
      "Above 99.8% quantile",
      "Above 99.94% quantile"
    ),
    col = c("grey40", "orange", "red"),
    pch = 16,
    bty = "n"
  )
}


show_and_save("outlier_qqplot_full.png", function() {
  
  plot_qq(
    diagnostics$residual,
    diagnostics$flagged,
    diagnostics$extreme,
    "Q-Q Plot - Full Distribution"
  )
})


show_and_save("outlier_qqplot_positive.png", function() {
  
  plot_qq(
    diagnostics$residual_positive,
    diagnostics$flagged_positive,
    diagnostics$extreme_positive,
    "Q-Q Plot - Positive Volume"
  )
})


# Trading volume over time
plot_volume <- function(flagged, extreme, title) {
  
  volume <- diagnostics$volume_usd
  volume[volume == 0] <- NA_real_
  
  plot(
    diagnostics$hour,
    volume,
    type = "p",
    log = "y",
    pch = 16,
    cex = 0.4,
    col = "grey50",
    xlab = "Time (UTC)",
    ylab = "Trading Volume (USD)",
    main = title
  )
  
  points(
    diagnostics$hour[flagged & !extreme],
    volume[flagged & !extreme],
    pch = 16,
    col = "orange"
  )
  
  points(
    diagnostics$hour[extreme],
    volume[extreme],
    pch = 16,
    col = "red"
  )
  
  legend(
    "topright",
    legend = c(
      "Observations",
      "Above 99.8% quantile",
      "Above 99.94% quantile"
    ),
    col = c("grey50", "orange", "red"),
    pch = 16,
    bty = "n"
  )
}


show_and_save("outlier_volume_full.png", function() {
  
  plot_volume(
    diagnostics$flagged,
    diagnostics$extreme,
    "Flagged Trading Volume - Full Distribution"
  )
  
}, width = 1200)


show_and_save("outlier_volume_positive.png", function() {
  
  plot_volume(
    diagnostics$flagged_positive,
    diagnostics$extreme_positive,
    "Flagged Trading Volume - Positive Volume"
  )
  
}, width = 1200)


# Residuals over time
plot_residuals <- function(residuals, flagged, extreme, title) {
  
  plot(
    diagnostics$hour,
    residuals,
    type = "p",
    pch = 16,
    cex = 0.4,
    col = "grey50",
    xlab = "Time (UTC)",
    ylab = "Pseudo-Residual",
    main = title
  )
  
  abline(h = 0, col = "grey50")
  
  abline(
    h = qnorm(threshold),
    col = "orange",
    lty = 2
  )
  
  abline(
    h = qnorm(threshold_extreme),
    col = "red",
    lty = 2
  )
  
  points(
    diagnostics$hour[flagged & !extreme],
    residuals[flagged & !extreme],
    pch = 16,
    col = "orange"
  )
  
  points(
    diagnostics$hour[extreme],
    residuals[extreme],
    pch = 16,
    col = "red"
  )
}


show_and_save("outlier_residuals_full.png", function() {
  
  plot_residuals(
    diagnostics$residual,
    diagnostics$flagged,
    diagnostics$extreme,
    "Flagged Residuals - Full Distribution"
  )
  
}, width = 1200)


show_and_save("outlier_residuals_positive.png", function() {
  
  plot_residuals(
    diagnostics$residual_positive,
    diagnostics$flagged_positive,
    diagnostics$extreme_positive,
    "Flagged Residuals - Positive Volume"
  )
  
}, width = 1200)


# Save results
write.csv(
  outliers_full,
  file.path(output_dir, "outliers_full.csv"),
  row.names = FALSE
)

write.csv(
  outliers_positive,
  file.path(output_dir, "outliers_positive.csv"),
  row.names = FALSE
)

write.csv(
  summary_outliers,
  file.path(output_dir, "outlier_summary.csv"),
  row.names = FALSE
)

saveRDS(
  diagnostics,
  file.path(output_dir, "outlier_results.rds")
)