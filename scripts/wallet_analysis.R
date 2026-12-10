library(dplyr)
library(tidyr)
library(lubridate)
library(readr)

# Data preparation

trades <- read_csv(
  "data/trades_raw_v2.csv",
  col_types = cols(
    proxy_wallet = col_character(),
    token_id = col_character(),
    condition_id = col_character(),
    transaction_hash = col_character(),
    .default = col_guess()
  ),
  show_col_types = FALSE
)

diagnostics <- readRDS(
  "results/outlier_detection/outlier_results.rds"
) |>
  as_tibble()

start_time <- min(diagnostics$hour)
end_time <- max(diagnostics$hour) + hours(1)

trades <- trades |>
  mutate(
    datetime = as_datetime(timestamp, tz = "UTC"),
    volume_usd = size * price,
    hour = floor_date(datetime, "hour")
  )

stopifnot(
  !anyNA(trades$datetime),
  !anyNA(trades$volume_usd),
  !anyNA(trades$proxy_wallet),
  all(nzchar(trades$proxy_wallet)),
  all(trades$volume_usd >= 0)
)

trades <- trades |>
  filter(datetime >= start_time, datetime < end_time)

output_dir <- "results/wallet_analysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

volume_check <- trades |>
  group_by(hour) |>
  summarise(wallet_volume = sum(volume_usd), .groups = "drop")

volume_check <- diagnostics |>
  select(hour, volume_usd) |>
  left_join(volume_check, by = "hour") |>
  mutate(
    wallet_volume = replace_na(wallet_volume, 0),
    difference = wallet_volume - volume_usd
  )

stopifnot(
  all(trades$hour %in% diagnostics$hour),
  all(abs(volume_check$difference) < 1e-6),
  !anyDuplicated(diagnostics$hour),
  all(diff(as.numeric(sort(diagnostics$hour))) == 3600)
)


# Helper functions

rank_wallets <- function(data, ...) {
  data |>
    group_by(..., proxy_wallet) |>
    summarise(
      wallet_volume = sum(volume_usd),
      n_trades = n(),
      n_active_hours = n_distinct(hour),
      .groups = "drop"
    ) |>
    filter(wallet_volume > 0) |>
    group_by(...) |>
    arrange(desc(wallet_volume), .by_group = TRUE) |>
    mutate(
      rank = row_number(),
      wallet_share = wallet_volume / sum(wallet_volume)
    ) |>
    ungroup()
}

summarise_concentration <- function(data, ...) {
  data |>
    group_by(...) |>
    summarise(
      n_wallets = n(),
      n_trades = sum(n_trades),
      total_volume = sum(wallet_volume),
      top1_wallet = first(proxy_wallet),
      top1_volume = first(wallet_volume),
      top1_share = first(wallet_share),
      top5_share = sum(wallet_share[rank <= 5]),
      hhi = sum(wallet_share^2),
      effective_wallets = 1 / hhi,
      top1_active_hours = first(n_active_hours),
      .groups = "drop"
    )
}

summarise_direction <- function(data, ...) {
  data |>
    group_by(..., outcome, side) |>
    summarise(
      total_volume = sum(volume_usd),
      n_trades = n(),
      n_wallets = n_distinct(proxy_wallet),
      .groups = "drop"
    ) |>
    group_by(...) |>
    mutate(volume_share = total_volume / sum(total_volume)) |>
    ungroup()
}


# General wallet statistics

wallet_stats <- trades |>
  group_by(proxy_wallet) |>
  summarise(
    n_trades = n(),
    total_volume = sum(volume_usd),
    mean_trade_volume = mean(volume_usd),
    max_trade_volume = max(volume_usd),
    n_active_hours = n_distinct(hour),
    first_trade = min(datetime),
    last_trade = max(datetime),
    .groups = "drop"
  ) |>
  arrange(desc(total_volume)) |>
  mutate(
    rank = row_number(),
    volume_share = total_volume / sum(total_volume),
    cumulative_share = cumsum(volume_share)
  )

wallet_summary <- wallet_stats |>
  summarise(
    n_wallets = n(),
    mean_trades = mean(n_trades),
    median_trades = median(n_trades),
    mean_volume = mean(total_volume),
    median_volume = median(total_volume),
    max_volume = max(total_volume),
    single_trade_wallets = sum(n_trades == 1),
    single_trade_share = mean(n_trades == 1),
    top1_share = sum(volume_share[rank <= 1]),
    top5_share = sum(volume_share[rank <= 5]),
    top10_share = sum(volume_share[rank <= 10]),
    top100_share = sum(volume_share[rank <= 100]),
    hhi = sum(volume_share^2)
  )


# Hourly wallet concentration

hourly_wallet_volume <- rank_wallets(trades, hour)

hourly_concentration <- summarise_concentration(
  hourly_wallet_volume, hour
)

hourly_analysis <- diagnostics |>
  left_join(hourly_concentration, by = "hour") |>
  mutate(
    n_wallets = replace_na(n_wallets, 0L),
    n_trades = replace_na(n_trades, 0L),
    outlier_group = factor(
      case_when(
        extreme ~ "Extreme outlier",
        flagged ~ "Outlier",
        TRUE ~ "Normal"
      ),
      levels = c("Normal", "Outlier", "Extreme outlier")
    )
  )

hourly_summary <- hourly_analysis |>
  filter(volume_usd > 0) |>
  summarise(
    mean_wallets = mean(n_wallets),
    median_wallets = median(n_wallets),
    max_wallets = max(n_wallets),
    mean_top1_share = mean(top1_share),
    median_top1_share = median(top1_share),
    mean_top5_share = mean(top5_share),
    mean_hhi = mean(hhi),
    median_hhi = median(hhi),
    median_effective_wallets = median(effective_wallets),
    single_wallet_share = mean(n_wallets == 1)
  )


# Point outlier analysis

outlier_wallet_summary <- hourly_analysis |>
  filter(volume_usd > 0) |>
  group_by(outlier_group) |>
  summarise(
    n_hours = n(),
    mean_volume = mean(volume_usd),
    median_volume = median(volume_usd),
    mean_trades = mean(n_trades),
    median_trades = median(n_trades),
    mean_wallets = mean(n_wallets),
    median_wallets = median(n_wallets),
    mean_top1_share = mean(top1_share),
    median_top1_share = median(top1_share),
    mean_hhi = mean(hhi),
    median_hhi = median(hhi),
    median_effective_wallets = median(effective_wallets),
    single_wallet_share = mean(n_wallets == 1),
    .groups = "drop"
  )

outlier_details <- hourly_analysis |>
  filter(flagged) |>
  select(
    hour, volume_usd, residual, extreme,
    n_trades, n_wallets, top1_wallet,
    top1_volume, top1_share, hhi
  ) |>
  arrange(desc(residual))


# Dominant wallets

dominant_wallets <- outlier_details |>
  group_by(top1_wallet) |>
  summarise(
    n_outliers = n(),
    n_extreme = sum(extreme),
    total_outlier_volume = sum(top1_volume),
    mean_volume_share = mean(top1_share),
    first_outlier = min(hour),
    last_outlier = max(hour),
    .groups = "drop"
  ) |>
  left_join(
    wallet_stats |>
      select(
        proxy_wallet, rank, n_trades,
        total_volume, first_trade, last_trade
      ),
    by = c("top1_wallet" = "proxy_wallet")
  ) |>
  mutate(
    outlier_volume_share = total_outlier_volume / total_volume
  ) |>
  arrange(desc(n_outliers), desc(total_outlier_volume))


# Collective anomaly analysis

episodes <- read_csv(
  "results/collective_anomaly_detection/anomaly_episodes.csv",
  show_col_types = FALSE
) |>
  mutate(
    episode_start = as_datetime(episode_start, tz = "UTC"),
    episode_end = as_datetime(episode_end, tz = "UTC")
  )

episode_wallet_stats <- bind_rows(
  lapply(seq_len(nrow(episodes)), function(i) {
    
    ep <- episodes[i, ]
    
    trades |>
      filter(
        hour >= ep$episode_start,
        hour <= ep$episode_end
      ) |>
      rank_wallets() |>
      mutate(
        window = ep$window,
        episode_rank = ep$rank,
        episode_start = ep$episode_start,
        episode_end = ep$episode_end
      )
  })
)

episode_wallet_summary <- episode_wallet_stats |>
  summarise_concentration(
    window, episode_rank, episode_start, episode_end
  ) |>
  left_join(
    episodes |>
      select(window, rank, duration_hours, max_score),
    by = c("window", "episode_rank" = "rank")
  ) |>
  arrange(window, episode_rank)


# Comparison with regular time windows

set.seed(123)

n_reference <- 200
all_hours <- sort(unique(diagnostics$hour))

anomaly_hours <- unique(
  do.call(c, lapply(seq_len(nrow(episodes)), function(i) {
    seq(
      episodes$episode_start[i],
      episodes$episode_end[i],
      by = "hour"
    )
  }))
)

regular_window_stats <- bind_rows(
  lapply(seq_len(nrow(episode_wallet_summary)), function(i) {
    
    ep <- episode_wallet_summary[i, ]
    duration <- as.integer(ep$duration_hours)
    
    possible_starts <- seq_len(
      length(all_hours) - duration + 1
    )
    
    valid_starts <- possible_starts[
      vapply(possible_starts, function(j) {
        idx <- j:(j + duration - 1)
        !any(all_hours[idx] %in% anomaly_hours)
      }, logical(1))
    ]
    
    if (length(valid_starts) == 0) {
      return(NULL)
    }
    
    sampled_starts <- valid_starts[
      sample.int(
        length(valid_starts),
        min(n_reference, length(valid_starts))
      )
    ]
    
    bind_rows(lapply(sampled_starts, function(j) {
      
      window_start <- all_hours[j]
      window_end <- all_hours[j + duration - 1]
      
      trades |>
        filter(
          hour >= window_start,
          hour <= window_end
        ) |>
        rank_wallets() |>
        summarise(
          n_wallets = n(),
          total_volume = sum(wallet_volume),
          top1_share = if (n() > 0) {
            max(wallet_share)
          } else {
            NA_real_
          },
          hhi = if (n() > 0) {
            sum(wallet_share^2)
          } else {
            NA_real_
          }
        ) |>
        mutate(
          window = ep$window,
          episode_rank = ep$episode_rank,
          duration_hours = duration,
          window_start = window_start
        )
    }))
  })
)

regular_window_summary <- regular_window_stats |>
  filter(total_volume > 0) |>
  group_by(window, episode_rank) |>
  summarise(
    n_reference_windows = n(),
    regular_volume = median(total_volume),
    regular_wallets = median(n_wallets),
    regular_top1_share = median(top1_share),
    regular_hhi = median(hhi),
    .groups = "drop"
  )

episode_comparison <- episode_wallet_summary |>
  left_join(
    regular_window_summary,
    by = c("window", "episode_rank")
  ) |>
  select(
    window, episode_rank, duration_hours,
    n_wallets, regular_wallets,
    total_volume, regular_volume,
    top1_share, regular_top1_share,
    hhi, regular_hhi, n_reference_windows
  )

episode_comparison_summary <- episode_comparison |>
  summarise(
    n_episodes = n(),
    higher_volume = sum(total_volume > regular_volume, na.rm = TRUE),
    more_wallets = sum(n_wallets > regular_wallets, na.rm = TRUE),
    lower_top1_share = sum(top1_share < regular_top1_share, na.rm = TRUE),
    lower_hhi = sum(hhi < regular_hhi, na.rm = TRUE)
  )


# April 30 case study

april_wallet <- "0x8c80d213c0cbad777d06ee3f58f6ca4bc03102c3"

april_trades <- trades |>
  filter(proxy_wallet == april_wallet) |>
  left_join(
    diagnostics |>
      select(hour, residual, pit, flagged, extreme, q998),
    by = "hour"
  ) |>
  select(
    datetime, hour, proxy_wallet, outcome, side,
    price, size, volume_usd, residual,
    pit, flagged, extreme, q998
  ) |>
  arrange(datetime)

april_hourly <- april_trades |>
  group_by(hour) |>
  summarise(
    wallet_volume = sum(volume_usd),
    .groups = "drop"
  ) |>
  left_join(
    diagnostics |>
      select(hour, volume_usd, residual, q998, extreme),
    by = "hour"
  ) |>
  mutate(
    wallet_share = wallet_volume / volume_usd,
    remaining_volume = volume_usd - wallet_volume
  )


# Venezuela wallet case study

venezuela_start <- as_datetime(
  "2025-12-29 00:00:00", tz = "UTC"
)

venezuela_anomaly_start <- as_datetime(
  "2026-01-01 00:00:00", tz = "UTC"
)

venezuela_event <- as_datetime(
  "2026-01-03 00:00:00", tz = "UTC"
)

venezuela_end <- as_datetime(
  "2026-01-07 00:00:00", tz = "UTC"
)

venezuela_trades <- trades |>
  filter(
    datetime >= venezuela_start,
    datetime < venezuela_end
  ) |>
  mutate(day = floor_date(datetime, "day"))

venezuela_daily_wallets <- venezuela_trades |>
  rank_wallets(day) |>
  summarise_concentration(day)

venezuela_direction <- summarise_direction(
  venezuela_trades, day
)

direction_comparison <- trades |>
  mutate(
    period = case_when(
      datetime >= venezuela_anomaly_start &
        datetime < venezuela_event ~ "Pre-event anomaly",
      datetime >= venezuela_start &
        datetime < venezuela_end ~ "Other case study days",
      TRUE ~ "Remaining observation period"
    )
  ) |>
  summarise_direction(period)

venezuela_top_trades <- venezuela_trades |>
  filter(datetime < venezuela_event) |>
  arrange(desc(volume_usd)) |>
  select(
    datetime, proxy_wallet, outcome,
    side, price, size, volume_usd
  ) |>
  slice_head(n = 15)


# Save results

wallet_results <- list(
  wallet_stats = wallet_stats,
  wallet_summary = wallet_summary,
  hourly_wallet_volume = hourly_wallet_volume,
  hourly_analysis = hourly_analysis,
  hourly_summary = hourly_summary,
  outlier_wallet_summary = outlier_wallet_summary,
  outlier_details = outlier_details,
  dominant_wallets = dominant_wallets,
  episode_wallet_stats = episode_wallet_stats,
  episode_wallet_summary = episode_wallet_summary,
  regular_window_stats = regular_window_stats,
  regular_window_summary = regular_window_summary,
  episode_comparison = episode_comparison,
  episode_comparison_summary = episode_comparison_summary,
  april_trades = april_trades,
  april_hourly = april_hourly,
  venezuela_daily_wallets = venezuela_daily_wallets,
  venezuela_direction = venezuela_direction,
  venezuela_top_trades = venezuela_top_trades,
  direction_comparison = direction_comparison
)

saveRDS(
  wallet_results,
  file.path(output_dir, "wallet_results.rds")
)

csv_outputs <- c(
  "wallet_stats",
  "wallet_summary",
  "hourly_summary",
  "outlier_wallet_summary",
  "outlier_details",
  "dominant_wallets",
  "episode_wallet_summary",
  "episode_comparison",
  "episode_comparison_summary",
  "april_trades",
  "april_hourly",
  "venezuela_daily_wallets",
  "venezuela_direction",
  "venezuela_top_trades",
  "direction_comparison"
)

for (name in csv_outputs) {
  write_csv(
    wallet_results[[name]],
    file.path(output_dir, paste0(name, ".csv"))
  )
}