library(dplyr)
library(tidyr)
library(lubridate)
library(readr)
library(ggplot2)
library(scales)

trades <- read_csv(
  "merz/data/trades_raw_v2.csv",
  col_types = cols(
    proxy_wallet = col_character(),
    token_id = col_character(),
    condition_id = col_character(),
    transaction_hash = col_character(),
    .default = col_guess()
  ),
  show_col_types = FALSE
) |>
  mutate(
    datetime = as_datetime(timestamp, tz = "UTC"),
    volume_usd = size * price,
    hour = floor_date(datetime, "hour")
  )

outliers <- readRDS(
  "merz/results/outlier_detection/outlier_results.rds"
) |>
  arrange(hour)

collective <- readRDS(
  "merz/results/collective_anomaly_detection/collective_anomaly_results.rds"
)

episodes <- collective$anomaly_episodes

output_dir <- "merz/results/wallet_analysis"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

theme_set(
  theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
)

# Data alignment

start_time <- min(outliers$hour)
end_time <- max(outliers$hour) + hours(1)

trades <- trades |>
  filter(
    datetime >= start_time,
    datetime < end_time
  )

stopifnot(
  !anyNA(trades$datetime),
  !anyNA(trades$volume_usd),
  !anyNA(trades$proxy_wallet),
  all(trades$proxy_wallet != ""),
  all(trades$volume_usd >= 0)
)

volume_check <- trades |>
  group_by(hour) |>
  summarise(
    trade_volume = sum(volume_usd),
    .groups = "drop"
  ) |>
  right_join(
    outliers |> select(hour, volume_usd),
    by = "hour"
  ) |>
  mutate(
    trade_volume = replace_na(trade_volume, 0),
    difference = trade_volume - volume_usd
  )

stopifnot(
  max(abs(volume_check$difference)) < 1e-6
)

cat("Observation period:",
    format(start_time), "to", format(end_time), "UTC\n")
cat("Hours:", nrow(outliers), "\n")
cat("Trades:", nrow(trades), "\n")
cat("Unique wallets:", n_distinct(trades$proxy_wallet), "\n")
cat("Unique transaction hashes:",
    n_distinct(trades$transaction_hash), "\n")
cat("Total volume:", sum(trades$volume_usd), "\n")
cat("Maximum hourly difference:",
    max(abs(volume_check$difference)), "\n")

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
      top1_wallet = proxy_wallet[which.max(wallet_volume)],
      top1_volume = max(wallet_volume),
      top1_share = max(wallet_share),
      top5_share = sum(
        wallet_share[rank <= 5]
      ),
      top1_active_hours =
        n_active_hours[which.max(wallet_volume)],
      .groups = "drop"
    )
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
  filter(total_volume > 0) |>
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
    top100_share = sum(volume_share[rank <= 100])
  )

print(wallet_summary, width = Inf)

print(
  wallet_stats |>
    select(
      rank, proxy_wallet, n_trades,
      total_volume, volume_share,
      n_active_hours
    ) |>
    slice_head(n = 10),
  width = Inf
)

# Hourly wallet concentration

hourly_wallet_volume <- rank_wallets(
  trades,
  hour
)

hourly_concentration <- summarise_concentration(
  hourly_wallet_volume,
  hour
)

hourly_analysis <- outliers |>
  left_join(
    hourly_concentration,
    by = "hour"
  ) |>
  mutate(
    n_wallets = replace_na(n_wallets, 0L),
    n_trades = replace_na(n_trades, 0L),
    total_volume = replace_na(total_volume, 0),
    outlier_group = case_when(
      extreme ~ "Extreme outlier",
      flagged ~ "Outlier",
      TRUE ~ "Normal"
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
    single_wallet_share = mean(n_wallets == 1)
  )

print(hourly_summary, width = Inf)

# Point outliers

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
    single_wallet_share = mean(n_wallets == 1),
    .groups = "drop"
  ) |>
  mutate(
    outlier_group = factor(
      outlier_group,
      levels = c(
        "Normal",
        "Outlier",
        "Extreme outlier"
      )
    )
  ) |>
  arrange(outlier_group)

print(outlier_wallet_summary, width = Inf)

outlier_details <- hourly_analysis |>
  filter(flagged) |>
  select(
    hour,
    volume_usd,
    residual,
    extreme,
    n_trades,
    n_wallets,
    top1_wallet,
    top1_volume,
    top1_share
  ) |>
  arrange(desc(residual))

print(outlier_details, n = Inf, width = Inf)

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
        proxy_wallet,
        rank,
        n_trades,
        total_volume,
        first_trade,
        last_trade
      ),
    by = c("top1_wallet" = "proxy_wallet")
  ) |>
  mutate(
    outlier_volume_share =
      total_outlier_volume / total_volume
  ) |>
  arrange(
    desc(n_outliers),
    desc(total_outlier_volume)
  )

print(dominant_wallets, n = Inf, width = Inf)

# Point outlier concentration plot

p_point <- hourly_analysis |>
  filter(flagged) |>
  mutate(
    label = format(hour, "%d %b %H:%M", tz = "UTC"),
    label = reorder(label, top1_share)
  ) |>
  ggplot(aes(label, top1_share, fill = extreme)) +
  geom_col(width = 0.65) +
  coord_flip() +
  scale_y_continuous(
    labels = label_percent(),
    limits = c(0, 1)
  ) +
  scale_fill_manual(
    values = c(
      "FALSE" = "#E69F00",
      "TRUE" = "#B2182B"
    ),
    labels = c("Outlier", "Extreme outlier")
  ) +
  labs(
    title = "Wallet concentration in point outliers",
    x = NULL,
    y = "Largest wallet share",
    fill = NULL
  )

print(p_point)

ggsave(
  file.path(output_dir, "point_wallet_concentration.png"),
  p_point,
  width = 8,
  height = 4,
  dpi = 300
)

# Collective anomaly episodes

episode_wallet_stats <- bind_rows(
  lapply(seq_len(nrow(episodes)), function(i) {
    
    ep <- episodes[i, ]
    
    trades |>
      filter(
        hour >= ep$episode_start,
        hour <= ep$episode_end
      ) |>
      mutate(
        window = ep$window,
        episode_rank = ep$rank
      ) |>
      rank_wallets(window, episode_rank)
  })
)

episode_wallet_summary <- episode_wallet_stats |>
  summarise_concentration(
    window,
    episode_rank
  ) |>
  left_join(
    episodes |>
      rename(episode_rank = rank),
    by = c("window", "episode_rank")
  ) |>
  arrange(window, episode_rank)

print(
  episode_wallet_summary |>
    select(
      window,
      episode_rank,
      episode_start,
      duration_hours,
      total_volume,
      n_wallets,
      n_trades,
      top1_share,
      top1_active_hours
    ),
  n = Inf,
  width = Inf
)

# Duration-matched reference periods

set.seed(123)

n_reference <- 200

all_hours <- outliers$hour

anomaly_hour <- rep(FALSE, length(all_hours))

for (i in seq_len(nrow(episodes))) {
  
  anomaly_hour <- anomaly_hour |
    (
      all_hours >= episodes$episode_start[i] &
        all_hours <= episodes$episode_end[i]
    )
}

regular_window_stats <- bind_rows(
  lapply(seq_len(nrow(episodes)), function(i) {
    
    ep <- episodes[i, ]
    duration <- as.integer(ep$duration_hours)
    
    possible_starts <- seq_len(
      length(all_hours) - duration + 1
    )
    
    valid_starts <- possible_starts[
      vapply(
        possible_starts,
        function(j) {
          !any(
            anomaly_hour[j:(j + duration - 1)]
          )
        },
        logical(1)
      )
    ]
    
    if (length(valid_starts) == 0) {
      return(tibble())
    }
    
    sampled_starts <- valid_starts[
      sample.int(
        length(valid_starts),
        size = min(n_reference, length(valid_starts))
      )
    ]
    
    bind_rows(
      lapply(sampled_starts, function(j) {
        
        ref_start <- all_hours[j]
        ref_end <- all_hours[j + duration - 1]
        
        ref_trades <- trades |>
          filter(
            hour >= ref_start,
            hour <= ref_end
          )
        
        if (sum(ref_trades$volume_usd) <= 0) {
          return(tibble())
        }
        
        ref_trades |>
          rank_wallets() |>
          summarise_concentration() |>
          mutate(
            window = ep$window,
            episode_rank = ep$rank,
            reference_start = ref_start,
            reference_end = ref_end
          )
      })
    )
  })
)

regular_window_summary <- regular_window_stats |>
  group_by(window, episode_rank) |>
  summarise(
    n_reference = n(),
    regular_volume = median(total_volume),
    regular_wallets = median(n_wallets),
    regular_trades = median(n_trades),
    regular_top1_share = median(top1_share),
    .groups = "drop"
  )

episode_comparison <- episode_wallet_summary |>
  left_join(
    regular_window_summary,
    by = c("window", "episode_rank")
  )

episode_comparison_summary <- episode_comparison |>
  group_by(window) |>
  summarise(
    n_episodes = n(),
    higher_volume = sum(
      total_volume > regular_volume,
      na.rm = TRUE
    ),
    more_wallets = sum(
      n_wallets > regular_wallets,
      na.rm = TRUE
    ),
    lower_top1_share = sum(
      top1_share < regular_top1_share,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(
  episode_comparison |>
    select(
      window,
      episode_rank,
      duration_hours,
      total_volume,
      regular_volume,
      n_wallets,
      regular_wallets,
      top1_share,
      regular_top1_share,
      n_reference
    ),
  n = Inf,
  width = Inf
)

print(episode_comparison_summary, width = Inf)

# Collective anomaly concentration plot

p_collective <- episode_comparison |>
  ggplot(
    aes(
      regular_top1_share,
      top1_share,
      color = factor(window)
    )
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_point(size = 3) +
  scale_x_continuous(labels = label_percent()) +
  scale_y_continuous(labels = label_percent()) +
  scale_color_brewer(palette = "Dark2") +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Collective anomaly concentration",
    x = "Reference median",
    y = "Anomaly episode",
    color = "Window (h)"
  )

print(p_collective)

ggsave(
  file.path(output_dir, "collective_wallet_concentration.png"),
  p_collective,
  width = 6,
  height = 5,
  dpi = 300
)

# Case studies

case_periods <- tibble(
  case = c(
    "Federal election",
    "March 16",
    "April 13",
    "Chancellor election"
  ),
  start = ymd_hms(
    c(
      "2025-02-22 00:00:00",
      "2025-03-16 00:00:00",
      "2025-04-13 00:00:00",
      "2025-05-04 00:00:00"
    ),
    tz = "UTC"
  ),
  end = ymd_hms(
    c(
      "2025-02-25 00:00:00",
      "2025-03-17 00:00:00",
      "2025-04-14 00:00:00",
      "2025-05-07 00:00:00"
    ),
    tz = "UTC"
  )
)

case_trades <- bind_rows(
  lapply(seq_len(nrow(case_periods)), function(i) {
    
    trades |>
      filter(
        datetime >= case_periods$start[i],
        datetime < case_periods$end[i]
      ) |>
      mutate(
        case = case_periods$case[i],
        day = floor_date(datetime, "day")
      )
  })
)

case_wallet_stats <- case_trades |>
  rank_wallets(case)

case_wallet_summary <- case_wallet_stats |>
  summarise_concentration(case)

print(case_wallet_summary, width = Inf)

case_daily_wallets <- case_trades |>
  rank_wallets(case, day) |>
  summarise_concentration(case, day)

print(case_daily_wallets, n = Inf, width = Inf)

case_direction <- case_trades |>
  group_by(case, day, outcome, side) |>
  summarise(
    total_volume = sum(volume_usd),
    n_trades = n(),
    n_wallets = n_distinct(proxy_wallet),
    .groups = "drop"
  ) |>
  group_by(case, day) |>
  mutate(
    volume_share = total_volume / sum(total_volume)
  ) |>
  ungroup()

case_top_trades <- case_trades |>
  group_by(case) |>
  slice_max(
    order_by = volume_usd,
    n = 10,
    with_ties = FALSE
  ) |>
  ungroup() |>
  select(
    case,
    datetime,
    proxy_wallet,
    outcome,
    side,
    price,
    size,
    volume_usd
  ) |>
  arrange(case, desc(volume_usd))

print(case_top_trades, n = Inf, width = Inf)

# April 13 point outliers

april_outliers <- outlier_details |>
  filter(
    as.Date(hour, tz = "UTC") ==
      as.Date("2025-04-13")
  ) |>
  mutate(
    remaining_volume = volume_usd - top1_volume
  ) |>
  left_join(
    outliers |>
      select(hour, q998, q9994),
    by = "hour"
  )

print(april_outliers, n = Inf, width = Inf)

april_trades <- trades |>
  inner_join(
    april_outliers |>
      select(hour, top1_wallet),
    by = "hour"
  ) |>
  filter(proxy_wallet == top1_wallet) |>
  select(
    datetime,
    hour,
    proxy_wallet,
    outcome,
    side,
    price,
    size,
    volume_usd
  ) |>
  arrange(datetime)

print(april_trades, n = Inf, width = Inf)

# Save results

results <- list(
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
  case_periods = case_periods,
  case_wallet_stats = case_wallet_stats,
  case_wallet_summary = case_wallet_summary,
  case_daily_wallets = case_daily_wallets,
  case_direction = case_direction,
  case_top_trades = case_top_trades,
  april_outliers = april_outliers,
  april_trades = april_trades
)

saveRDS(
  results,
  file.path(output_dir, "wallet_results.rds")
)

csv_tables <- c(
  "wallet_stats",
  "wallet_summary",
  "hourly_summary",
  "outlier_wallet_summary",
  "outlier_details",
  "dominant_wallets",
  "episode_wallet_summary",
  "regular_window_summary",
  "episode_comparison",
  "episode_comparison_summary",
  "case_wallet_summary",
  "case_daily_wallets",
  "case_direction",
  "case_top_trades",
  "april_outliers",
  "april_trades"
)

for (name in csv_tables) {
  
  write_csv(
    results[[name]],
    file.path(output_dir, paste0(name, ".csv"))
  )
}

cat("\nWallet analysis completed.\n")