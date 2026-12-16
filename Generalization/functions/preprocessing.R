library(dplyr)
library(tidyr)
library(lubridate)
library(readr)

prepare_data <- function(trades, data_dir,
                         start_time = NULL,
                         end_time = NULL) {
  
  trades <- trades |>
    mutate(
      datetime = as_datetime(timestamp, tz = "UTC"),
      volume_usd = size * price,
      hour = floor_date(datetime, "hour")
    )
  
  stopifnot(
    !anyNA(trades$datetime),
    all(is.finite(trades$volume_usd)),
    all(trades$volume_usd >= 0),
    all(trades$size >= 0),
    all(trades$price >= 0 & trades$price <= 1)
  )
  
  if (is.null(start_time)) {
    
    start_time <- min(trades$hour)
    
  } else {
    
    start_time <- as_datetime(start_time, tz = "UTC")
  }
  
  if (is.null(end_time)) {
    
    end_time <- max(trades$hour) + hours(1)
    
  } else {
    
    end_time <- as_datetime(end_time, tz = "UTC")
  }
  
  stopifnot(
    start_time < end_time,
    start_time == floor_date(start_time, "hour"),
    end_time == floor_date(end_time, "hour")
  )
  
  trades <- trades |>
    filter(
      datetime >= start_time,
      datetime < end_time
    )
  
  stopifnot(nrow(trades) > 0)
  
  volume_hourly <- trades |>
    group_by(hour) |>
    summarise(
      volume_usd = sum(volume_usd),
      n_trades = n(),
      .groups = "drop"
    ) |>
    complete(
      hour = seq(
        start_time,
        end_time - hours(1),
        by = "hour"
      ),
      fill = list(
        volume_usd = 0,
        n_trades = 0
      )
    ) |>
    arrange(hour) |>
    mutate(
      hour_of_day = hour(hour),
      sin_hour = sin(2 * pi * hour_of_day / 24),
      cos_hour = cos(2 * pi * hour_of_day / 24),
      weekend = as.integer(
        wday(hour, week_start = 1) >= 6
      )
    )
  
  stopifnot(
    sum(volume_hourly$n_trades) == nrow(trades),
    isTRUE(all.equal(
      sum(volume_hourly$volume_usd),
      sum(trades$volume_usd)
    )),
    all(diff(as.numeric(volume_hourly$hour)) == 3600)
  )
  
  market_summary <- tibble(
    start_time = start_time,
    end_time = end_time,
    n_hours = nrow(volume_hourly),
    n_trades = nrow(trades),
    n_unique_transactions = n_distinct(
      trades$transaction_hash
    ),
    n_wallets = n_distinct(
      trades$proxy_wallet,
      na.rm = TRUE
    ),
    n_zero = sum(volume_hourly$volume_usd == 0),
    zero_share = mean(volume_hourly$volume_usd == 0),
    total_volume = sum(volume_hourly$volume_usd),
    mean_volume = mean(volume_hourly$volume_usd),
    median_volume = median(volume_hourly$volume_usd),
    max_volume = max(volume_hourly$volume_usd)
  )
  
  dir.create(
    data_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write_csv(
    volume_hourly,
    file.path(data_dir, "volume_hourly.csv")
  )
  
  write_csv(
    market_summary,
    file.path(data_dir, "market_summary.csv")
  )
  
  print(market_summary, width = Inf)
  
  return(list(
    trades = trades,
    data = volume_hourly,
    summary = market_summary
  ))
}