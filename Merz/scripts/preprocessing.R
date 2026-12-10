library(dplyr)
library(tidyr)
library(lubridate)
library(readr)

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
)

trades <- trades |>
  mutate(
    datetime = as_datetime(timestamp, tz = "UTC"),
    volume_usd = size * price,
    hour = floor_date(datetime, "hour")
  )

stopifnot(
  !anyNA(trades$datetime),
  !anyNA(trades$volume_usd),
  all(trades$volume_usd >= 0)
)

start_time <- min(trades$hour)
end_time <- max(trades$hour) + hours(1)

volume_hourly <- trades |>
  group_by(hour) |>
  summarise(
    volume_usd = sum(volume_usd),
    n_trades = n(),
    .groups = "drop"
  ) |>
  complete(
    hour = seq(start_time, end_time - hours(1), by = "hour"),
    fill = list(volume_usd = 0, n_trades = 0)
  ) |>
  arrange(hour)

write_csv(volume_hourly, "merz/data/volume_hourly.csv")

cat("Start:", format(start_time), "UTC\n")
cat("End:", format(end_time), "UTC\n")
cat("Hours:", nrow(volume_hourly), "\n")
cat("Trades:", sum(volume_hourly$n_trades), "\n")
cat("Unique transaction hashes:",
    n_distinct(trades$transaction_hash), "\n")
cat("Zero-volume hours:", sum(volume_hourly$volume_usd == 0), "\n")
cat("Zero-volume percentage:",
    round(mean(volume_hourly$volume_usd == 0) * 100, 2), "%\n")
cat("Total volume:", round(sum(volume_hourly$volume_usd), 2), "USD\n")
cat("Mean hourly volume:",
    round(mean(volume_hourly$volume_usd), 2), "USD\n")
cat("Maximum hourly volume:",
    round(max(volume_hourly$volume_usd), 2), "USD\n")