library(dplyr)
library(ggplot2)
library(lubridate)
library(readr)

# Prepare data
data <- read_csv("merz/data/volume_hourly.csv", show_col_types = FALSE) |>
  arrange(hour) |>
  mutate(
    log_volume = if_else(volume_usd > 0, log(volume_usd), NA_real_),
    group = cumsum(is.na(log_volume))
  )

stopifnot(!anyNA(data$hour))

# Trading activity summary
print(
  data |>
    summarise(
      total_hours = n(),
      hours_with_trades = sum(n_trades > 0),
      zero_share = mean(volume_usd == 0),
      total_trades = sum(n_trades),
      total_volume = sum(volume_usd)
    )
)

# Hourly trading volume
ggplot(data, aes(hour, log_volume, group = group)) +
  geom_line(linewidth = 0.4, na.rm = TRUE) +
  labs(
    title = "Log Hourly Trading Volume",
    x = "Date",
    y = "Log Trading Volume"
  ) +
  theme_minimal()

# One-week zoom
volume_week <- data |>
  filter(
    hour >= as_datetime("2025-02-10", tz = "UTC"),
    hour < as_datetime("2025-02-17", tz = "UTC")
  )

ggplot(volume_week, aes(hour, volume_usd)) +
  geom_point(size = 1.2) +
  labs(
    title = "Hourly Trading Volume: February 10–16, 2025",
    x = "Date",
    y = "Trading Volume (USD)"
  ) +
  theme_minimal()

# Distribution and autocorrelation
hist(
  na.omit(data$log_volume),
  breaks = 40,
  xlab = "Log Trading Volume",
  main = "Distribution of Positive Log Volumes"
)

acf(
  log1p(data$volume_usd),
  lag.max = 72,
  main = "ACF of Log(1 + Hourly Volume)"
)

# Largest volume peak
peak_hour <- data$hour[which.max(data$volume_usd)]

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
    hour = floor_date(datetime, "hour"),
    volume_usd = size * price
  )

cat("Peak hour:", format(peak_hour, tz = "UTC"), "\n")

print(
  trades |>
    filter(hour == peak_hour) |>
    summarise(
      n_trades = n(),
      total_volume = sum(volume_usd),
      largest_trade = max(volume_usd),
      share_largest = largest_trade / total_volume
    )
)

# Federal election
volume_election <- data |>
  filter(
    hour >= as_datetime("2025-02-22", tz = "UTC"),
    hour < as_datetime("2025-02-25", tz = "UTC")
  )

ggplot(volume_election, aes(hour, volume_usd)) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 1) +
  scale_x_datetime(date_breaks = "1 day", date_labels = "%b %d") +
  labs(
    title = "Federal Election: February 22–24, 2025",
    x = "Date",
    y = "Trading Volume (USD)"
  ) +
  theme_minimal()

# Chancellor election
volume_chancellor <- data |>
  filter(
    hour >= as_datetime("2025-05-04", tz = "UTC"),
    hour < as_datetime("2025-05-07", tz = "UTC")
  )

ggplot(volume_chancellor, aes(hour, volume_usd)) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 1) +
  scale_x_datetime(date_breaks = "1 day", date_labels = "%b %d") +
  labs(
    title = "Chancellor Election: May 4–6, 2025",
    x = "Date",
    y = "Trading Volume (USD)"
  ) +
  theme_minimal()

# Largest hourly volumes
print(
  data |>
    slice_max(volume_usd, n = 10, with_ties = FALSE) |>
    select(hour, volume_usd, n_trades)
)

# Trade composition of the largest volume peaks
peak_hours <- data |>
  slice_max(volume_usd, n = 10, with_ties = FALSE) |>
  pull(hour)

print(
  trades |>
    filter(hour %in% peak_hours) |>
    group_by(hour) |>
    summarise(
      n_trades = n(),
      total_volume = sum(volume_usd),
      largest_trade = max(volume_usd),
      share_largest = largest_trade / total_volume,
      .groups = "drop"
    ) |>
    arrange(desc(total_volume))
)