source("Generalization/functions/download.R")
source("Generalization/functions/preprocessing.R")
source("Generalization/functions/covariates.R")
source("Generalization/functions/eda.R")

condition_id <- "0x490b4abcc5b23958f5515716fbab843574f9cffef4bc52eac3a3939809757b46"

market_name <- "James Bond - Jack Lowden"

market_dir <- file.path(
  "Generalization", "markets", market_name
)

data_dir <- file.path(market_dir, "data")
results_dir <- file.path(market_dir, "results")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

market_info <- data.frame(
  market_name = market_name,
  condition_id = condition_id,
  category = "Entertainment"
)

readr::write_csv(
  market_info,
  file.path(market_dir, "market_info.csv")
)

trades <- download_trades(
  condition_id = condition_id,
  data_dir = data_dir,
  refresh = FALSE
)

prepared <- prepare_data(
  trades = trades,
  data_dir = data_dir
)

prepared <- add_market_covariates(
  prepared = prepared,
  data_dir = data_dir
)

saveRDS(
  prepared,
  file.path(data_dir, "prepared_data.rds")
)

eda_results <- run_eda(
  prepared = prepared,
  results_dir = results_dir
)