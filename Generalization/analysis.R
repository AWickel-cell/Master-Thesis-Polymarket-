source("Generalization/functions/download.R")
source("Generalization/functions/preprocessing.R")
source("Generalization/functions/covariates.R")
source("Generalization/functions/eda.R")
source("Generalization/functions/model_fitting.R")


analyze_market <- function(condition_id,
                           refresh = FALSE,
                           start_time = NULL,
                           end_time = NULL,
                           criterion = "AIC") {
  
  stopifnot(
    is.character(condition_id),
    length(condition_id) == 1,
    grepl("^0x[0-9a-fA-F]{64}$", condition_id)
  )
  
  market_dir <- file.path("Generalization", "markets", condition_id)
  data_dir <- file.path(market_dir, "data")
  results_dir <- file.path(market_dir, "results")
  
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  
  cat("\nMarket:", condition_id, "\n")
  
  cat("\n1. Data Download\n\n")
  
  trades <- download_trades(
    condition_id = condition_id,
    data_dir = data_dir,
    refresh = refresh
  )
  
  cat("\n2. Data Preparation\n\n")
  
  prepared <- prepare_data(
    trades = trades,
    data_dir = data_dir,
    start_time = start_time,
    end_time = end_time
  )
  
  cat("\n3. Market Covariates\n\n")
  
  prepared <- add_market_covariates(
    prepared = prepared,
    data_dir = data_dir
  )
  
  saveRDS(prepared, file.path(data_dir, "prepared_data.rds"))
  
  cat("\n4. Exploratory Data Analysis\n\n")
  
  eda_results <- run_eda(
    prepared = prepared,
    results_dir = results_dir
  )
  
  cat("\n5. Model Fitting and Selection\n\n")
  
  model_results <- run_model_fitting(
    prepared = prepared,
    results_dir = results_dir,
    criterion = criterion
  )
  
  cat("\nAnalysis complete\n")
  cat("Output directory:", market_dir, "\n")
  
  return(list(
    trades = prepared$trades,
    data = prepared$data,
    summary = prepared$summary,
    covariate_summary = prepared$covariate_summary,
    eda = eda_results,
    modeling = model_results
  ))
}