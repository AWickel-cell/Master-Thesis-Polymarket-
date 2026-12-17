source("Generalization/functions/download.R")
source("Generalization/functions/preprocessing.R")
source("Generalization/functions/covariates.R")
source("Generalization/functions/eda.R")
source("Generalization/functions/model_fitting.R")
source("Generalization/functions/diagnostics.R")
source("Generalization/functions/outlier_detection.R")


analyze_market <- function(
    condition_id,
    refresh = FALSE,
    start_time = NULL,
    end_time = NULL,
    criterion = "AIC",
    market_name = NULL,
    category = NULL,
    reuse_prepared = FALSE,
    refit = FALSE,
    import_legacy = FALSE) {
  
  criterion <- match.arg(criterion, c("AIC", "BIC"))
  
  stopifnot(
    is.character(condition_id),
    length(condition_id) == 1,
    grepl("^0x[0-9a-fA-F]{64}$", condition_id)
  )
  
  condition_id <- tolower(condition_id)
  
  if (is.null(market_name)) {
    market_name <- condition_id
  }
  
  stopifnot(
    is.character(market_name),
    length(market_name) == 1,
    !is.na(market_name),
    nzchar(market_name),
    identical(market_name, trimws(market_name)),
    !market_name %in% c(".", ".."),
    !grepl('[<>:"/\\\\|?*]', market_name),
    !grepl("[. ]$", market_name),
    !grepl("[[:cntrl:]]", market_name),
    !grepl(
      "^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(\\.|$)",
      market_name,
      ignore.case = TRUE
    )
  )
  
  if (!is.null(category)) {
    category <- match.arg(
      category,
      c("Politics", "Entertainment", "Sports")
    )
  }
  
  market_dir <- file.path(
    "Generalization", "markets", market_name
  )
  
  data_dir <- file.path(market_dir, "data")
  results_dir <- file.path(market_dir, "results")
  
  dir.create(
    data_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dir.create(
    results_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  metadata_file <- file.path(
    market_dir, "market_info.csv"
  )
  
  if (file.exists(metadata_file)) {
    
    market_info <- readr::read_csv(
      metadata_file,
      show_col_types = FALSE
    )
    
    if (nrow(market_info) != 1 ||
        !identical(
          tolower(market_info$condition_id),
          condition_id
        )) {
      
      stop("Market name already assigned to another condition ID.")
    }
    
    market_info$market_name <- market_name
    market_info$condition_id <- condition_id
    
    if (!is.null(category)) {
      market_info$category <- category
    }
    
  } else {
    
    market_info <- data.frame(
      market_name = market_name,
      condition_id = condition_id,
      category = if (is.null(category)) {
        NA_character_
      } else {
        category
      }
    )
  }
  
  readr::write_csv(
    market_info,
    metadata_file
  )
  
  cat("\nMarket:", market_name, "\n")
  cat("Condition ID:", condition_id, "\n")
  
  prepared_file <- file.path(
    data_dir, "prepared_data.rds"
  )
  
  eda_file <- file.path(
    results_dir, "eda", "eda_results.rds"
  )
  
  if (reuse_prepared && refresh) {
    stop("Cannot refresh trades and reuse prepared data simultaneously.")
  }
  
  if (reuse_prepared &&
      (!is.null(start_time) || !is.null(end_time))) {
    stop("Cannot change the observation period when reusing prepared data.")
  }
  
  if (reuse_prepared) {
    
    if (!file.exists(prepared_file)) {
      stop("No prepared data available for this market.")
    }
    
    cat("\n1-3. Loading Prepared Data\n\n")
    
    prepared <- readRDS(prepared_file)
    
    stopifnot(
      all(c("trades", "data", "summary") %in% names(prepared)),
      nrow(prepared$trades) > 0,
      nrow(prepared$data) > 0,
      "condition_id" %in% names(prepared$trades),
      all(
        tolower(prepared$trades$condition_id) == condition_id
      )
    )
    
    if (file.exists(eda_file)) {
      
      cat("\n4. Loading Existing EDA\n\n")
      
      eda_results <- readRDS(eda_file)
      
    } else {
      
      cat("\n4. Exploratory Data Analysis\n\n")
      
      eda_results <- run_eda(
        prepared = prepared,
        results_dir = results_dir
      )
    }
    
  } else {
    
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
    
    saveRDS(
      prepared,
      prepared_file
    )
    
    cat("\n4. Exploratory Data Analysis\n\n")
    
    eda_results <- run_eda(
      prepared = prepared,
      results_dir = results_dir
    )
  }
  
  cat("\n5. Model Fitting and Selection\n\n")
  
  model_results <- run_model_fitting(
    prepared = prepared,
    results_dir = results_dir,
    criterion = criterion,
    refit = refit,
    import_legacy = import_legacy
  )
  
  if (is.null(model_results$best_model) ||
      is.na(model_results$best_model)) {
    
    stop("No successfully fitted model available.")
  }
  
  cat("\n6. Model Diagnostics\n\n")
  
  diagnostics <- run_diagnostics(
    model_results = model_results,
    results_dir = results_dir
  )
  
  cat("\n7. Outlier Detection\n\n")
  
  outliers <- run_outlier_detection(
    diagnostics = diagnostics,
    results_dir = results_dir
  )
  
  cat("\nAnalysis complete\n")
  cat("Selected model:", model_results$best_model, "\n")
  cat("Output directory:", market_dir, "\n")
  
  return(list(
    market_name = market_name,
    condition_id = condition_id,
    category = market_info$category,
    trades = prepared$trades,
    data = prepared$data,
    summary = prepared$summary,
    covariate_summary = prepared$covariate_summary,
    eda = eda_results,
    modeling = model_results,
    diagnostics = diagnostics,
    outliers = outliers
  ))
}