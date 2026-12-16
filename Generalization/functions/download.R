library(httr2)
library(jsonlite)
library(dplyr)
library(readr)

download_trades <- function(condition_id, data_dir,
                            refresh = FALSE) {
  
  dir.create(data_dir, recursive = TRUE,
             showWarnings = FALSE)
  
  file_path <- file.path(data_dir, "trades_raw_v2.csv")
  
  if (file.exists(file_path) && !refresh) {
    
    cat("Loading existing trade data\n")
    
    trades <- read_csv(
      file_path,
      col_types = cols(
        proxy_wallet = col_character(),
        token_id = col_character(),
        condition_id = col_character(),
        transaction_hash = col_character(),
        .default = col_guess()
      ),
      show_col_types = FALSE
    )
    
  } else {
    
    api_v2 <- "https://data-api.polymarket.com/v2/trades"
    
    cursor <- NULL
    seen_cursors <- character()
    all_pages <- list()
    
    repeat {
      
      req <- request(api_v2) |>
        req_url_query(
          condition = condition_id,
          limit = 100
        ) |>
        req_retry(max_tries = 5)
      
      if (!is.null(cursor)) {
        req <- req |>
          req_url_query(cursor = cursor)
      }
      
      result <- req |>
        req_perform() |>
        resp_body_string() |>
        fromJSON()
      
      if (is.null(result$data)) {
        stop("Download incomplete: missing trade data.")
      }
      
      all_pages[[length(all_pages) + 1]] <- result$data
      
      if (length(all_pages) %% 20 == 0) {
        
        cat(
          "Downloaded:",
          sum(vapply(all_pages, nrow, integer(1))),
          "trades\n"
        )
      }
      
      if (identical(result$pagination$has_more, FALSE)) {
        break
      }
      
      next_cursor <- result$pagination$next_cursor
      
      if (is.null(next_cursor) ||
          length(next_cursor) != 1 ||
          is.na(next_cursor) ||
          !nzchar(next_cursor) ||
          next_cursor %in% seen_cursors) {
        
        stop("Download incomplete: invalid pagination cursor.")
      }
      
      seen_cursors <- c(seen_cursors, next_cursor)
      cursor <- next_cursor
      
      Sys.sleep(0.2)
    }
    
    trades <- bind_rows(all_pages)
    
    stopifnot(
      nrow(trades) > 0,
      all(trades$condition_id == condition_id)
    )
    
    write_csv(trades, file_path)
    
    cat("Download complete\n")
    cat("Pages:", length(all_pages), "\n")
  }
  
  stopifnot(
    nrow(trades) > 0,
    all(trades$condition_id == condition_id)
  )
  
  cat("Trades:", nrow(trades), "\n")
  
  cat(
    "Unique transaction hashes:",
    n_distinct(trades$transaction_hash), "\n"
  )
  
  cat(
    "Period:",
    format(
      as.POSIXct(
        min(trades$timestamp),
        origin = "1970-01-01",
        tz = "UTC"
      )
    ),
    "to",
    format(
      as.POSIXct(
        max(trades$timestamp),
        origin = "1970-01-01",
        tz = "UTC"
      )
    ),
    "UTC\n"
  )
  
  return(trades)
}