library(dplyr)
library(readr)
library(LaMa)

source("functions/ssm_functions.R")
source("Generalization/functions/optimization.R")


nll_hurdle <- function(par, y, x, z) {
  
  n_beta <- ncol(x)
  n_alpha <- ncol(z)
  
  mu <- par[2]
  sigma <- exp(par[3])
  
  if (!is.finite(sigma) || sigma < 0.01) {
    return(1e12)
  }
  
  beta <- par[3 + seq_len(n_beta)]
  alpha <- par[3 + n_beta + seq_len(n_alpha)]
  
  eta <- as.vector(mu + x %*% beta)
  logit_pi <- as.vector(par[1] + z %*% alpha)
  
  zero <- y == 0
  positive <- !zero
  
  nll <- -(
    sum(plogis(logit_pi[zero], log.p = TRUE)) +
      sum(plogis(
        logit_pi[positive],
        lower.tail = FALSE,
        log.p = TRUE
      )) +
      sum(dlnorm(
        y[positive],
        meanlog = eta[positive],
        sdlog = sigma,
        log = TRUE
      ))
  )
  
  if (!is.finite(nll)) return(1e12)
  
  nll
}


get_start <- function(fit, fallback) {
  
  if (isTRUE(fit$converged)) {
    return(unname(fit$estimate))
  }
  
  fallback
}


extract_parameters <- function(fit, model_name) {
  
  estimates <- fit$estimate
  
  se <- rep(NA_real_, length(estimates))
  
  if (isTRUE(fit$converged) &&
      !is.null(fit$hessian)) {
    
    se <- tryCatch({
      
      chol(fit$hessian)
      
      sqrt(diag(solve(fit$hessian)))
      
    }, error = function(e) {
      rep(NA_real_, length(estimates))
    })
  }
  
  tibble(
    model = model_name,
    parameter = names(estimates),
    estimate = unname(estimates),
    se = se,
    z_value = estimate / se,
    p_value = 2 * pnorm(-abs(z_value)),
    lower = estimate - 1.96 * se,
    upper = estimate + 1.96 * se
  )
}


run_model_fitting <- function(
    prepared,
    results_dir,
    criterion = "AIC",
    grid = seq(-5, 5, length.out = 151),
    refit = FALSE,
    import_legacy = FALSE) {
  
  criterion <- match.arg(criterion, c("AIC", "BIC"))
  
  model_dir <- file.path(results_dir, "model_fitting")
  
  dir.create(
    model_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  data <- prepared$data |>
    arrange(hour)
  
  uncertainty_available <- (
    "uncertainty_scaled" %in% names(data) &&
      any(is.finite(data$uncertainty_scaled))
  )
  
  if (uncertainty_available) {
    
    data <- data |>
      filter(is.finite(uncertainty_scaled))
  }
  
  stopifnot(
    nrow(data) > 1,
    all(diff(as.numeric(data$hour)) == 3600),
    all(is.finite(data$volume_usd)),
    all(data$volume_usd >= 0)
  )
  
  y <- data$volume_usd
  
  if (!any(y == 0) || !any(y > 0)) {
    stop("Hurdle model requires zero and positive observations.")
  }
  
  log_y <- log(y[y > 0])
  
  if (length(log_y) < 2 ||
      !is.finite(sd(log_y)) ||
      sd(log_y) <= 0) {
    
    stop("Insufficient variation in positive trading volume.")
  }
  
  temporal_covariates <- c(
    "sin_hour",
    "cos_hour",
    "weekend"
  )
  
  temporal_covariates <- temporal_covariates[
    vapply(
      data[temporal_covariates],
      function(v) {
        all(is.finite(v)) && sd(v) > 0
      },
      logical(1)
    )
  ]
  
  x <- as.matrix(data[temporal_covariates])
  z <- x
  
  x_empty <- matrix(numeric(0), nrow(data), 0)
  
  if (ncol(x) > 0) {
    
    independent <- qr(cbind(1, x))
    
    keep <- independent$pivot[
      seq_len(independent$rank)
    ]
    
    keep <- keep[keep > 1] - 1
    
    x <- x[, keep, drop = FALSE]
    z <- x
  }
  
  if (ncol(x) == 0) {
    stop("No usable temporal covariates.")
  }
  
  n_beta <- ncol(x)
  n_alpha <- ncol(z)
  
  beta_names <- paste0("beta_", colnames(x))
  alpha_names <- paste0("alpha_", colnames(z))
  
  base_names <- c(
    "alpha0",
    "mu",
    "log_sigma"
  )
  
  ssm_names <- c(
    base_names,
    "atanh_phi",
    "log_sigma_s"
  )
  
  p0 <- pmin(
    pmax(mean(y == 0), 1e-4),
    1 - 1e-4
  )
  
  start0 <- c(
    qlogis(p0),
    mean(log_y),
    log(sd(log_y))
  )
  
  cache_dir <- file.path(model_dir, "cache")
  
  dir.create(
    cache_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  signature <- list(
    data = data,
    grid = grid,
    x = x,
    z = z,
    R_version = R.version.string,
    LaMa_version = as.character(packageVersion("LaMa")),
    code = tools::md5sum(c(
      "functions/ssm_functions.R",
      "Generalization/functions/model_fitting.R",
      "Generalization/functions/optimization.R"
    ))
  )
  
  legacy <- NULL
  
  legacy_path <- file.path(
    model_dir,
    "results.rds"
  )
  
  if (import_legacy && !refit && file.exists(legacy_path)) {
    
    old <- readRDS(legacy_path)
    
    if (identical(old$data, data) &&
        identical(old$grid, grid) &&
        identical(old$temporal_covariates, colnames(x))) {
      
      legacy <- old$models
      
    } else {
      
      warning("Legacy data or grid differ; no legacy import.")
    }
  }
  
  models <- list()
  optimization_attempts <- list()
  
  fit_candidate <- function(
    name,
    objective,
    start,
    parameter_names) {
    
    id <- sub(":.*$", "", name)
    
    parents <- switch(
      id,
      M0 = character(),
      M1 = "M0",
      M2 = "M0",
      M3 = c("M1", "M2"),
      M4 = "M3",
      M5 = "M4"
    )
    
    references <- vapply(
      parents,
      function(p) {
        if (isTRUE(models[[p]]$converged)) {
          -models[[p]]$minimum
        } else {
          -Inf
        }
      },
      numeric(1)
    )
    
    reference <- if (any(is.finite(references))) {
      max(references)
    } else {
      NULL
    }
    
    path <- file.path(
      cache_dir,
      paste0(id, ".rds")
    )
    
    key <- list(
      signature = signature,
      parameter_names = parameter_names,
      start = start,
      reference = reference
    )
    
    valid_fit <- function(fit) {
      
      if (is.null(fit) ||
          !identical(names(fit$estimate), parameter_names)) {
        return(FALSE)
      }
      
      checks <- check_fit(
        fit,
        parameter_names
      )
      
      value <- tryCatch(
        objective(fit$estimate),
        error = function(e) NA_real_
      )
      
      isTRUE(checks$valid) &&
        is.finite(value) &&
        abs(value - fit$minimum) <= 0.01 &&
        (
          is.null(reference) ||
            -value >= reference - 0.01
        )
    }
    
    result <- NULL
    
    if (!refit && file.exists(path)) {
      
      cached <- tryCatch(
        readRDS(path),
        error = function(e) NULL
      )
      
      if (!is.null(cached) &&
          identical(cached$key, key) &&
          isTRUE(cached$result$converged) &&
          valid_fit(cached$result$fit)) {
        
        result <- cached$result
        
        cat("\nLoading cached", id, "\n")
      }
    }
    
    if (is.null(result) && !is.null(legacy)) {
      
      candidate <- legacy[[id]]
      
      robust_path <- file.path(
        model_dir,
        paste0(id, "_robust.rds")
      )
      
      if (file.exists(robust_path)) {
        
        robust <- readRDS(robust_path)
        
        if (isTRUE(robust$converged) &&
            valid_fit(robust$fit)) {
          
          result <- robust
        }
      }
      
      if (is.null(result) &&
          isTRUE(candidate$converged) &&
          valid_fit(candidate)) {
        
        result <- list(
          fit = candidate,
          converged = TRUE,
          attempts = tibble(
            model = id,
            start_type = "legacy_import"
          )
        )
      }
      
      if (!is.null(result)) {
        cat("\nImporting existing", id, "\n")
      }
    }
    
    if (is.null(result)) {
      
      result <- fit_candidate_robust(
        name = id,
        objective = objective,
        start = start,
        parameter_names = parameter_names,
        reference_loglik = reference,
        force_multistart = FALSE
      )
    }
    
    saveRDS(
      list(
        key = key,
        result = result
      ),
      path
    )
    
    optimization_attempts[[id]] <<- result$attempts
    
    fit <- result$fit
    
    if (is.null(fit)) {
      
      fit <- list(
        estimate = setNames(start, parameter_names),
        minimum = NA_real_,
        code = NA_integer_,
        hessian = NULL,
        runtime = result$runtime
      )
    }
    
    fit$converged <- isTRUE(result$converged)
    
    fit
  }
  
  
  models$M0 <- fit_candidate(
    name = "M0: Baseline Hurdle Model",
    objective = function(par) {
      nll_hurdle(par, y, x_empty, x_empty)
    },
    start = start0,
    parameter_names = base_names
  )
  
  base_start <- get_start(models$M0, start0)
  
  start1 <- c(
    base_start,
    rep(0, n_beta + n_alpha)
  )
  
  models$M1 <- fit_candidate(
    name = "M1: Hurdle Regression",
    objective = function(par) {
      nll_hurdle(par, y, x, z)
    },
    start = start1,
    parameter_names = c(
      base_names,
      beta_names,
      alpha_names
    )
  )
  
  start2 <- c(
    base_start,
    atanh(0.95),
    log(0.2)
  )
  
  models$M2 <- fit_candidate(
    name = "M2: Baseline SSM",
    objective = function(par) {
      nll_ssm(par, y, grid)
    },
    start = start2,
    parameter_names = ssm_names
  )
  
  regression_start <- get_start(models$M1, start1)
  latent_start <- get_start(models$M2, start2)
  
  start3 <- c(
    regression_start[1:3],
    latent_start[4:5],
    regression_start[-(1:3)]
  )
  
  models$M3 <- fit_candidate(
    name = "M3: SSM with Temporal Covariates",
    objective = function(par) {
      nll_ssm_zero_cov(par, y, x, z, grid)
    },
    start = start3,
    parameter_names = c(
      ssm_names,
      beta_names,
      alpha_names
    )
  )
  
  start4 <- c(
    get_start(models$M3, start3),
    -1
  )
  
  models$M4 <- fit_candidate(
    name = "M4: SSM with State-Dependent Zeros",
    objective = function(par) {
      nll_ssm_state_zero(par, y, x, z, grid)
    },
    start = start4,
    parameter_names = c(
      ssm_names,
      beta_names,
      alpha_names,
      "gamma_zero"
    )
  )
  
  if (uncertainty_available) {
    
    x_uncertainty <- cbind(
      x,
      uncertainty = data$uncertainty_scaled
    )
    
    uncertainty_available <- (
      qr(cbind(1, x_uncertainty))$rank ==
        ncol(x_uncertainty) + 1
    )
    
    if (uncertainty_available) {
      
      start5 <- append(
        get_start(models$M4, start4),
        0,
        after = 5 + n_beta
      )
      
      models$M5 <- fit_candidate(
        name = "M5: SSM with Market Uncertainty",
        objective = function(par) {
          nll_ssm_state_zero(
            par,
            y,
            x_uncertainty,
            z,
            grid
          )
        },
        start = start5,
        parameter_names = c(
          ssm_names,
          beta_names,
          "beta_uncertainty",
          alpha_names,
          "gamma_zero"
        )
      )
    }
  }
  
  if (!uncertainty_available) {
    cat("\nM5 skipped: uncertainty unavailable or collinear.\n")
  }
  
  model_labels <- c(
    M0 = "Baseline Hurdle Model",
    M1 = "Hurdle Regression",
    M2 = "Baseline SSM",
    M3 = "SSM with Temporal Covariates",
    M4 = "SSM with State-Dependent Zeros",
    M5 = "SSM with Market Uncertainty"
  )
  
  comparison <- bind_rows(
    lapply(names(models), function(name) {
      
      fit <- models[[name]]
      
      k <- length(fit$estimate)
      
      tibble(
        model = name,
        specification = unname(model_labels[name]),
        n_observations = length(y),
        n_parameters = k,
        logLik = if (fit$converged) {
          -fit$minimum
        } else NA_real_,
        AIC = if (fit$converged) {
          2 * fit$minimum + 2 * k
        } else NA_real_,
        BIC = if (fit$converged) {
          2 * fit$minimum + log(length(y)) * k
        } else NA_real_,
        convergence = fit$code,
        converged = fit$converged,
        runtime = fit$runtime
      )
    })
  )
  
  if (any(comparison$converged)) {
    
    comparison <- comparison |>
      mutate(
        delta_AIC = AIC - min(AIC, na.rm = TRUE),
        delta_BIC = BIC - min(BIC, na.rm = TRUE)
      )
    
    best_model <- comparison$model[
      which.min(comparison[[criterion]])
    ]
    
  } else {
    
    comparison$delta_AIC <- NA_real_
    comparison$delta_BIC <- NA_real_
    
    best_model <- NA_character_
  }
  
  parameters <- bind_rows(
    lapply(names(models), function(name) {
      extract_parameters(models[[name]], name)
    })
  )
  
  latent_parameters <- bind_rows(
    lapply(
      intersect(names(models), c("M2", "M3", "M4", "M5")),
      function(name) {
        
        fit <- models[[name]]
        par <- fit$estimate
        
        phi <- tanh(par[["atanh_phi"]])
        
        tibble(
          model = name,
          sigma = exp(par[["log_sigma"]]),
          phi = phi,
          sigma_s = exp(par[["log_sigma_s"]]),
          gamma_zero = if ("gamma_zero" %in% names(par)) {
            par[["gamma_zero"]]
          } else NA_real_,
          half_life_hours = if (phi > 0 && phi < 1) {
            log(0.5) / log(phi)
          } else NA_real_,
          converged = fit$converged
        )
      }
    )
  )
  
  write_csv(
    comparison,
    file.path(model_dir, "comparison.csv")
  )
  
  write_csv(
    parameters,
    file.path(model_dir, "parameters.csv")
  )
  
  write_csv(
    latent_parameters,
    file.path(model_dir, "latent_parameters.csv")
  )
  
  write_csv(
    bind_rows(optimization_attempts),
    file.path(model_dir, "optimization_attempts.csv")
  )
  
  model_results <- list(
    models = models,
    optimization_attempts = optimization_attempts,
    data = data,
    grid = grid,
    temporal_covariates = colnames(x),
    comparison = comparison,
    parameters = parameters,
    latent_parameters = latent_parameters,
    criterion = criterion,
    best_model = best_model,
    model = if (!is.na(best_model)) {
      models[[best_model]]
    } else NULL
  )
  
  saveRDS(
    model_results,
    file.path(model_dir, "results.rds")
  )
  
  cat("\nModel comparison:\n")
  print(comparison, width = Inf)
  
  cat("\nLatent parameters:\n")
  print(latent_parameters, width = Inf)
  
  cat(
    "\nSelected model (", criterion, "): ",
    best_model, "\n", sep = ""
  )
  
  model_results
}