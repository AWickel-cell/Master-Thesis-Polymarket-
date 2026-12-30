library(dplyr)

check_fit <- function(fit, parameter_names) {
  
  if (is.null(fit)) {
    return(list(
      converged = FALSE,
      boundary = NA,
      boundary_critical = NA,
      hessian_ok = FALSE,
      gradient_max = NA_real_,
      valid = FALSE
    ))
  }
  
  par <- setNames(fit$estimate, parameter_names)
  
  converged <- fit$code %in% c(1, 2) &&
    is.finite(fit$minimum) &&
    fit$minimum < 1e12 &&
    all(is.finite(par))
  
  boundary <- FALSE
  boundary_critical <- FALSE
  
  if ("atanh_phi" %in% names(par)) {
    
    phi <- abs(tanh(par["atanh_phi"]))
    
    boundary <- boundary ||
      phi >= 0.9985
    
    boundary_critical <- boundary_critical ||
      phi >= 0.99899
  }
  
  if ("log_sigma_s" %in% names(par)) {
    
    sigma_s <- exp(par["log_sigma_s"])
    
    sigma_s_boundary <- sigma_s <= 0.0105 ||
      sigma_s >= 4.95
    
    boundary <- boundary || sigma_s_boundary
    
    boundary_critical <- boundary_critical ||
      sigma_s_boundary
  }
  
  if ("log_sigma" %in% names(par)) {
    
    sigma_boundary <- exp(par["log_sigma"]) <= 0.0105
    
    boundary <- boundary || sigma_boundary
    
    boundary_critical <- boundary_critical ||
      sigma_boundary
  }
  
  hessian_ok <- tryCatch({
    
    stopifnot(
      is.matrix(fit$hessian),
      all(is.finite(fit$hessian))
    )
    
    chol(fit$hessian)
    TRUE
    
  }, error = function(e) FALSE)
  
  gradient_max <- if (
    length(fit$gradient) > 0 &&
    all(is.finite(fit$gradient))
  ) {
    max(abs(fit$gradient))
  } else {
    NA_real_
  }
  
  list(
    converged = converged,
    boundary = boundary,
    boundary_critical = boundary_critical,
    hessian_ok = hessian_ok,
    gradient_max = gradient_max,
    valid = isTRUE(
      converged &&
        !boundary_critical &&
        hessian_ok
    )
  )
}


generate_start_values <- function(start, parameter_names) {
  
  stopifnot(
    length(start) == length(parameter_names),
    all(is.finite(start))
  )
  
  start <- setNames(as.numeric(start), parameter_names)
  
  starts <- list(default = start)
  
  if ("gamma_zero" %in% parameter_names) {
    
    for (gamma in c(-1, -2, 0, 1)) {
      
      alternative <- start
      alternative["gamma_zero"] <- gamma
      
      starts[[paste0("gamma_", gamma)]] <- alternative
    }
  }
  
  if (all(c(
    "atanh_phi",
    "log_sigma_s"
  ) %in% parameter_names)) {
    
    alternative <- start
    alternative["atanh_phi"] <- atanh(0.95)
    alternative["log_sigma_s"] <- log(0.2)
    
    starts[["lower_persistence"]] <- alternative
    
    alternative <- start
    alternative["atanh_phi"] <- atanh(0.99)
    alternative["log_sigma_s"] <- log(0.1)
    
    starts[["higher_persistence"]] <- alternative
  }
  
  if (all(c(
    "gamma_zero",
    "atanh_phi",
    "log_sigma_s"
  ) %in% parameter_names)) {
    
    alternative <- start
    alternative["gamma_zero"] <- -1
    alternative["atanh_phi"] <- atanh(0.99)
    alternative["log_sigma_s"] <- log(0.1)
    
    starts[["combined_negative"]] <- alternative
    
    alternative <- start
    alternative["gamma_zero"] <- 1
    alternative["atanh_phi"] <- atanh(0.99)
    alternative["log_sigma_s"] <- log(0.1)
    
    starts[["combined_positive"]] <- alternative
  }
  
  starts <- starts[
    !duplicated(lapply(starts, unname))
  ]
  
  starts
}


fit_candidate_robust <- function(name,
                                 objective,
                                 start,
                                 parameter_names,
                                 reference_loglik = NULL,
                                 force_multistart = FALSE,
                                 max_attempts = 8,
                                 tolerance = 0.01) {
  
  stopifnot(
    max_attempts >= 1,
    tolerance >= 0
  )
  
  starts <- generate_start_values(
    start,
    parameter_names
  )
  
  starts <- head(starts, max_attempts)
  
  fits <- list()
  attempts <- list()
  
  total_start <- Sys.time()
  
  for (i in seq_along(starts)) {
    
    cat(
      "\nFitting", name,
      "- attempt", i,
      "of", length(starts),
      "(", names(starts)[i], ")\n"
    )
    
    attempt_start <- Sys.time()
    
    fit <- tryCatch(
      
      nlm(
        f = objective,
        p = starts[[i]],
        hessian = TRUE,
        iterlim = 500
      ),
      
      error = function(e) {
        cat(
          "Optimization error:",
          conditionMessage(e),
          "\n"
        )
        
        NULL
      }
    )
    
    runtime <- as.numeric(
      difftime(
        Sys.time(),
        attempt_start,
        units = "secs"
      )
    )
    
    checks <- check_fit(
      fit,
      parameter_names
    )
    
    loglik <- if (is.null(fit)) {
      NA_real_
    } else {
      -fit$minimum
    }
    
    nested_ok <- is.null(reference_loglik) ||
      (
        is.finite(loglik) &&
          loglik >= reference_loglik - tolerance
      )
    
    valid <- checks$valid && nested_ok
    
    if (!is.null(fit)) {
      names(fit$estimate) <- parameter_names
    }
    
    fits[i] <- list(fit)
    
    attempts[[i]] <- tibble(
      model = name,
      attempt = i,
      start_type = names(starts)[i],
      logLik = loglik,
      convergence = if (is.null(fit)) {
        NA_integer_
      } else {
        fit$code
      },
      converged = checks$converged,
      boundary = checks$boundary,
      boundary_critical = checks$boundary_critical,
      hessian_ok = checks$hessian_ok,
      gradient_max = checks$gradient_max,
      nested_ok = nested_ok,
      valid = valid,
      runtime = runtime
    )
    
    print(attempts[[i]], width = Inf)
    
    if (valid && !force_multistart) {
      break
    }
  }
  
  attempt_table <- bind_rows(attempts)
  
  valid_attempts <- which(attempt_table$valid)
  
  if (length(valid_attempts) > 0) {
    
    best_index <- valid_attempts[
      which.max(attempt_table$logLik[valid_attempts])
    ]
    
  } else {
    
    finite_attempts <- which(
      is.finite(attempt_table$logLik)
    )
    
    best_index <- if (length(finite_attempts) > 0) {
      
      finite_attempts[
        which.max(attempt_table$logLik[finite_attempts])
      ]
      
    } else {
      NA_integer_
    }
  }
  
  best_fit <- if (is.na(best_index)) {
    NULL
  } else {
    fits[[best_index]]
  }
  
  total_runtime <- as.numeric(
    difftime(
      Sys.time(),
      total_start,
      units = "secs"
    )
  )
  
  attempt_table$selected <- FALSE
  
  if (!is.na(best_index)) {
    attempt_table$selected[best_index] <- TRUE
  }
  
  converged <- length(valid_attempts) > 0
  
  if (!is.null(best_fit)) {
    best_fit$runtime <- total_runtime
    best_fit$converged <- converged
  }
  
  if (converged &&
      isTRUE(attempt_table$boundary[best_index])) {
    
    warning(
      paste("Boundary warning for", name),
      call. = FALSE
    )
  }
  
  if (!converged) {
    warning(
      paste("No valid optimization result for", name),
      call. = FALSE
    )
  }
  
  list(
    name = name,
    fit = best_fit,
    converged = converged,
    runtime = total_runtime,
    attempts = attempt_table,
    fits = fits
  )
}