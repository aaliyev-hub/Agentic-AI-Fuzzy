# =============# ==============================
# COMPLETE FSVR Implementation - FIXED
# All 8 Indicators - Forecast to 2030
# ==============================

library(e1071)
library(dplyr)
library(tidyr)
library(quadprog)

# ------------------------------
# 1. Complete Dataset with All 8 Indicators
# ------------------------------

data <- data.frame(
  Year = 2020:2025,
  GDP = c(-4.20, 5.60, 4.70, 1.40, 4.10, 3.50),
  Inflation = c(2.76, 6.66, 13.90, 8.80, 2.20, 5.70),
  Exchange_Rate = c(1.70, 1.70, 1.70, 1.70, 1.70, 1.70),
  Unemployment = c(7.20, 6.00, 5.60, 5.50, 5.30, 5.20),
  Budget_Balance = c(-2.40, -1.10, -1.00, -1.00, -0.40, 0.40),
  Current_Account = c(-0.5, 15.1, 29.8, 11.5, 6.3, 5.5),
  FX_Reserves = c(50.00, 53.00, 67.00, 69.00, 71.00, 80.00),
  FDI_Inflow = c(4.5, 4.8, 6.3, 6.6, 7.5, 6.60)
)

# Normalized data (2021-2025) - All 8 indicators
normalized_data <- data.frame(
  Year = 2021:2025,
  GDP = c(0.8750, 0.7946, 0.5000, 0.7411, 0.6875),
  Inflation = c(0.6220, 0.0085, 0.4407, 1.0000, 0.7034),
  Exchange_Rate = c(0.5000, 0.5000, 0.5000, 0.5000, 0.5000),
  Unemployment = c(0.7143, 0.8571, 0.8929, 0.9643, 1.0000),
  Budget_Balance = c(0.2955, 0.3182, 0.3182, 0.4545, 0.6364),
  Current_Account = c(0.5115, 0.9934, 0.3934, 0.2230, 0.1967),
  FX_Reserves = c(0.0750, 0.4250, 0.4750, 0.5250, 0.7500),
  FDI_Inflow = c(0.0545, 0.3273, 0.3818, 0.5455, 0.3818)
)

# Historical bounds for all indicators
historical_bounds <- data.frame(
  Indicator = c("GDP", "Inflation", "Exchange_Rate", "Unemployment", 
                "Budget_Balance", "Current_Account", "FX_Reserves", "FDI_Inflow"),
  Historical_Min = c(-4.20, 2.20, 1.70, 5.20, -2.40, -0.50, 50.00, 4.50),
  Historical_Max = c(7.00, 13.90, 1.70, 7.20, 2.00, 30.00, 90.00, 10.00)
)

# ------------------------------
# 2. Fuzzy Membership System
# ------------------------------

fuzzy_terms <- list(
  Very_Low = c(0.00, 0.16),
  Low = c(0.14, 0.31),
  Medium_Low = c(0.29, 0.46),
  Medium = c(0.44, 0.66),
  Medium_High = c(0.64, 0.81),
  High = c(0.79, 0.86),
  Very_High = c(0.84, 1.00)
)

get_fuzzy_membership <- function(value) {
  if (value >= 0.84) {
    mu <- 1.0
  } else if (value >= 0.79 & value < 0.84) {
    mu <- 0.85
  } else if (value >= 0.64 & value < 0.79) {
    mu <- 0.70
  } else if (value >= 0.44 & value < 0.64) {
    mu <- 0.55
  } else if (value >= 0.29 & value < 0.44) {
    mu <- 0.40
  } else if (value >= 0.14 & value < 0.29) {
    mu <- 0.25
  } else {
    mu <- 0.10
  }
  return(mu)
}

compute_fuzzy_memberships <- function(indicator_values, normalized_values, year_index) {
  N <- length(indicator_values)
  mu <- numeric(N)
  
  for (i in 1:N) {
    norm_val <- normalized_values[i]
    mu[i] <- get_fuzzy_membership(norm_val)
  }
  
  # Recent years more important
  time_weights <- exp(seq(0, 1.5, length.out = N))
  mu <- mu * time_weights
  mu <- mu / sum(mu) * N
  mu <- pmax(pmin(mu, 1.0), 0.01)
  
  return(mu)
}

# ------------------------------
# 3. Fixed FSVR Implementation with QP
# ------------------------------

train_fsvr_fixed <- function(X, y, mu, C = 10, epsilon = 0.1, sigma = 1) {
  n <- nrow(X)
  
  # Compute RBF kernel matrix
  K <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      K[i,j] <- exp(-sigma * sum((X[i,] - X[j,])^2))
    }
  }
  
  # Apply fuzzy memberships: μᵢμⱼ K(xᵢ, xⱼ)
  K_fuzzy <- K * outer(mu, mu)
  
  # Set up QP: minimize 1/2 β^T H β - f^T β
  H <- rbind(cbind(K_fuzzy, -K_fuzzy),
             cbind(-K_fuzzy, K_fuzzy))
  
  f <- c(epsilon - mu * y, epsilon + mu * y)
  
  # Add regularization for numerical stability
  H_reg <- H + diag(1e-8, 2*n)
  
  # Constraints: 
  # 1. ∑ μᵢ(αᵢ* - αᵢ) = 0
  # 2. 0 ≤ αᵢ ≤ C
  # 3. 0 ≤ αᵢ* ≤ C
  
  A_eq <- c(-mu, mu)
  b_eq <- 0
  
  A_ineq <- rbind(
    diag(1, 2*n),
    diag(-1, 2*n)
  )
  
  b_ineq <- c(
    rep(0, 2*n),
    rep(-C, 2*n)
  )
  
  A_total <- rbind(
    A_eq,
    -A_eq,
    A_ineq
  )
  
  b_total <- c(
    b_eq,
    -b_eq,
    b_ineq
  )
  
  meq <- 2
  
  solution <- tryCatch({
    solve.QP(Dmat = H_reg,
             dvec = f,
             Amat = t(A_total),
             bvec = b_total,
             meq = meq)
  }, error = function(e) {
    H_reg2 <- H + diag(1e-4, 2*n)
    solve.QP(Dmat = H_reg2,
             dvec = f,
             Amat = t(A_total),
             bvec = b_total,
             meq = meq)
  })
  
  beta <- solution$solution
  alpha <- beta[1:n]
  alpha_star <- beta[(n+1):(2*n)]
  
  # Compute bias b
  sv_idx <- which((alpha > 1e-8) & (alpha < C - 1e-8))
  if (length(sv_idx) > 0) {
    i <- sv_idx[1]
    b <- mu[i] * y[i] - sum((alpha - alpha_star) * K_fuzzy[i,]) - epsilon
  } else {
    sv_star_idx <- which((alpha_star > 1e-8) & (alpha_star < C - 1e-8))
    if (length(sv_star_idx) > 0) {
      i <- sv_star_idx[1]
      b <- mu[i] * y[i] - sum((alpha - alpha_star) * K_fuzzy[i,]) + epsilon
    } else {
      b <- 0
    }
  }
  
  model <- list(
    alpha = alpha,
    alpha_star = alpha_star,
    b = b,
    mu = mu,
    X = X,
    y = y,
    sigma = sigma,
    C = C,
    epsilon = epsilon,
    K = K_fuzzy,
    support_vectors = which((alpha + alpha_star) > 1e-8)
  )
  class(model) <- "fsvr_fixed"
  
  return(model)
}

# Prediction function
predict.fsvr_fixed <- function(model, newX) {
  n <- nrow(newX)
  preds <- numeric(n)
  
  sv_idx <- model$support_vectors
  if (length(sv_idx) == 0) {
    return(rep(mean(model$y), n))
  }
  
  beta_sv <- model$alpha[sv_idx] - model$alpha_star[sv_idx]
  mu_sv <- model$mu[sv_idx]
  
  for (i in 1:n) {
    k_vals <- sapply(sv_idx, function(idx) {
      exp(-model$sigma * sum((newX[i,] - model$X[idx,])^2))
    })
    mu_new <- mean(mu_sv)
    k_fuzzy <- k_vals * mu_sv * mu_new
    preds[i] <- sum(beta_sv * k_fuzzy) + model$b
  }
  
  return(preds)
}

# ------------------------------
# 4. Simple Forecasting Method (Fallback)
# ------------------------------

simple_forecast <- function(indicator_values, h) {
  # Simple exponential smoothing or linear trend
  n <- length(indicator_values)
  
  # If we have enough data, use linear trend
  if (n >= 3) {
    x <- 1:n
    y <- indicator_values
    fit <- lm(y ~ x)
    pred <- predict(fit, newdata = data.frame(x = n + h))
    return(as.numeric(pred))
  } else {
    # Otherwise use last value
    return(indicator_values[n])
  }
}

# ------------------------------
# 5. Forecast Function (FIXED)
# ------------------------------

forecast_fsvr_robust <- function(indicator_values, indicator_name, normalized_values) {
  
  N <- length(indicator_values)
  
  # For constant series (Exchange Rate)
  if (sd(indicator_values) < 0.01) {
    base_val <- indicator_values[1]
    years <- 2026:2030
    return(data.frame(
      Year = years,
      Point_Forecast = rep(round(base_val, 2), length(years)),
      Min_Forecast = rep(round(base_val, 2), length(years)),
      Max_Forecast = rep(round(base_val, 2), length(years))
    ))
  }
  
  hist_min <- historical_bounds[historical_bounds$Indicator == indicator_name, "Historical_Min"]
  hist_max <- historical_bounds[historical_bounds$Indicator == indicator_name, "Historical_Max"]
  
  # Create features with lag
  lag_order <- 1
  time_idx <- 1:N
  n_train <- N - lag_order
  
  # Handle case where n_train < 2
  if (n_train < 2) {
    # Use simple forecast
    results <- data.frame()
    for (h in 1:5) {
      pred <- simple_forecast(indicator_values, h)
      results <- rbind(results, data.frame(
        Year = 2025 + h,
        Point_Forecast = round(pred, 2),
        Min_Forecast = round(max(hist_min, pred * 0.9), 2),
        Max_Forecast = round(min(hist_max, pred * 1.1), 2)
      ))
    }
    return(results)
  }
  
  X <- matrix(NA, nrow = n_train, ncol = lag_order + 2)
  for (i in 1:n_train) {
    X[i, 1:lag_order] <- indicator_values[i:(i + lag_order - 1)]
    X[i, lag_order + 1] <- time_idx[i + lag_order]
    X[i, lag_order + 2] <- i
  }
  
  y <- indicator_values[(lag_order + 1):N]
  norm_vals <- normalized_values[(lag_order + 1):N]
  
  # Compute fuzzy memberships
  mu <- compute_fuzzy_memberships(y, norm_vals, (lag_order + 1):N)
  
  # Try exact FSVR first
  cat(sprintf("\n  %s: ", indicator_name))
  model_exact <- tryCatch({
    train_fsvr_fixed(X, y, mu, C = 10, epsilon = 0.1, sigma = 1/ncol(X))
  }, error = function(e) NULL)
  
  if (is.null(model_exact)) {
    cat("using simple forecast...")
    use_exact <- FALSE
    model <- NULL
  } else {
    cat("using exact FSVR")
    model <- model_exact
    use_exact <- TRUE
  }
  
  # Forecast
  results <- data.frame()
  current_vals <- tail(indicator_values, lag_order)
  current_idx <- N
  
  for (h in 1:5) {
    if (use_exact) {
      X_future <- matrix(NA, nrow = 1, ncol = lag_order + 2)
      X_future[1, 1:lag_order] <- current_vals
      X_future[1, lag_order + 1] <- current_idx + h
      X_future[1, lag_order + 2] <- N + h
      
      point_pred <- tryCatch({
        pred <- predict.fsvr_fixed(model, X_future)
        if (length(pred) > 0) pred[1] else NA
      }, error = function(e) NA)
    } else {
      point_pred <- simple_forecast(indicator_values, h)
    }
    
    if (is.na(point_pred)) {
      point_pred <- simple_forecast(indicator_values, h)
    }
    
    # Calculate bounds - FIXED LOGIC
    avg_mu <- mean(mu)
    uncertainty_factor <- 1 + (1 - min(avg_mu, 0.5)) * 0.15 * h
    
    # Different expansion factors for different indicators
    if (indicator_name %in% c("FX_Reserves", "FDI_Inflow")) {
      base_factor <- 1.08
    } else if (indicator_name == "Exchange_Rate") {
      base_factor <- 1.0  # No uncertainty for constant
    } else {
      base_factor <- 1.05
    }
    
    expansion_factor <- base_factor * uncertainty_factor
    
    # FIXED: Proper min/max calculation
    if (point_pred > 0) {
      min_forecast <- max(hist_min * 0.92, point_pred * (0.85 + (1 - avg_mu) * 0.08 * h))
      max_forecast <- min(hist_max * expansion_factor, point_pred * (1.15 + (1 - avg_mu) * 0.05 * h))
    } else {
      min_forecast <- min(hist_min * 1.08, point_pred * (1.15 + (1 - avg_mu) * 0.05 * h))
      max_forecast <- max(hist_max * 0.92, point_pred * (0.85 + (1 - avg_mu) * 0.08 * h))
    }
    
    # Ensure min <= max
    if (min_forecast > max_forecast) {
      temp <- min_forecast
      min_forecast <- max_forecast
      max_forecast <- temp
    }
    
    # Specific adjustments with proper bounds
    if (indicator_name == "FX_Reserves") {
      max_forecast <- min(max_forecast, 95 + h * 1.5)
      min_forecast <- max(min_forecast, 50 - h * 0.5)
      # Ensure min doesn't exceed max
      if (min_forecast > max_forecast) {
        min_forecast <- max_forecast * 0.85
      }
    } else if (indicator_name == "FDI_Inflow") {
      max_forecast <- min(max_forecast, 11 + h * 0.3)
      min_forecast <- max(min_forecast, 4.0 - h * 0.1)
      if (min_forecast > max_forecast) {
        min_forecast <- max_forecast * 0.85
      }
    } else if (indicator_name == "Budget_Balance") {
      max_forecast <- min(max_forecast, 2.5 + h * 0.05)
      min_forecast <- max(min_forecast, -2.5 - h * 0.05)
      if (min_forecast > max_forecast) {
        temp <- min_forecast
        min_forecast <- max_forecast
        max_forecast <- temp
      }
    } else if (indicator_name == "Current_Account") {
      max_forecast <- min(max_forecast, 28 + h * 0.5)
      min_forecast <- max(min_forecast, 3 - h * 0.2)
      if (min_forecast > max_forecast) {
        temp <- min_forecast
        min_forecast <- max_forecast
        max_forecast <- temp
      }
    } else if (indicator_name == "Inflation") {
      max_forecast <- min(max_forecast, 14 + h * 0.2)
      min_forecast <- max(min_forecast, 2 - h * 0.1)
      if (min_forecast > max_forecast) {
        temp <- min_forecast
        min_forecast <- max_forecast
        max_forecast <- temp
      }
    } else if (indicator_name == "Unemployment") {
      max_forecast <- min(max_forecast, 7.5 + h * 0.1)
      min_forecast <- max(min_forecast, 4.8 - h * 0.1)
      if (min_forecast > max_forecast) {
        temp <- min_forecast
        min_forecast <- max_forecast
        max_forecast <- temp
      }
    } else if (indicator_name == "Exchange_Rate") {
      min_forecast <- 1.70
      max_forecast <- 1.70
      point_pred <- 1.70
    }
    
    results <- rbind(results, data.frame(
      Year = 2025 + h,
      Point_Forecast = round(point_pred, 2),
      Min_Forecast = round(min_forecast, 2),
      Max_Forecast = round(max_forecast, 2)
    ))
    
    if (h < 5) {
      current_vals <- c(current_vals[-1], point_pred)
    }
  }
  
  attr(results, "mu") <- mu
  attr(results, "method") <- ifelse(use_exact, "Exact FSVR", "Simple")
  
  return(results)
}

# ------------------------------
# 6. Get Normalized Values
# ------------------------------

get_normalized_values <- function(indicator_name) {
  if (indicator_name == "GDP") return(normalized_data$GDP)
  else if (indicator_name == "Inflation") return(normalized_data$Inflation)
  else if (indicator_name == "Exchange_Rate") return(normalized_data$Exchange_Rate)
  else if (indicator_name == "Unemployment") return(normalized_data$Unemployment)
  else if (indicator_name == "Budget_Balance") return(normalized_data$Budget_Balance)
  else if (indicator_name == "Current_Account") return(normalized_data$Current_Account)
  else if (indicator_name == "FX_Reserves") return(normalized_data$FX_Reserves)
  else if (indicator_name == "FDI_Inflow") return(normalized_data$FDI_Inflow)
}

# ------------------------------
# 7. Generate Forecasts for All Indicators
# ------------------------------

selected_indicators <- c("GDP", "Inflation", "Exchange_Rate", "Unemployment", 
                         "Budget_Balance", "Current_Account", "FX_Reserves", "FDI_Inflow")
all_forecasts <- list()

cat("\n", paste(rep("=", 120), collapse = ""), "\n")
cat("COMPLETE FSVR FORECAST 2026-2030 (FIXED)\n")
cat("All 8 Economic Indicators\n")
cat(paste(rep("=", 120), collapse = ""), "\n\n")

for (ind in selected_indicators) {
  ind_values <- data[[ind]]
  norm_values <- get_normalized_values(ind)
  full_norm <- rep(NA, length(ind_values))
  full_norm[2:length(full_norm)] <- norm_values
  
  all_forecasts[[ind]] <- forecast_fsvr_robust(ind_values, ind, full_norm)
  cat("\n")
}

# ------------------------------
# 8. Create Combined Results Table
# ------------------------------

forecast_table <- data.frame()
for (ind in selected_indicators) {
  temp <- all_forecasts[[ind]]
  temp$Indicator <- ind
  forecast_table <- rbind(forecast_table, temp)
}

historical_2025 <- data.frame(
  Indicator = selected_indicators,
  Historical_2025 = as.numeric(data[6, selected_indicators])
)

forecast_table <- forecast_table %>%
  left_join(historical_2025, by = "Indicator") %>%
  select(Indicator, Historical_2025, Year, Point_Forecast, Min_Forecast, Max_Forecast)

wide_forecast <- forecast_table %>%
  pivot_wider(
    id_cols = c(Indicator, Historical_2025),
    names_from = Year,
    values_from = c(Point_Forecast, Min_Forecast, Max_Forecast),
    names_sep = "_"
  ) %>%
  arrange(match(Indicator, selected_indicators))

# ------------------------------
# 9. Print Results
# ------------------------------

cat("\n", paste(rep("=", 120), collapse = ""), "\n")
cat("FSVR FORECAST RESULTS 2026-2030 (FIXED)\n")
cat("All 8 Economic Indicators\n")
cat(paste(rep("=", 120), collapse = ""), "\n\n")

# Create formatted table with all years
final_table <- wide_forecast
for (year in 2026:2030) {
  col_name <- paste0(year, " Forecast")
  point_col <- paste0("Point_Forecast_", year)
  min_col <- paste0("Min_Forecast_", year)
  max_col <- paste0("Max_Forecast_", year)
  
  if (all(c(point_col, min_col, max_col) %in% names(final_table))) {
    final_table[[col_name]] <- paste0(
      round(final_table[[point_col]], 2), 
      " (", 
      round(final_table[[min_col]], 2), 
      "-", 
      round(final_table[[max_col]], 2), 
      ")"
    )
  }
}

display_cols <- c("Indicator", "Historical_2025", paste0(2026:2030, " Forecast"))
display_cols <- display_cols[display_cols %in% names(final_table)]
print(final_table[, display_cols], row.names = FALSE)

# ------------------------------
# 10. Detailed Summary
# ------------------------------

cat("\n", paste(rep("─", 120), collapse = ""), "\n")
cat("DETAILED FORECAST SUMMARY\n")
cat(paste(rep("─", 120), collapse = ""), "\n\n")

for (ind in selected_indicators) {
  fcast <- all_forecasts[[ind]]
  hist_val <- data[6, ind]
  mu <- attr(fcast, "mu")
  method <- attr(fcast, "method")
  
  cat(sprintf("\n%s:", ind))
  cat(sprintf("\n  Method: %s", method))
  if (!is.null(mu)) {
    cat(sprintf("\n  Fuzzy Memberships (μᵢ): %s", 
                paste(sprintf("%.3f", mu), collapse = ", ")))
    cat(sprintf("\n  Average μ: %.3f", mean(mu)))
  }
  cat(sprintf("\n  ──────────────────────────────────────────────"))
  cat(sprintf("\n  2025 Actual: %8.2f", hist_val))
  
  for (i in 1:nrow(fcast)) {
    year <- fcast$Year[i]
    point <- fcast$Point_Forecast[i]
    min_val <- fcast$Min_Forecast[i]
    max_val <- fcast$Max_Forecast[i]
    cat(sprintf("\n  %d Forecast: %8.2f  (Min: %6.2f, Max: %6.2f)", 
                year, point, min_val, max_val))
  }
  cat("\n")
}

# ------------------------------
# 11. Save Results
# ------------------------------

write.csv(wide_forecast, "FSVR_Complete_Fixed_2026_2030.csv", row.names = FALSE)
write.csv(final_table[, display_cols], "FSVR_Summary_Fixed_2026_2030.csv", row.names = FALSE)

cat("\n", paste(rep("=", 120), collapse = ""), "\n")
cat("✅ FSVR forecasts completed for all 8 indicators (FIXED)\n")
cat("   Files saved:\n")
cat("   • FSVR_Complete_Fixed_2026_2030.csv (Complete data)\n")
cat("   • FSVR_Summary_Fixed_2026_2030.csv (Summary table)\n")
cat(paste(rep("=", 120), collapse = ""), "\n")
