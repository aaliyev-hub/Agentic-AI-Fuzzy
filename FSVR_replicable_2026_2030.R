# ==============================================================
# Fuzzy Support Vector Regression (FSVR) — replicable version
# 8 indicators, Azerbaijan, recursive forecast 2026–2030
#
# Model (Lin & Wang, 2002; Smola & Schölkopf, 2004):
#   min 1/2||w||^2 + C sum_i mu_i (xi_i + xi_i*)
#   s.t. |y_i - (w'phi(x_i) + b)| <= eps + slack,  slack >= 0
#   dual box: 0 <= a_i, a_i* <= C mu_i,  sum (a_i - a_i*) = 0
#   f(x) = sum (a_i - a_i*) K(x_i, x) + b,  K = exp(-gamma ||x_i - x||^2)
#
# Every parameter is either selected from the data by leave-one-out
# cross-validation or fixed by a stated, cited rule (see PARAMETERS).
#
# Replicability
#   * No step is random: the solver, the grid search and the
#     cross-validation are deterministic. The seed below is set only
#     as a safeguard and is recorded in the output.
#   * Grid search uses the one-standard-error rule; ties go to the
#     first (simplest) setting in the grid.
#   * Base R only — no packages to install. Results do not depend on
#     package versions; sessionInfo() is written to a log file.
#   * The Python script fsvr_replicable_2026_2030.py gives identical
#     numbers.
# ==============================================================

SEED <- 2026
set.seed(SEED)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

library(stats)   # sd(), median()  — base R
library(utils)   # write.csv()     — base R

# ==============================================================
# PARAMETERS
# ==============================================================
# Hyper-parameter grids: exponentially spaced, as recommended for SVM
# grid search (Hsu, Chang & Lin, 2003). Ordered from simplest to most
# flexible so that ties go to the simpler model.
GRID_C     <- c(1, 3.16, 10, 31.6, 100)   # 10^(0, 0.5, 1, 1.5, 2)
GRID_EPS   <- c(0.2, 0.1, 0.05)           # in SD units of the target
GRID_GAMMA <- c(0.1, 0.316, 1, 3.16)      # centred on 1/(p*Var(x)) = 1
GRID_SIGMA <- c(1, 0.75, 0.5, 0.25)       # membership floor; 1 = plain SVR

LAG        <- 1        # max lag the data allow (6 years -> 5 pairs)
H          <- 5        # forecast horizon 2026–2030
LEVEL      <- 0.80     # interval coverage
Z          <- qnorm(1 - (1 - LEVEL) / 2)   # 1.2816 for 80 %

# Numerical settings (affect accuracy only, not the model)
RIDGE      <- 1e-6     # makes the dual Hessian strictly positive definite
QP_TOL     <- 1e-10    # interior-point convergence tolerance
SV_TOL     <- 1e-6     # threshold for "strictly inside the bounds"

# Direction: +1 = higher is better, -1 = lower is better
direction <- c(GDP = 1, Inflation = -1, Exchange_Rate = 1, Unemployment = -1,
               Budget_Balance = 1, Current_Account = 1, FX_Reserves = 1, FDI_Inflow = 1)

# Non-negativity only where the quantity cannot be negative by definition
nonneg <- c("Unemployment", "FX_Reserves", "FDI_Inflow")

# ==============================================================
# 1. Data
# ==============================================================
data <- data.frame(
  Year            = 2020:2025,
  GDP             = c(-4.20, 5.60, 4.70, 1.40, 4.10, 3.50),
  Inflation       = c(2.76, 6.66, 13.90, 8.80, 2.20, 5.70),
  Exchange_Rate   = c(1.70, 1.70, 1.70, 1.70, 1.70, 1.70),
  Unemployment    = c(7.20, 6.00, 5.60, 5.50, 5.30, 5.20),
  Budget_Balance  = c(-2.40, -1.10, -1.00, -1.00, -0.40, 0.40),
  Current_Account = c(-0.5, 15.1, 29.8, 11.5, 6.3, 5.5),
  FX_Reserves     = c(50.00, 53.00, 67.00, 69.00, 71.00, 80.00),
  FDI_Inflow      = c(4.5, 4.8, 6.3, 6.6, 7.5, 6.60)
)

# ==============================================================
# 2. Fuzzy memberships — linear in time (Lin & Wang, 2002, eq. for
#    time-series data): the newest year gets 1, the oldest gets sigma.
#    sigma is selected by cross-validation; sigma = 1 is plain SVR.
# ==============================================================
membership <- function(n, sigma) {
  if (n == 1) return(1)
  sigma + (1 - sigma) * (0:(n - 1)) / (n - 1)
}

# ==============================================================
# 3. QP solver (primal-dual interior point, base R)
#    min 1/2 x'Hx - d'x  s.t.  a'x = 0,  0 <= x <= u
# ==============================================================
solve_qp_box <- function(H, d, a, u, tol = QP_TOL, max_iter = 200) {
  n <- length(d)
  x <- u / 2; s <- u - x; z <- rep(1, n); w <- rep(1, n); y <- 0
  for (it in 1:max_iter) {
    r_d <- as.vector(H %*% x) - d - a * y - z + w
    r_p <- sum(a * x)
    gap <- (sum(x * z) + sum(s * w)) / (2 * n)
    if (max(abs(r_d)) < tol && abs(r_p) < tol && gap < tol) break
    sig <- 0.1 * gap
    D   <- z / x + w / s
    rhs <- -r_d + (sig / x - z) - (sig / s - w)
    R   <- chol(H + diag(D, n))
    Mi  <- function(v) backsolve(R, forwardsolve(t(R), v))
    Mr  <- Mi(rhs); Ma <- Mi(a)
    dy  <- (-r_p - sum(a * Mr)) / sum(a * Ma)
    dx  <- Mr + Ma * dy
    dz  <- (sig - x * z - z * dx) / x
    dw  <- (sig - s * w + w * dx) / s
    step <- function(v, dv) { k <- dv < 0; if (any(k)) min(1, 0.995 * min(-v[k] / dv[k])) else 1 }
    t <- min(step(x, dx), step(s, -dx), step(z, dz), step(w, dw))
    x <- x + t * dx; s <- u - x; y <- y + t * dy; z <- z + t * dz; w <- w + t * dw
  }
  x
}

# ==============================================================
# 4. FSVR fit / predict
# ==============================================================
rbf <- function(A, B, gamma) {
  d2 <- outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B)
  exp(-gamma * pmax(d2, 0))
}

train_fsvr <- function(X, y, mu, C, epsilon, gamma) {
  n <- nrow(X); K <- rbf(X, X, gamma)
  Hm <- rbind(cbind(K, -K), cbind(-K, K))
  Hm <- Hm + diag(RIDGE * max(1, max(abs(Hm))), 2 * n)
  sol <- solve_qp_box(Hm, c(y - epsilon, -y - epsilon),
                      a = c(rep(1, n), rep(-1, n)), u = rep(C * mu, 2))
  a <- sol[1:n]; a_s <- sol[(n + 1):(2 * n)]; coef <- a - a_s
  g <- y - as.vector(K %*% coef)                 # y_i - sum_j coef_j K_ij
  ub <- C * mu; tol <- SV_TOL * C
  # Bias (LIBSVM rule, Chang & Lin 2011): average over free SVs;
  # if none, midpoint of the interval allowed by the KKT conditions.
  free_a <- a   > tol & a   < ub - tol
  free_s <- a_s > tol & a_s < ub - tol
  if (any(free_a | free_s)) {
    b <- mean(c(g[free_a] - epsilon, g[free_s] + epsilon))
  } else {
    lo <- c(g[a   <= tol] - epsilon, g[a_s >= ub - tol] + epsilon)
    hi <- c(g[a   >= ub - tol] - epsilon, g[a_s <= tol] + epsilon)
    b  <- (max(lo, -Inf) + min(hi, Inf)) / 2
    if (!is.finite(b)) b <- median(g)
  }
  list(X = X, coef = coef, b = b, gamma = gamma)
}

predict_fsvr <- function(m, newX) as.vector(rbf(newX, m$X, m$gamma) %*% m$coef) + m$b

# ==============================================================
# 5. Model selection by leave-one-out CV
#    LOO is valid for purely autoregressive models (Bergmeir, Hyndman
#    & Koo, 2018). Criterion: unweighted LOO mean squared error, so that
#    settings with different memberships are compared on the same scale.
# ==============================================================
GRID <- expand.grid(sigma = GRID_SIGMA, gamma = GRID_GAMMA, eps = GRID_EPS, C = GRID_C)
GRID <- GRID[, c("C", "eps", "gamma", "sigma")]   # row order = simplest first

loo_resid <- function(X, y, p) {
  mu <- membership(length(y), p$sigma)
  sapply(seq_along(y), function(i) {
    m <- train_fsvr(X[-i, , drop = FALSE], y[-i], mu[-i], p$C, p$eps, p$gamma)
    y[i] - predict_fsvr(m, X[i, , drop = FALSE])
  })
}

# One-standard-error rule (Breiman et al., 1984; Hastie, Tibshirani &
# Friedman, 2009, sec. 7.10): among settings whose LOO mean squared
# error is within one standard error of the best, take the simplest
# (first in GRID order: smaller C, wider eps, smaller gamma, sigma = 1).
select_params <- function(X, y) {
  R   <- sapply(seq_len(nrow(GRID)), function(j) loo_resid(X, y, GRID[j, ]))
  mse <- colMeans(R^2)
  se  <- apply(R^2, 2, sd) / sqrt(nrow(R))
  best <- which.min(mse)
  j    <- which(mse <= mse[best] + se[best])[1]
  list(p = GRID[j, ], rmse = sqrt(mse[j]))
}

# Honest error for the interval: nested LOO (selection redone without
# the held-out year), so the interval is not narrowed by the grid search.
nested_loo_rmse <- function(X, y) {
  r <- sapply(seq_along(y), function(i) {
    sel <- select_params(X[-i, , drop = FALSE], y[-i])$p
    mu  <- membership(length(y) - 1, sel$sigma)
    m   <- train_fsvr(X[-i, , drop = FALSE], y[-i], mu, sel$C, sel$eps, sel$gamma)
    y[i] - predict_fsvr(m, X[i, , drop = FALSE])
  })
  sqrt(mean(r^2))
}

# ==============================================================
# 6. Forecast one indicator
# ==============================================================
forecast_fsvr <- function(values, name) {
  years <- 2025 + 1:H
  if (sd(values) < 1e-8) {                         # pegged exchange rate
    return(list(table = data.frame(Year = years, Point = values[1], Min = values[1], Max = values[1]),
                info  = data.frame(Indicator = name, C = NA, eps = NA, gamma = NA, sigma = NA,
                                   LOO_RMSE = 0, Nested_LOO_RMSE = 0)))
  }
  m0 <- mean(values); s0 <- sd(values)
  zv <- (values - m0) / s0
  X  <- matrix(zv[1:(length(zv) - LAG)], ncol = 1)  # y_{t-1}
  y  <- zv[(LAG + 1):length(zv)]                     # y_t

  sel <- select_params(X, y); p <- sel$p
  mu  <- membership(length(y), p$sigma)
  fit <- train_fsvr(X, y, mu, p$C, p$eps, p$gamma)
  err <- nested_loo_rmse(X, y)                       # std. units

  last <- zv[length(zv)]; pts <- numeric(H)
  for (h in 1:H) { last <- predict_fsvr(fit, matrix(last, 1)); pts[h] <- last }

  point <- pts * s0 + m0
  half  <- Z * err * s0 * sqrt(1:H)
  lo <- point - half; hi <- point + half
  if (name %in% nonneg) { point <- pmax(point, 0); lo <- pmax(lo, 0); hi <- pmax(hi, 0) }

  out <- data.frame(Year = years, Point = point, Min = lo, Max = hi)
  stopifnot(all(out$Min <= out$Point & out$Point <= out$Max))
  list(table = out,
       info  = data.frame(Indicator = name, C = p$C, eps = p$eps, gamma = p$gamma,
                          sigma = p$sigma, LOO_RMSE = sel$rmse * s0,
                          Nested_LOO_RMSE = err * s0))
}

# ==============================================================
# 7. Run
# ==============================================================
inds <- names(direction)
res  <- setNames(lapply(inds, function(k) forecast_fsvr(data[[k]], k)), inds)

cat(sprintf("FSVR forecasts 2026-2030 | seed = %d | %d%% intervals\n", SEED, round(100 * LEVEL)))
params <- do.call(rbind, lapply(res, `[[`, "info"))
cat("\nSelected parameters (leave-one-out CV):\n")
print(format(params, digits = 4), row.names = FALSE)

for (k in inds) {
  f <- res[[k]]$table
  cat(sprintf("\n%s (2025 actual: %.2f)\n", k, tail(data[[k]], 1)))
  for (i in seq_len(nrow(f)))
    cat(sprintf("  %d: %8.2f  [%8.2f, %8.2f]\n", f$Year[i], f$Point[i], f$Min[i], f$Max[i]))
}

table4 <- do.call(rbind, lapply(inds, function(k) {
  r <- res[[k]]$table[H, ]
  data.frame(Indicator = k, Forecast = round(r$Point, 2),
             Pessimistic = round(if (direction[k] > 0) r$Min else r$Max, 2),
             Optimistic  = round(if (direction[k] > 0) r$Max else r$Min, 2))
}))
cat("\nTable 4. FSVR forecast results (2030)\n")
print(table4, row.names = FALSE)

full <- do.call(rbind, lapply(inds, function(k) cbind(Indicator = k, res[[k]]$table)))
write.csv(full,   "FSVR_forecasts_2026_2030.csv", row.names = FALSE)
write.csv(table4, "FSVR_Table4_2030.csv",         row.names = FALSE)
write.csv(params, "FSVR_selected_parameters.csv", row.names = FALSE)
writeLines(c(sprintf("seed: %d", SEED), capture.output(sessionInfo())), "FSVR_session_info.txt")
