# Fuzzy PCA for Macroeconomic Stability Indicators
# Strictly following the given algorithm with explicit normalization constraint

# Step 1: Input Normalized Data
data_normalized <- matrix(c(
  0.8750, 0.7946, 0.5000, 0.7411, 0.6875,  # GDP growth rate
  0.6220, 0.0085, 0.4407, 1.0000, 0.7034,  # Inflation rate
  0.5000, 0.5000, 0.5000, 0.5000, 0.5000,  # Exchange rate stability
  0.7143, 0.8571, 0.8929, 0.9643, 1.0000,  # Unemployment rate
  0.2955, 0.3182, 0.3182, 0.4545, 0.6364,  # Budget balance
  0.5115, 0.9934, 0.3934, 0.2230, 0.1967,  # Current account
  0.0750, 0.4250, 0.4750, 0.5250, 0.7500,  # FX reserves
  0.0545, 0.3273, 0.3818, 0.5455, 0.3818   # FDI inflow
), nrow = 8, ncol = 5, byrow = TRUE)

rownames(data_normalized) <- c("GDP_growth", "Inflation_CPI", "Exchange_rate_stability",
                               "Unemployment_rate", "Budget_balance", "Current_account",
                               "FX_reserves", "FDI_inflow")
colnames(data_normalized) <- c("2021", "2022", "2023", "2024", "2025")

cat("================================================================================\n")
cat("FUZZY PRINCIPAL COMPONENT ANALYSIS FOR MACROECONOMIC STABILITY INDICATORS\n")
cat("================================================================================\n\n")

cat("Step 1: Normalized Data\n")
cat("-----------------------\n")
print(round(data_normalized, 4))
cat("\n")

# Step 2: Define fuzzy linguistic terms and boundaries
fuzzy_terms <- list(
  Very_Low = c(0.00, 0.16),
  Low = c(0.14, 0.31),
  Medium_Low = c(0.29, 0.46),
  Medium = c(0.44, 0.66),
  Medium_High = c(0.64, 0.81),
  High = c(0.79, 0.86),
  Very_High = c(0.84, 1.00)
)

# Membership function using linear interpolation
calculate_membership <- function(x, interval) {
  lower <- interval[1]
  upper <- interval[2]
  
  if (x <= lower) {
    return(0)
  } else if (x >= upper) {
    return(1)
  } else {
    return((x - lower) / (upper - lower))
  }
}

# Assign each normalized value to a fuzzy interval with membership
membership_matrix <- matrix(0, nrow = nrow(data_normalized), ncol = ncol(data_normalized))

for (i in 1:nrow(data_normalized)) {
  for (j in 1:ncol(data_normalized)) {
    memberships <- sapply(fuzzy_terms, function(term) calculate_membership(data_normalized[i, j], term))
    # Find which interval the value falls into (maximum membership)
    membership_matrix[i, j] <- max(memberships)
    # Ensure membership is 1 if value is within bounds
    for(k in 1:length(fuzzy_terms)) {
      if(data_normalized[i, j] >= fuzzy_terms[[k]][1] && data_normalized[i, j] <= fuzzy_terms[[k]][2]) {
        membership_matrix[i, j] <- 1
        break
      }
    }
  }
}

cat("Step 2: Membership Matrix μ_A(ω)\n")
cat("---------------------------------\n")
print(round(membership_matrix, 4))
cat("\n")

# Step 3: Find fuzzy correlation
cat("Step 3: Computing Fuzzy Correlation\n")
cat("====================================\n\n")

p <- nrow(data_normalized)  # Number of indicators
n <- ncol(data_normalized)  # Number of years

# Calculate fuzzy sample size N for each row (indicator)
N_rows <- rowSums(membership_matrix)
cat("Fuzzy sample size N for each indicator (row):\n")
for(i in 1:p) {
  cat(sprintf("  %s: N = Σ μ_A(ω) = %.2f\n", rownames(data_normalized)[i], N_rows[i]))
}
cat("\n")

# Calculate fuzzy sample size N for each column (year)
N_cols <- colSums(membership_matrix)
cat("Fuzzy sample size N for each year (column):\n")
for(j in 1:n) {
  cat(sprintf("  %s: N = Σ μ_A(ω) = %.2f\n", colnames(data_normalized)[j], N_cols[j]))
}
cat("\n")

# Calculate fuzzy means for each indicator (row)
# x̄_i = (1/N_i) * Σ (x_iω * μ_A(ω))
fuzzy_means <- numeric(p)
for (i in 1:p) {
  fuzzy_means[i] <- sum(data_normalized[i, ] * membership_matrix[i, ]) / N_rows[i]
}
names(fuzzy_means) <- rownames(data_normalized)

cat("Fuzzy means for each indicator:\n")
print(round(fuzzy_means, 4))
cat("\n")

# Calculate fuzzy covariance matrix S̃
# S̃_ij = Σ (x_iω - x̄_i)(x_jω - x̄_j) * μ_A(ω)
fuzzy_covariance <- matrix(0, nrow = p, ncol = p)
for (i in 1:p) {
  for (j in 1:p) {
    for (omega in 1:n) {
      # Use the minimum membership (conservative approach) or average
      # Following standard fuzzy covariance formula
      mu_omega <- min(membership_matrix[i, omega], membership_matrix[j, omega])
      fuzzy_covariance[i, j] <- fuzzy_covariance[i, j] + 
        (data_normalized[i, omega] - fuzzy_means[i]) * 
        (data_normalized[j, omega] - fuzzy_means[j]) * mu_omega
    }
  }
}

rownames(fuzzy_covariance) <- rownames(data_normalized)
colnames(fuzzy_covariance) <- rownames(data_normalized)

cat("Fuzzy Covariance Matrix S̃:\n")
print(round(fuzzy_covariance, 4))
cat("\n")

# Calculate fuzzy correlation matrix R̃
# R̃_ij = S̃_ij / √(S̃_ii × S̃_jj)
fuzzy_correlation <- matrix(0, nrow = p, ncol = p)
for (i in 1:p) {
  for (j in 1:p) {
    denominator <- sqrt(fuzzy_covariance[i, i] * fuzzy_covariance[j, j])
    if(denominator > 0) {
      fuzzy_correlation[i, j] <- fuzzy_covariance[i, j] / denominator
    } else {
      fuzzy_correlation[i, j] <- 0
    }
  }
}

# Ensure correlation is within [-1, 1]
fuzzy_correlation <- pmax(pmin(fuzzy_correlation, 1), -1)

rownames(fuzzy_correlation) <- rownames(data_normalized)
colnames(fuzzy_correlation) <- rownames(data_normalized)

cat("Fuzzy Correlation Matrix R̃:\n")
print(round(fuzzy_correlation, 4))
cat("\n")

# Step 4: Fuzzy Principal Components Analysis
cat("Step 4: Fuzzy Principal Components Analysis\n")
cat("===========================================\n\n")

# Solve the eigenvalue problem: Σ_j l_{1j} R̃_ij - λ l_{1i} = 0
# This is equivalent to: (R̃ - λI) l = 0
eigen_result <- eigen(fuzzy_correlation)

eigenvalues <- eigen_result$values
eigenvectors <- eigen_result$vectors

# The eigenvectors are the coefficients l_{ki} for principal components
# They satisfy: Σ_j l_{kj} R̃_ij = λ_k l_{ki}
# And normalization constraint: Σ_i l_{ki}^2 = 1

cat("Eigenvalues (λ_k) of the fuzzy correlation matrix:\n")
for(k in 1:length(eigenvalues)) {
  cat(sprintf("  λ_%d = %.4f\n", k, eigenvalues[k]))
}
cat("\n")

# Verify the eigenvalue equation: Σ_j l_{kj} R̃_ij = λ_k l_{ki}
cat("Verification of eigenvalue equation for PC1:\n")
cat("--------------------------------------------\n")
k <- 1  # First principal component
for(i in 1:p) {
  left_side <- sum(eigenvectors[, k] * fuzzy_correlation[i, ])
  right_side <- eigenvalues[k] * eigenvectors[i, k]
  cat(sprintf("  Indicator %d (%s): Σ_j l_{%d,j} R̃_%d,j = %.4f, λ_%d l_{%d,%d} = %.4f\n", 
              i, rownames(data_normalized)[i], k, i, left_side, k, i, k, right_side))
}
cat("\n")

# Verify normalization constraint: Σ_i l_{ki}^2 = 1
cat("Verification of Normalization Constraint:\n")
cat("----------------------------------------\n")
cat("For each principal component: Σ_i l_{ki}^2 = 1\n\n")

for(k in 1:p) {
  norm_squared <- sum(eigenvectors[, k]^2)
  cat(sprintf("  PC%d: Σ_i l_{%d,i}^2 = %.6f ", k, k, norm_squared))
  if(abs(norm_squared - 1) < 1e-10) {
    cat("✓ Satisfied\n")
  } else {
    cat("✗ Not satisfied (normalizing...)\n")
    # If not exactly 1 due to numerical issues, normalize
    eigenvectors[, k] <- eigenvectors[, k] / sqrt(norm_squared)
  }
}
cat("\n")

# Rename eigenvectors columns
colnames(eigenvectors) <- paste0("PC", 1:p)
rownames(eigenvectors) <- rownames(data_normalized)

cat("Fuzzy Principal Component Coefficients (Loadings) l_{ki}:\n")
print(round(eigenvectors, 4))
cat("\n")

# Calculate variance explained
variance_explained <- eigenvalues / sum(eigenvalues) * 100
cumulative_variance <- cumsum(variance_explained)

cat("Variance Explained by Each Fuzzy Principal Component:\n")
for(k in 1:p) {
  cat(sprintf("  PC%d: %.2f%% (Cumulative: %.2f%%)\n", 
              k, variance_explained[k], cumulative_variance[k]))
}
cat("\n")

# Calculate weights based on PC1 (first principal component)
# Weights are derived from loadings normalized to sum to 1
weights_pc1_abs <- abs(eigenvectors[, 1]) / sum(abs(eigenvectors[, 1]))
weights_pc1_squared <- (eigenvectors[, 1]^2) / sum(eigenvectors[, 1]^2)

cat("Weights Derived from Fuzzy PCA (First Principal Component):\n")
cat("-----------------------------------------------------------\n")
results_df <- data.frame(
  Indicator = rownames(data_normalized),
  PC1_Loading_l1i = round(eigenvectors[, 1], 4),
  Weight_Abs = round(weights_pc1_abs, 4))
results_df <- results_df[order(results_df$Weight_Abs, decreasing = TRUE), ]
print(results_df)
cat("\n")
