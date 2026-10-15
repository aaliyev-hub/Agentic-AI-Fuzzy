# =========================================================
# FUZZY LINGUISTIC MODEL WITH JENSEN-SHANNON DIVERGENCE
# FULL INTEGRATED VERSION (YEAR + CLASS + LOSS ANALYSIS)
# =========================================================

# ---------------------------------------------------------
# 1. INPUT DATA (Triangular fuzzy numbers)
# ---------------------------------------------------------

years <- 2020:2025

AFV <- data.frame(
  Year   = years,
  Lower  = c(0.28, 0.37, 0.50, 0.45, 0.58, 0.58),
  Middle = c(0.31, 0.42, 0.54, 0.50, 0.63, 0.63),
  Upper  = c(0.35, 0.47, 0.59, 0.55, 0.67, 0.67)
)

# Defuzzification
AFV$x <- (AFV$Lower + AFV$Middle + AFV$Upper)/3


# ---------------------------------------------------------
# 2. LINGUISTIC SCALE
# ---------------------------------------------------------

ling_terms <- c(
  "VU_SF","U_F","SU",
  "B_S","MS","HS_R","VHS_HR"
)

lower_bounds <- c(0.00,0.14,0.29,0.44,0.64,0.79,0.84)
upper_bounds <- c(0.16,0.31,0.46,0.66,0.81,0.86,1.00)

beta_k   <- (lower_bounds + upper_bounds)/2
radius_k <- (upper_bounds - lower_bounds)/2


# ---------------------------------------------------------
# 3. DISTANCE-BASED LOGISTIC MEMBERSHIP FUNCTION
# ---------------------------------------------------------

mu_ling <- function(x, alpha, beta, radius){
  
  1/(1 + exp(alpha * (abs(x - beta) - radius)))
  
}

alpha <- 40


# ---------------------------------------------------------
# 4. FUZZY MEMBERSHIP MATRIX
# ---------------------------------------------------------

true_membership <- matrix(
  0,
  nrow = nrow(AFV),
  ncol = length(beta_k)
)

colnames(true_membership) <- ling_terms
rownames(true_membership) <- AFV$Year

for(n in 1:nrow(AFV)){
  for(k in 1:length(beta_k)){
    
    true_membership[n,k] <- mu_ling(
      AFV$x[n],
      alpha,
      beta_k[k],
      radius_k[k]
    )
    
  }
}


# ---------------------------------------------------------
# 5. PREDICTED MEMBERSHIP (SIMULATION)
# ---------------------------------------------------------

set.seed(123)

predicted_membership <- true_membership +
  matrix(
    rnorm(length(true_membership),0,0.02),
    nrow = nrow(true_membership)
  )

predicted_membership[predicted_membership < 0] <- 0
predicted_membership[predicted_membership > 1] <- 1


# ---------------------------------------------------------
# 6. NORMALIZATION
# ---------------------------------------------------------

true_membership_norm <-
  true_membership / rowSums(true_membership)

predicted_membership_norm <-
  predicted_membership / rowSums(predicted_membership)


# ---------------------------------------------------------
# 7. JENSEN-SHANNON DIVERGENCE FUNCTION
# ---------------------------------------------------------

jsd <- function(p, q){
  
  eps <- 1e-10
  
  p <- p + eps
  q <- q + eps
  
  p <- p/sum(p)
  q <- q/sum(q)
  
  m <- (p + q)/2
  
  0.5 * sum(p * log(p/m)) +
    0.5 * sum(q * log(q/m))
}


# ---------------------------------------------------------
# 8. TRUE vs PREDICTED JSD (MODEL ERROR)
# ---------------------------------------------------------

JSD_values <- numeric(nrow(true_membership_norm))

for(i in 1:nrow(true_membership_norm)){
  
  JSD_values[i] <- jsd(
    true_membership_norm[i,],
    predicted_membership_norm[i,]
  )
  
}

L_JSD <- mean(JSD_values)

cat("\nAVERAGE TRUE vs PREDICTED JSD =", round(L_JSD,6), "\n")


# ---------------------------------------------------------
# 9. PROTOTYPE CLASSES
# ---------------------------------------------------------

K <- length(ling_terms)

prototypes <- diag(K)

colnames(prototypes) <- ling_terms
rownames(prototypes) <- ling_terms


# ---------------------------------------------------------
# 10. LOSS MATRIX (YEAR × CLASS)
# ---------------------------------------------------------

JSD_matrix <- matrix(
  0,
  nrow = nrow(true_membership_norm),
  ncol = K
)

colnames(JSD_matrix) <- ling_terms
rownames(JSD_matrix) <- AFV$Year

for(i in 1:nrow(true_membership_norm)){
  for(k in 1:K){
    
    JSD_matrix[i,k] <- jsd(
      true_membership_norm[i,],
      prototypes[k,]
    )
    
  }
}

cat("\nJSD LOSS MATRIX (Year × Class):\n")
print(round(JSD_matrix,5))


# ---------------------------------------------------------
# 11. YEAR-WISE LOSS PROFILE
# ---------------------------------------------------------

year_loss_mean <- rowMeans(JSD_matrix)
year_loss_max  <- apply(JSD_matrix,1,max)
year_loss_min  <- apply(JSD_matrix,1,min)

loss_profile <- data.frame(
  Year = AFV$Year,
  AFV = round(AFV$x,4),
  Mean_JSD = round(year_loss_mean,6),
  Max_JSD  = round(year_loss_max,6),
  Min_JSD  = round(year_loss_min,6)
)

# ---------------------------------------------------------
# 12. STABILITY INDEX
# ---------------------------------------------------------

loss_profile$Stability_Index <-
  round(1/(1 + year_loss_mean),6)

cat("\nYEAR-WISE LOSS PROFILE:\n")
print(loss_profile)


# ---------------------------------------------------------
# 13. CLASSIFICATION RULES
# ---------------------------------------------------------

# (A) Maximum membership rule
class_max <- ling_terms[
  apply(true_membership_norm,1,which.max)
]

# (B) Minimum JSD rule
class_jsd <- ling_terms[
  apply(JSD_matrix,1,which.min)
]


# ---------------------------------------------------------
# 14. FINAL RESULTS TABLE
# ---------------------------------------------------------

results <- data.frame(
  Year = AFV$Year,
  AFV = round(AFV$x,4),
  
  JSD_Class = class_jsd,
  
  JSD_True_vs_Pred = round(JSD_values,6),
  
  Min_Class_Loss = round(
    apply(JSD_matrix,1,min),
    6)
)

cat("\nFINAL COMPARISON TABLE:\n")
print(results)
