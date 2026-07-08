# 03_gamma_projection.R
# Gamma reference projection analysis

library(GaugeRNA)

set.seed(42)

# Load example data
data("simulated_counts_matrix", package = "GaugeRNA")
expr_mat <- simulated_counts_matrix
condition <- c(rep(0, ncol(expr_mat) / 2), rep(1, ncol(expr_mat) / 2))

# --- Gauge decomposition ---
cat("=== Gauge Decomposition ===\n")
decomp <- gauge_decomposition(expr_mat, condition)
print(decomp)

# --- Gamma projection ---
cat("\n=== Gamma Projection ===\n")
logfc_raw <- rowMeans(log2(expr_mat[, condition == 1] + 1)) - 
             rowMeans(log2(expr_mat[, condition == 0] + 1))

gamma <- gamma_projection(logfc_raw)
cat("Raw logFC range:", range(logfc_raw), "\n")
cat("Gamma range:", range(gamma), "\n")
cat("Median shift:", median(logfc_raw), "\n")

# --- Invariance proof ---
cat("\n=== Invariance Proof ===\n")
n_perturb <- 20
sigma <- 1.0

raw_shifts <- numeric(n_perturb)
gamma_shifts <- numeric(n_perturb)

for (i in 1:n_perturb) {
  perturbation <- rnorm(length(logfc_raw), 0, sigma)
  logfc_perturbed <- logfc_raw + perturbation
  gamma_perturbed <- gamma_projection(logfc_perturbed)
  
  raw_shifts[i] <- mean(abs(logfc_perturbed - logfc_raw))
  gamma_shifts[i] <- mean(abs(gamma_perturbed - gamma))
}

cat("Raw mean shift:", mean(raw_shifts), "\n")
cat("Gamma mean shift:", mean(gamma_shifts), "\n")
cat("Gamma invariance ratio:", mean(gamma_shifts) / mean(raw_shifts), "\n")

cat("\n=== Gamma projection analysis complete ===\n")
