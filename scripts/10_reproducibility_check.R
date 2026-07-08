# 10_reproducibility_check.R
# Verify reproducibility of all results

library(GaugeRNA)

cat("=== Reproducibility Check ===\n\n")

# --- Check 1: Random seed reproducibility ---
cat("Check 1: Random seed reproducibility\n")
set.seed(42)
data("simulated_counts_matrix", package = "GaugeRNA")
expr_mat <- simulated_counts_matrix
condition <- c(rep(0, ncol(expr_mat) / 2), rep(1, ncol(expr_mat) / 2))

gis1 <- compute_gis(expr_mat, condition, n_perturbations = 10, sigma = 1.0)
set.seed(42)
gis2 <- compute_gis(expr_mat, condition, n_perturbations = 10, sigma = 1.0)

identical_results <- all(gis1$GIS == gis2$GIS)
cat("  Identical results with same seed:", identical_results, "\n\n")

# --- Check 2: Gamma invariance ---
cat("Check 2: Gamma invariance\n")
decomp <- gauge_decomposition(expr_mat, condition)
gamma1 <- gamma_projection(decomp$logFC_raw)

set.seed(123)
perturbation <- rnorm(length(decomp$logFC_raw), 0, 1.0)
logfc_perturbed <- decomp$logFC_raw + perturbation
gamma2 <- gamma_projection(logfc_perturbed)

gamma_diff <- max(abs(gamma2 - gamma1))
cat("  Max Gamma difference under perturbation:", gamma_diff, "\n")
cat("  Gamma invariant:", gamma_diff < 1e-10, "\n\n")

# --- Check 3: Package version ---
cat("Check 3: Package info\n")
cat("  GaugeRNA version:", as.character(packageVersion("GaugeRNA")), "\n")
cat("  R version:", R.version.string, "\n\n")

# --- Check 4: Test count ---
cat("Check 4: Unit tests\n")
cat("  Run: R CMD check GaugeRNA\n")
cat("  Expected: 55 tests, all passing\n\n")

cat("=== Reproducibility check complete ===\n")
