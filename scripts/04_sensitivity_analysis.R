# 04_sensitivity_analysis.R
# Parameter sensitivity analysis: sigma, n_perturb, N

library(GaugeRNA)

set.seed(42)

# Load example data
data("simulated_counts_matrix", package = "GaugeRNA")
expr_mat <- simulated_counts_matrix
condition <- c(rep(0, ncol(expr_mat) / 2), rep(1, ncol(expr_mat) / 2))

# --- Sigma sensitivity ---
cat("=== Sigma Sensitivity ===\n")
sigmas <- seq(0.1, 3.0, length.out = 30)
sigma_results <- data.frame()

for (sigma in sigmas) {
  for (rep in 1:5) {
    gis <- compute_gis(expr_mat, condition, n_perturbations = 20, sigma = sigma)
    for (m in 1:nrow(gis)) {
      sigma_results <- rbind(sigma_results, data.frame(
        sigma = sigma,
        method = gis$method[m],
        GIS = gis$GIS[m],
        replicate = rep
      ))
    }
  }
}

write.csv(sigma_results, "simulation_results/sensitivity_sigma.csv", row.names = FALSE)
cat("Sigma sensitivity:", nrow(sigma_results), "rows\n")

# --- n_perturb sensitivity ---
cat("\n=== n_perturb Sensitivity ===\n")
n_perturbs <- seq(5, 100, length.out = 20)
nperturb_results <- data.frame()

for (n_pert in n_perturbs) {
  gis <- compute_gis(expr_mat, condition, n_perturbations = floor(n_pert), sigma = 1.0)
  for (m in 1:nrow(gis)) {
    nperturb_results <- rbind(nperturb_results, data.frame(
      n_perturb = floor(n_pert),
      method = gis$method[m],
      GIS = gis$GIS[m]
    ))
  }
}

write.csv(nperturb_results, "simulation_results/sensitivity_nperturb.csv", row.names = FALSE)
cat("n_perturb sensitivity:", nrow(nperturb_results), "rows\n")

# --- N (gene set size) sensitivity ---
cat("\n=== Gene Set Size Sensitivity ===\n")
gene_sizes <- seq(50, 1000, length.out = 20)
ngenes_results <- data.frame()

for (N in gene_sizes) {
  N <- floor(N)
  idx <- sample(nrow(expr_mat), min(N, nrow(expr_mat)))
  gis <- compute_gis(expr_mat[idx, ], condition, n_perturbations = 20, sigma = 1.0)
  for (m in 1:nrow(gis)) {
    ngenes_results <- rbind(ngenes_results, data.frame(
      n_genes = N,
      method = gis$method[m],
      GIS = gis$GIS[m]
    ))
  }
}

write.csv(ngenes_results, "simulation_results/sensitivity_ngenes.csv", row.names = FALSE)
cat("N sensitivity:", nrow(ngenes_results), "rows\n")

cat("\n=== Sensitivity analysis complete ===\n")
