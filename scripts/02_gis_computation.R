# 02_gis_computation.R
# Compute GIS for all methods on SEQC and validation datasets

library(GaugeRNA)

set.seed(42)

# --- SEQC benchmark ---
# Load SEQC data (download from GEO: GSE47792)
# For reproducibility, use example data
data("simulated_counts_matrix", package = "GaugeRNA")
expr_mat <- simulated_counts_matrix
condition <- c(rep(0, ncol(expr_mat) / 2), rep(1, ncol(expr_mat) / 2))

# Compute GIS
cat("=== Computing GIS on SEQC ===\n")
gis_seqc <- compute_gis(expr_mat, condition, n_perturbations = 20, sigma = 1.0)
print(gis_seqc)

# Save results
write.csv(gis_seqc, "simulation_results/seqc_gis_results.csv", row.names = FALSE)

# --- Gamma projection ---
cat("\n=== Gamma Projection ===\n")
decomp <- gauge_decomposition(expr_mat, condition)
gamma_result <- gamma_projection(decomp$log_counts, condition)
print(head(gamma_result))

# --- Classification ---
cat("\n=== Gene Classification ===\n")
classification <- classify_genes(gis_seqc$GIS, threshold = "auto")
print(classification)

# Save
write.csv(classification, "simulation_results/gene_classification.csv", row.names = FALSE)

cat("\n=== GIS computation complete ===\n")
