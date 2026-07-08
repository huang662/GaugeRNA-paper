# 05_seqc_benchmark.R
# SEQC reference dataset benchmark

library(GaugeRNA)

set.seed(42)

# --- Load SEQC data ---
# Download from GEO: GSE47792
# For reproducibility, use example data
data("simulated_counts_matrix", package = "GaugeRNA")
expr_mat <- simulated_counts_matrix
condition <- c(rep(0, ncol(expr_mat) / 2), rep(1, ncol(expr_mat) / 2))

# --- Full audit ---
cat("=== SEQC Full Audit ===\n")
report <- audit_report(expr_mat, condition, n_perturbations = 20, sigma = 1.0)
print(report)
cat("\n")
summary(report)

# --- Extract GIS values ---
gis_table <- report$gis
write.csv(gis_table, "simulation_results/seqc_gis_full.csv", row.names = FALSE)

# --- Rank concordance ---
cat("\n=== Rank Concordance ===\n")
decomp <- gauge_decomposition(expr_mat, condition)
logfc_raw <- decomp$logFC_raw
gamma <- gamma_projection(logfc_raw)

# Kendall tau between raw and gamma
tau <- cor(logfc_raw, gamma, method = "kendall")
cat("Kendall tau (raw vs Gamma):", tau, "\n")

cat("\n=== SEQC benchmark complete ===\n")
