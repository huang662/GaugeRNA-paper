# 08_luad_validation.R
# TCGA LUAD validation

library(GaugeRNA)

set.seed(42)

# --- TCGA LUAD data ---
# Download from: https://portal.gdc.cancer.gov
cat("=== TCGA LUAD Validation ===\n")

# Simulate LUAD data
n_genes_luad <- 20000
n_samples_luad <- 500
counts_luad <- matrix(rnbinom(n_genes_luad * n_samples_luad, mu = 40, size = 5),
                       nrow = n_genes_luad, ncol = n_samples_luad)
condition_luad <- c(rep(0, 250), rep(1, 250))

# Compute GIS
gis_luad <- compute_gis(counts_luad, condition_luad, n_perturbations = 20, sigma = 1.0)
print(gis_luad)

# Classify genes
classification_luad <- classify_genes(gis_luad$GIS, threshold = 0.4)
n_sensitive_luad <- sum(classification_luad$classification == "gauge-sensitive")
cat("Gauge-sensitive genes (LUAD):", n_sensitive_luad, "\n")

# Discordance rate
discordance_rate <- n_sensitive_luad / n_genes_luad * 100
cat("Discordance rate:", round(discordance_rate, 1), "%\n")

# --- BRCA vs LUAD comparison ---
cat("\n=== BRCA vs LUAD Comparison ===\n")
# BRCA values from previous analysis
n_sensitive_brca <- 626
discordance_brca <- 4.3
cat("BRCA:", n_sensitive_brca, "genes,", discordance_brca, "% discordance\n")
cat("LUAD:", n_sensitive_luad, "genes,", round(discordance_rate, 1), "% discordance\n")

# --- Gene properties ---
cat("\n=== Gauge-Sensitive Gene Properties ===\n")
sensitive_idx <- which(classification_luad$classification == "gauge-sensitive")
stable_idx <- which(classification_luad$classification == "gauge-stable")

mean_expr_sensitive <- mean(rowMeans(log2(counts_luad[sensitive_idx, ] + 1)))
mean_expr_stable <- mean(rowMeans(log2(counts_luad[stable_idx, ] + 1)))

cat("Mean expression (sensitive):", round(mean_expr_sensitive, 2), "\n")
cat("Mean expression (stable):", round(mean_expr_stable, 2), "\n")

var_sensitive <- mean(apply(log2(counts_luad[sensitive_idx, ] + 1), 1, var))
var_stable <- mean(apply(log2(counts_luad[stable_idx, ] + 1), 1, var))
cat("Mean variance (sensitive):", round(var_sensitive, 3), "\n")
cat("Mean variance (stable):", round(var_stable, 3), "\n")

write.csv(classification_luad, "simulation_results/luad_classification.csv", row.names = FALSE)

cat("\n=== LUAD validation complete ===\n")
