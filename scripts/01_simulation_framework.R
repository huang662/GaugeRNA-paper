# 01_simulation_framework.R
# Extended simulation framework for GaugeRNA benchmark
# 5 scenarios: global_shift, compositional_bias, hk_violation, unbalanced, onesided

set.seed(42)

library(GaugeRNA)

# --- Simulation parameters ---
n_genes <- 300
n_samples_per_group <- 10
n_replicates <- 50

# --- Helper: simulate count matrix ---
simulate_counts <- function(n_genes, n_per_group, mu = 100, size = 10,
                            de_genes = 0.1, de_fc = 2, de_direction = "mixed") {
  n_total <- n_per_group * 2
  counts <- matrix(rnbinom(n_genes * n_total, mu = mu, size = size),
                   nrow = n_genes, ncol = n_total)
  
  n_de <- floor(n_genes * de_genes)
  de_idx <- sample(n_genes, n_de)
  
  for (g in de_idx) {
    if (de_direction == "up") {
      counts[g, (n_per_group + 1):n_total] <- counts[g, (n_per_group + 1):n_total] * de_fc
    } else if (de_direction == "down") {
      counts[g, (n_per_group + 1):n_total] <- counts[g, (n_per_group + 1):n_total] / de_fc
    } else {
      direction <- sample(c(1, -1), 1)
      counts[g, (n_per_group + 1):n_total] <- counts[g, (n_per_group + 1):n_total] * (de_fc ^ direction)
    }
  }
  
  condition <- c(rep(0, n_per_group), rep(1, n_per_group))
  list(counts = counts, condition = condition, de_idx = de_idx)
}

# --- Scenario 1: Global RNA content shift ---
run_global_shift <- function() {
  shifts <- c(0.0, 0.1, 0.3, 0.5, 1.0)
  results <- data.frame()
  
  for (shift in shifts) {
    for (rep in 1:n_replicates) {
      set.seed(42 + rep)
      sim <- simulate_counts(n_genes, n_samples_per_group)
      
      # Apply global shift
      if (shift > 0) {
        sim$counts[, (n_samples_per_group + 1):(n_samples_per_group * 2)] <- 
          sim$counts[, (n_samples_per_group + 1):(n_samples_per_group * 2)] * (1 + shift)
      }
      
      gis <- compute_gis(sim$counts, sim$condition, n_perturbations = 20, sigma = 1.0)
      
      for (m in 1:nrow(gis)) {
        results <- rbind(results, data.frame(
          scenario = "global_shift",
          condition = paste0("shift=", shift),
          replicate = rep,
          method = gis$method[m],
          GIS = gis$GIS[m],
          SSS = gis$GIS[m]
        ))
      }
    }
  }
  
  write.csv(results, "simulation_results/global_shift.csv", row.names = FALSE)
  cat("Global shift simulation complete:", nrow(results), "rows\n")
}

# --- Scenario 2: Compositional bias ---
run_compositional_bias <- function() {
  up_props <- c(0.1, 0.3, 0.5, 0.7)
  results <- data.frame()
  
  for (up_prop in up_props) {
    for (rep in 1:n_replicates) {
      set.seed(42 + rep)
      sim <- simulate_counts(n_genes, n_samples_per_group, de_direction = "mixed")
      
      # Adjust DE direction proportions
      n_de <- length(sim$de_idx)
      n_up <- floor(n_de * up_prop)
      directions <- sample(c(rep(1, n_up), rep(-1, n_de - n_up)))
      for (i in seq_along(sim$de_idx)) {
        g <- sim$de_idx[i]
        sim$counts[g, (n_samples_per_group + 1):(n_samples_per_group * 2)] <- 
          sim$counts[g, (n_samples_per_group + 1):(n_samples_per_group * 2)] * (2 ^ directions[i])
      }
      
      gis <- compute_gis(sim$counts, sim$condition, n_perturbations = 20, sigma = 1.0)
      
      for (m in 1:nrow(gis)) {
        results <- rbind(results, data.frame(
          scenario = "compositional_bias",
          condition = paste0("up_prop=", up_prop),
          replicate = rep,
          method = gis$method[m],
          GIS = gis$GIS[m],
          SSS = gis$GIS[m]
        ))
      }
    }
  }
  
  write.csv(results, "simulation_results/compositional_bias.csv", row.names = FALSE)
  cat("Compositional bias simulation complete:", nrow(results), "rows\n")
}

# --- Scenario 3: Housekeeping gene violation ---
run_hk_violation <- function() {
  hk_factors <- c(1.0, 1.5, 2.0, 3.0, 5.0)
  results <- data.frame()
  
  for (hk_factor in hk_factors) {
    for (rep in 1:n_replicates) {
      set.seed(42 + rep)
      sim <- simulate_counts(n_genes, n_samples_per_group)
      
      # Perturb housekeeping genes
      hk_idx <- sample(setdiff(1:n_genes, sim$de_idx), 20)
      sim$counts[hk_idx, (n_samples_per_group + 1):(n_samples_per_group * 2)] <- 
        sim$counts[hk_idx, (n_samples_per_group + 1):(n_samples_per_group * 2)] * hk_factor
      
      gis <- compute_gis(sim$counts, sim$condition, n_perturbations = 20, sigma = 1.0)
      
      for (m in 1:nrow(gis)) {
        results <- rbind(results, data.frame(
          scenario = "hk_violation",
          condition = paste0("hk_factor=", hk_factor),
          replicate = rep,
          method = gis$method[m],
          GIS = gis$GIS[m],
          SSS = gis$GIS[m]
        ))
      }
    }
  }
  
  write.csv(results, "simulation_results/hk_violation.csv", row.names = FALSE)
  cat("HK violation simulation complete:", nrow(results), "rows\n")
}

# --- Run all scenarios ---
cat("=== GaugeRNA Simulation Framework ===\n")
cat("Seed: 42, Genes:", n_genes, "Samples per group:", n_samples_per_group, "\n\n")

run_global_shift()
run_compositional_bias()
run_hk_violation()

cat("\n=== All simulations complete ===\n")
