# =============================================================================
# run_all.R
# Federated Cytometry Example — Entry Point
#
# Runs all pipeline steps in order. Each step can also be run independently.
# Expected runtime: ~1-2 minutes total (mostly UMAP in step 05).
#
# Working directory must be dev/federated_cytometry_example/
# =============================================================================

# Set working directory to this script's location if running interactively
if (interactive()) {
  script_dir <- dirname(rstudioapi::getSourceEditorContext()$path)
  setwd(script_dir)
}

cat("=================================================================\n")
cat(" Federated Cytometry Example\n")
cat("=================================================================\n\n")

steps <- c(
  "00_generate_data.R",
  "01_train_soms.R",
  "02_align_clusters.R",
  "03_local_statistics.R",
  "04_aggregate_statistics.R",
  "05_visualize.R"
)

step_desc <- c(
  "Generating synthetic data for two sites",
  "Training SOMs locally at each site",
  "Aligning cluster spaces on central server",
  "Computing local summary statistics",
  "Aggregating statistics (meta-analysis)",
  "Generating figures"
)

for (i in seq_along(steps)) {
  cat(sprintf("[%d/%d] %s...\n", i, length(steps), step_desc[i]))
  t0 <- proc.time()
  source(steps[i])
  elapsed <- round((proc.time() - t0)[["elapsed"]], 1)
  cat(sprintf("       Done in %.1f sec.\n\n", elapsed))
}

cat("=================================================================\n")
cat(" All steps complete!\n\n")
cat(" Outputs:\n")
cat("   data/site_A_cells.rds          — Site A cell expression matrix\n")
cat("   data/site_B_cells.rds          — Site B cell expression matrix\n")
cat("   data/site_A_som.rds            — Trained SOM (stays local)\n")
cat("   data/site_B_som.rds            — Trained SOM (stays local)\n")
cat("   results/cluster_alignment.rds  — Node→metacluster mapping\n")
cat("   results/site_A_stats.rds       — Aggregated statistics Site A\n")
cat("   results/site_B_stats.rds       — Aggregated statistics Site B\n")
cat("   results/federated_results.csv  — Sex-difference analysis results\n")
cat("   results/fig1_umap_codes.png    — UMAP before/after MNN correction\n")
cat("   results/fig2_forest_plot.png   — Forest plot of sex effects\n")
cat("   results/fig3_alluvial.png      — Node correspondence alluvial\n")
cat("   results/fig4_heatmap.png       — Metacluster phenotype heatmap\n")
cat("   results/fig5_ground_truth.png  — Detected vs simulated truth\n")
cat("=================================================================\n")
