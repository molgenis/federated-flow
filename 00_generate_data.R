# =============================================================================
# 00_generate_data.R
# Federated Cytometry Example — Synthetic Data Generation
#
# Creates two synthetic CyTOF datasets with known ground-truth sex differences.
# No external dependencies beyond base R.
#
# Outputs:
#   data/site_A_cells.rds       — matrix: cells × markers (arcsinh-scale)
#   data/site_A_metadata.csv    — donor_id, sex, population (true labels)
#   data/site_B_cells.rds
#   data/site_B_metadata.csv
# =============================================================================

set.seed(42)
dir.create("data",    showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Helper: simulate one cell population
# mean_vec  : named numeric — marker means (arcsinh scale, cofactor=5)
# cov_scale : overall noise scale
# n         : number of cells
# ---------------------------------------------------------------------------
sim_pop <- function(mean_vec, cov_scale = 0.3, n = 1000) {
  p <- length(mean_vec)
  # Diagonal covariance with mild correlations
  cov_mat <- diag(cov_scale^2, p)
  # Add small positive correlation within CD3/CD4/CD8 block if present
  idx34 <- which(names(mean_vec) %in% c("CD3", "CD4", "CD8"))
  if (length(idx34) > 1) {
    for (i in idx34) for (j in idx34) if (i != j)
      cov_mat[i, j] <- cov_scale^2 * 0.4
  }
  # Cholesky decomposition for correlated sampling
  L <- tryCatch(chol(cov_mat), error = function(e) {
    cov_mat[lower.tri(cov_mat)] <- 0  # make strictly diagonal
    cov_mat[upper.tri(cov_mat)] <- 0
    chol(cov_mat)
  })
  raw <- matrix(rnorm(n * p), nrow = n) %*% L
  raw <- sweep(raw, 2, mean_vec, "+")
  raw[raw < 0] <- 0
  colnames(raw) <- names(mean_vec)
  raw
}

# ---------------------------------------------------------------------------
# SITE A — "Immunophenotyping cohort"
# Markers: CD3, CD4, CD8, CD19, CD56, CD16, CD45, CD14
# Populations: CD4_T, CD8_T, B_cells, NK_cells, Monocytes
# ---------------------------------------------------------------------------
markers_A <- c("CD3", "CD4", "CD8", "CD19", "CD56", "CD16", "CD45", "CD14")

# Population centroids (arcsinh scale, background ≈ 0, positive ≈ 1–3)
pop_means_A <- list(
  CD4_T    = c(CD3=2.5, CD4=2.3, CD8=0.1, CD19=0.1, CD56=0.1, CD16=0.1, CD45=2.8, CD14=0.1),
  CD8_T    = c(CD3=2.5, CD4=0.1, CD8=2.3, CD19=0.1, CD56=0.2, CD16=0.3, CD45=2.8, CD14=0.1),
  B_cells  = c(CD3=0.1, CD4=0.1, CD8=0.1, CD19=2.5, CD56=0.1, CD16=0.1, CD45=2.8, CD14=0.2),
  NK_cells = c(CD3=0.1, CD4=0.1, CD8=0.3, CD19=0.1, CD56=2.4, CD16=2.2, CD45=2.5, CD14=0.1),
  Monocytes= c(CD3=0.1, CD4=0.5, CD8=0.1, CD19=0.1, CD56=0.1, CD16=0.5, CD45=2.8, CD14=2.5)
)

# Base cell proportions (female baseline)
base_props_A <- c(CD4_T=0.30, CD8_T=0.20, B_cells=0.12, NK_cells=0.10, Monocytes=0.14)
# Remaining 14% = unlabelled / debris (not modelled as a named population here)
base_props_A <- base_props_A / sum(base_props_A)

n_donors_A   <- 20     # 10M, 10F
cells_per_A  <- 40000  # ~40 000 cells per donor

cells_A_list <- vector("list", n_donors_A)
meta_A_list  <- vector("list", n_donors_A)

for (i in seq_len(n_donors_A)) {
  sex <- if (i <= 10) "male" else "female"

  # Sex differences in Site A:
  # NK cells: males ~25% more (absolute proportion bump)
  # CD4:CD8 ratio: females slightly higher CD4
  props <- base_props_A
  if (sex == "male") {
    props["NK_cells"] <- props["NK_cells"] * 1.25
    props["CD4_T"]    <- props["CD4_T"]    * 0.96
  } else {
    props["CD4_T"]    <- props["CD4_T"]    * 1.04
  }
  props <- props / sum(props)

  n_total <- round(cells_per_A * runif(1, 0.9, 1.1))
  n_per_pop <- rmultinom(1, n_total, props)[, 1]
  names(n_per_pop) <- names(props)

  donor_cells <- do.call(rbind, lapply(names(n_per_pop), function(pop) {
    mat <- sim_pop(pop_means_A[[pop]], cov_scale = 0.35, n = n_per_pop[pop])
    cbind(mat, data.frame(donor_id = paste0("A_D", sprintf("%02d", i)),
                          sex = sex,
                          population = pop,
                          stringsAsFactors = FALSE))
  }))

  cells_A_list[[i]] <- donor_cells
  message("Site A donor ", i, " (", sex, "): ", n_total, " cells")
}

df_A      <- do.call(rbind, cells_A_list)
cells_A   <- as.matrix(df_A[, markers_A])
meta_A    <- df_A[, c("donor_id", "sex", "population")]
rownames(cells_A) <- NULL
rownames(meta_A)  <- NULL

saveRDS(cells_A, "data/site_A_cells.rds")
write.csv(meta_A, "data/site_A_metadata.csv", row.names = FALSE)
message("\nSite A saved: ", nrow(cells_A), " cells")

# ---------------------------------------------------------------------------
# SITE B — "Regulatory T cell study"
# Markers: CD3, CD4, CD8, CD25, FoxP3, CD45, HLA-DR, CD38
# Populations: CD4_T, CD8_T, Tregs, Activated_T, Plasmablasts
# ---------------------------------------------------------------------------
markers_B <- c("CD3", "CD4", "CD8", "CD25", "FoxP3", "CD45", "HLA-DR", "CD38")

pop_means_B <- list(
  CD4_T       = c(CD3=2.5, CD4=2.3, CD8=0.1, CD25=0.4, FoxP3=0.1, CD45=2.8, `HLA-DR`=0.3, CD38=0.5),
  CD8_T       = c(CD3=2.5, CD4=0.1, CD8=2.3, CD25=0.3, FoxP3=0.1, CD45=2.8, `HLA-DR`=0.3, CD38=0.5),
  Tregs        = c(CD3=2.4, CD4=2.2, CD8=0.1, CD25=2.5, FoxP3=2.4, CD45=2.8, `HLA-DR`=0.4, CD38=0.5),
  Activated_T  = c(CD3=2.4, CD4=1.5, CD8=1.2, CD25=0.8, FoxP3=0.1, CD45=2.8, `HLA-DR`=2.2, CD38=2.0),
  Plasmablasts = c(CD3=0.1, CD4=0.1, CD8=0.1, CD25=0.5, FoxP3=0.1, CD45=2.5, `HLA-DR`=2.5, CD38=3.0)
)

base_props_B <- c(CD4_T=0.32, CD8_T=0.22, Tregs=0.07, Activated_T=0.09, Plasmablasts=0.05)
base_props_B <- base_props_B / sum(base_props_B)

n_donors_B  <- 20
cells_per_B <- 35000

cells_B_list <- vector("list", n_donors_B)
meta_B_list  <- vector("list", n_donors_B)

for (i in seq_len(n_donors_B)) {
  sex <- if (i <= 10) "male" else "female"

  # Sex differences in Site B:
  # Tregs: females ~40% more
  # CD4:CD8 ratio: females higher
  # Activated_T: males slightly higher
  props <- base_props_B
  if (sex == "female") {
    props["Tregs"]   <- props["Tregs"]   * 1.40
    props["CD4_T"]   <- props["CD4_T"]   * 1.04
    props["Activated_T"] <- props["Activated_T"] * 0.95
  } else {
    props["Activated_T"] <- props["Activated_T"] * 1.08
    props["CD4_T"]   <- props["CD4_T"]   * 0.96
  }
  props <- props / sum(props)

  n_total <- round(cells_per_B * runif(1, 0.9, 1.1))
  n_per_pop <- rmultinom(1, n_total, props)[, 1]
  names(n_per_pop) <- names(props)

  donor_cells <- do.call(rbind, lapply(names(n_per_pop), function(pop) {
    mat <- sim_pop(pop_means_B[[pop]], cov_scale = 0.35, n = n_per_pop[pop])
    cbind(mat, data.frame(donor_id = paste0("B_D", sprintf("%02d", i)),
                          sex = sex,
                          population = pop,
                          stringsAsFactors = FALSE))
  }))

  cells_B_list[[i]] <- donor_cells
  message("Site B donor ", i, " (", sex, "): ", n_total, " cells")
}

df_B    <- do.call(rbind, cells_B_list)
cells_B <- as.matrix(df_B[, markers_B])
meta_B  <- df_B[, c("donor_id", "sex", "population")]
rownames(cells_B) <- NULL
rownames(meta_B)  <- NULL

saveRDS(cells_B, "data/site_B_cells.rds")
write.csv(meta_B, "data/site_B_metadata.csv", row.names = FALSE)
message("\nSite B saved: ", nrow(cells_B), " cells")

# ---------------------------------------------------------------------------
# Ground truth summary (embedded for use in 05_visualize.R)
# ---------------------------------------------------------------------------
ground_truth <- data.frame(
  cell_type   = c("NK_cells", "Tregs", "CD4_T", "Activated_T"),
  site        = c("A",        "B",     "both",  "B"),
  direction   = c("male",     "female","female","male"),
  magnitude   = c(0.25,       0.40,    0.04,    0.08),
  description = c(
    "Males ~25% more NK cells",
    "Females ~40% more Tregs",
    "Females higher CD4:CD8 ratio",
    "Males slightly more Activated T"
  ),
  stringsAsFactors = FALSE
)
saveRDS(ground_truth, "data/ground_truth.rds")
message("\nGround truth saved.")
message("\nData generation complete.")
