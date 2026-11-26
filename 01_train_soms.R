# =============================================================================
# 01_train_soms.R
# Federated Cytometry Example — Local SOM Training
#
# In a real federated setting, this script runs INDEPENDENTLY at each site.
# The site never shares its cell expression matrix. Only the trained codebook
# (som$codes[[1]]) would leave the site.
#
# Dependencies: kohonen
#
# Inputs:  data/site_A_cells.rds, data/site_B_cells.rds
# Outputs: data/site_A_som.rds, data/site_B_som.rds
# =============================================================================

if (!requireNamespace("kohonen", quietly = TRUE))
  stop("Please install kohonen: install.packages('kohonen')")

library(kohonen)
set.seed(2024)

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
SOM_GRID_DIM <- 7      # 7×7 = 49 nodes; small enough for a demo
SOM_ITER     <- 100    # iterations; increase to 200 for more stable centroids

# ---------------------------------------------------------------------------
# Helper: subsample and train SOM
# In federated use: only `som_obj$codes[[1]]` leaves the site.
# ---------------------------------------------------------------------------
train_site_som <- function(cells, site_name, n_subsample = 100000) {
  message("\n=== Training SOM for ", site_name, " ===")
  message("  Total cells: ", nrow(cells))

  # Subsample for speed (SOM training scales as O(n))
  idx <- if (nrow(cells) > n_subsample) sample(nrow(cells), n_subsample) else seq_len(nrow(cells))
  cells_sub <- cells[idx, ]
  message("  Subsampled to: ", nrow(cells_sub), " cells")

  # Scale each marker to [0, 1] range (SOM is distance-based)
  # Save scaling parameters so we can interpret the codebook later
  col_min <- apply(cells_sub, 2, min)
  col_max <- apply(cells_sub, 2, max)
  cells_scaled <- sweep(cells_sub, 2, col_min, "-")
  cells_scaled <- sweep(cells_scaled, 2, (col_max - col_min + 1e-9), "/")

  # Train SOM
  grid <- somgrid(SOM_GRID_DIM, SOM_GRID_DIM, topo = "hexagonal")
  som_obj <- som(
    cells_scaled,
    grid     = grid,
    rlen     = SOM_ITER,
    alpha    = c(0.05, 0.01),   # learning rate schedule
    keep.data = TRUE            # keep cell-to-node assignments
  )

  # Attach metadata for downstream use
  som_obj$site        <- site_name
  som_obj$markers     <- colnames(cells)
  som_obj$scale_min   <- col_min
  som_obj$scale_max   <- col_max
  som_obj$n_cells_total <- nrow(cells)
  som_obj$n_cells_trained <- nrow(cells_sub)

  # Report codebook shape
  codes <- som_obj$codes[[1]]
  colnames(codes) <- colnames(cells)
  message("  Codebook shape: ", nrow(codes), " nodes × ", ncol(codes), " markers")
  message("  Mean quantisation error: ", round(mean(som_obj$distances), 4))

  # NOTE: In a federated deployment, only `codes` and `site_name` / marker
  # names would be transmitted to the central server. The full `som_obj`
  # stays local (it contains the cell-to-node assignments needed in step 03).

  som_obj
}

# ---------------------------------------------------------------------------
# Site A
# ---------------------------------------------------------------------------
cells_A <- readRDS("data/site_A_cells.rds")
som_A   <- train_site_som(cells_A, site_name = "Site_A")
saveRDS(som_A, "data/site_A_som.rds")
message("  Saved: data/site_A_som.rds")

# WHAT WOULD BE SHARED (federated scenario):
#   shared_A <- list(
#     site    = "Site_A",
#     markers = colnames(cells_A),
#     codes   = som_A$codes[[1]]   # 49 × 8 matrix
#   )

# ---------------------------------------------------------------------------
# Site B
# ---------------------------------------------------------------------------
cells_B <- readRDS("data/site_B_cells.rds")
som_B   <- train_site_som(cells_B, site_name = "Site_B")
saveRDS(som_B, "data/site_B_som.rds")
message("  Saved: data/site_B_som.rds")

# ---------------------------------------------------------------------------
# Quick sanity check: codebook stats
# ---------------------------------------------------------------------------
codes_A <- som_A$codes[[1]]
codes_B <- som_B$codes[[1]]
colnames(codes_A) <- som_A$markers
colnames(codes_B) <- som_B$markers

message("\n=== Codebook summary ===")
message("Site A — ", nrow(codes_A), " nodes, markers: ", paste(colnames(codes_A), collapse=", "))
message("Site B — ", nrow(codes_B), " nodes, markers: ", paste(colnames(codes_B), collapse=", "))
shared_markers <- intersect(colnames(codes_A), colnames(codes_B))
message("Shared markers: ", paste(shared_markers, collapse=", "))
message("\nSOM training complete.")
