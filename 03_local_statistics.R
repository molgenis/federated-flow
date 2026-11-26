# =============================================================================
# 03_local_statistics.R
# Federated Cytometry Example — Local Summary Statistics
#
# This script runs LOCALLY at each site. It uses local full data (SOM object
# with cell assignments) plus the metacluster map received from the central
# server. It outputs only aggregated statistics — never individual cells.
#
# In a real federated deployment:
#   - Each site runs this script independently
#   - Only the stats tables are transmitted to the central server
#
# Inputs:
#   data/site_A_som.rds, data/site_A_cells.rds, data/site_A_metadata.csv
#   data/site_B_som.rds, data/site_B_cells.rds, data/site_B_metadata.csv
#   results/cluster_alignment.rds
#
# Outputs:
#   results/site_A_stats.rds
#   results/site_B_stats.rds
# =============================================================================

set.seed(2024)

# Load alignment map (received from central server)
alignment <- readRDS("results/cluster_alignment.rds")

# ---------------------------------------------------------------------------
# Helper: compute per-metacluster per-sex statistics for one site
# ---------------------------------------------------------------------------
compute_site_stats <- function(cells, metadata, som_obj, metacluster_map, site_name) {
  message("\n=== Computing statistics for ", site_name, " ===")

  # Map each cell to a SOM node via the trained model's unit assignments
  # som_obj$unit.classif contains the node index for each trained cell.
  # For cells not in the training subset, we assign the nearest node.
  n_cells    <- nrow(cells)
  n_trained  <- length(som_obj$unit.classif)
  markers    <- som_obj$markers

  if (n_trained == n_cells) {
    node_assignments <- som_obj$unit.classif
  } else {
    # Need to re-assign all cells to nodes
    # Scale cells the same way the SOM was trained
    col_min <- som_obj$scale_min
    col_max <- som_obj$scale_max
    cells_scaled <- sweep(cells[, markers, drop = FALSE], 2, col_min, "-")
    cells_scaled <- sweep(cells_scaled, 2, (col_max - col_min + 1e-9), "/")
    cells_scaled[cells_scaled < 0] <- 0
    cells_scaled[cells_scaled > 1] <- 1

    # Find nearest node for each cell (Euclidean distance to codebook)
    codes <- som_obj$codes[[1]]  # nodes × markers (scaled)
    node_assignments <- apply(cells_scaled, 1, function(cell) {
      dists <- rowSums((sweep(codes, 2, cell, "-"))^2)
      which.min(dists)
    })
    message("  Re-assigned ", n_cells, " cells to nodes")
  }

  # Map node → metacluster
  metacluster_assignments <- metacluster_map[node_assignments]

  # Attach to metadata
  meta <- as.data.frame(metadata)
  meta$node        <- node_assignments
  meta$metacluster <- metacluster_assignments

  # ---------------------------------------------------------------------------
  # Compute statistics per metacluster per sex
  # WHAT LEAVES THE SITE: only these aggregated tables
  # ---------------------------------------------------------------------------
  metaclusters <- sort(unique(metacluster_map))
  sexes        <- c("male", "female")
  stats_rows   <- list()

  for (mc in metaclusters) {
    for (sx in sexes) {
      idx <- which(meta$metacluster == mc & meta$sex == sx)
      n   <- length(idx)

      if (n == 0) {
        # No cells — still record so the meta-analysis table is complete
        row <- data.frame(
          site        = site_name,
          metacluster = mc,
          sex         = sx,
          n_cells     = 0L,
          stringsAsFactors = FALSE
        )
        for (m in markers) row[[paste0("mean_", m)]] <- NA_real_
      } else {
        sub_cells <- cells[idx, markers, drop = FALSE]
        means     <- colMeans(sub_cells)
        row <- data.frame(
          site        = site_name,
          metacluster = mc,
          sex         = sx,
          n_cells     = n,
          stringsAsFactors = FALSE
        )
        for (m in markers) row[[paste0("mean_", m)]] <- means[m]
      }
      stats_rows[[length(stats_rows) + 1]] <- row
    }
  }

  stats_df <- do.call(rbind, stats_rows)
  rownames(stats_df) <- NULL

  # Summary
  total_cells <- sum(stats_df$n_cells)
  message("  Total cells accounted for: ", total_cells)
  message("  Metaclusters: ", length(unique(stats_df$metacluster)))
  message("  Rows in stats table: ", nrow(stats_df))

  stats_df
}

# ---------------------------------------------------------------------------
# Site A
# ---------------------------------------------------------------------------
cells_A    <- readRDS("data/site_A_cells.rds")
meta_A_raw <- read.csv("data/site_A_metadata.csv", stringsAsFactors = FALSE)
som_A      <- readRDS("data/site_A_som.rds")

stats_A <- compute_site_stats(
  cells          = cells_A,
  metadata       = meta_A_raw,
  som_obj        = som_A,
  metacluster_map = alignment$metacluster_A,
  site_name       = "Site_A"
)
saveRDS(stats_A, "results/site_A_stats.rds")
message("  Saved: results/site_A_stats.rds")

# ---------------------------------------------------------------------------
# Site B
# ---------------------------------------------------------------------------
cells_B    <- readRDS("data/site_B_cells.rds")
meta_B_raw <- read.csv("data/site_B_metadata.csv", stringsAsFactors = FALSE)
som_B      <- readRDS("data/site_B_som.rds")

stats_B <- compute_site_stats(
  cells           = cells_B,
  metadata        = meta_B_raw,
  som_obj         = som_B,
  metacluster_map = alignment$metacluster_B,
  site_name       = "Site_B"
)
saveRDS(stats_B, "results/site_B_stats.rds")
message("  Saved: results/site_B_stats.rds")

# ---------------------------------------------------------------------------
# Preview: what the central server would receive
# ---------------------------------------------------------------------------
message("\n--- Stats table structure (first 6 rows of Site A) ---")
print(head(stats_A[, 1:6]))
message("\nLocal statistics complete.")
