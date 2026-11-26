# =============================================================================
# 02_align_clusters.R
# Federated Cytometry Example — Central Server: Cluster Space Alignment
#
# This script runs on the CENTRAL SERVER. It receives only codebooks and
# panel definitions — no raw cell data.
#
# Strategy:
#   1. Extract the shared markers (CD3, CD4, CD8, CD45) from each codebook
#   2. Apply MNN batch correction (batchelor::mnnCorrect) on shared dimensions
#   3. Cluster the corrected codebook nodes with hierarchical clustering
#   4. Assign each node a metacluster ID
#
# Dependencies: batchelor, SummarizedExperiment (Bioconductor)
#
# Inputs:  data/site_A_som.rds, data/site_B_som.rds
# Outputs: results/cluster_alignment.rds
# =============================================================================

has_batchelor <- requireNamespace("batchelor", quietly = TRUE) &&
                 requireNamespace("SummarizedExperiment", quietly = TRUE)

if (!has_batchelor) {
  message("NOTE: batchelor/SummarizedExperiment not found.")
  message("      Falling back to cosine-similarity matching.")
  message("      Install Bioconductor packages for the full MNN approach:")
  message("      BiocManager::install(c('batchelor', 'SummarizedExperiment'))")
}

set.seed(2024)
K_METACLUSTERS <- 10   # number of metaclusters to define

# ---------------------------------------------------------------------------
# Load codebooks (the ONLY site data the central server receives)
# ---------------------------------------------------------------------------
som_A <- readRDS("data/site_A_som.rds")
som_B <- readRDS("data/site_B_som.rds")

codes_A <- som_A$codes[[1]]
codes_B <- som_B$codes[[1]]
colnames(codes_A) <- som_A$markers
colnames(codes_B) <- som_B$markers

message("Site A codebook: ", nrow(codes_A), " nodes × ", ncol(codes_A), " markers")
message("Site B codebook: ", nrow(codes_B), " nodes × ", ncol(codes_B), " markers")

shared_markers <- intersect(colnames(codes_A), colnames(codes_B))
message("Shared markers (alignment backbone): ", paste(shared_markers, collapse = ", "))

codes_A_shared <- codes_A[, shared_markers, drop = FALSE]
codes_B_shared <- codes_B[, shared_markers, drop = FALSE]

# ---------------------------------------------------------------------------
# Option 1: MNN batch correction (requires batchelor)
# ---------------------------------------------------------------------------
if (has_batchelor) {
  message("\n--- Applying MNN batch correction ---")

  # mnnCorrect expects features in rows, samples/nodes in columns
  mnn_result <- batchelor::mnnCorrect(
    t(codes_A_shared),   # shared_markers × nodes_A
    t(codes_B_shared),   # shared_markers × nodes_B
    k = 5,               # number of mutual nearest neighbours
    cos.norm.in  = TRUE,
    cos.norm.out = TRUE
  )

  corrected_mat <- t(SummarizedExperiment::assay(mnn_result, "corrected"))
  # corrected_mat: (nodes_A + nodes_B) × shared_markers

  n_A <- nrow(codes_A_shared)
  n_B <- nrow(codes_B_shared)
  corrected_A <- corrected_mat[seq_len(n_A), , drop = FALSE]
  corrected_B <- corrected_mat[n_A + seq_len(n_B), , drop = FALSE]
  message("  MNN correction done. Corrected matrix: ", nrow(corrected_mat), " × ", ncol(corrected_mat))

} else {
  # ---------------------------------------------------------------------------
  # Option 2 (fallback): L2-normalise each codebook to unit sphere per marker,
  # no explicit correction — clustering will still work but batch effects remain
  # ---------------------------------------------------------------------------
  message("\n--- Fallback: L2 normalisation (no MNN) ---")
  l2_norm <- function(x) {
    norms <- sqrt(rowSums(x^2))
    x / (norms + 1e-9)
  }
  corrected_A <- l2_norm(codes_A_shared)
  corrected_B <- l2_norm(codes_B_shared)
  corrected_mat <- rbind(corrected_A, corrected_B)
}

# ---------------------------------------------------------------------------
# Hierarchical clustering on combined corrected codebook
# ---------------------------------------------------------------------------
message("\n--- Hierarchical clustering (k = ", K_METACLUSTERS, " metaclusters) ---")

dist_mat   <- dist(corrected_mat, method = "euclidean")
hc         <- hclust(dist_mat, method = "ward.D2")
metacluster_all <- cutree(hc, k = K_METACLUSTERS)

n_A <- nrow(codes_A)
n_B <- nrow(codes_B)
metacluster_A <- metacluster_all[seq_len(n_A)]
metacluster_B <- metacluster_all[n_A + seq_len(n_B)]

# Remap metacluster IDs so they're sorted by mean CD4 expression
# (makes downstream visualisation more intuitive)
mc_cd4_mean <- tapply(
  c(corrected_A[, "CD4"], corrected_B[, "CD4"]),
  c(metacluster_A, metacluster_B),
  mean
)
rank_map    <- rank(mc_cd4_mean, ties.method = "first")
metacluster_A <- rank_map[as.character(metacluster_A)]
metacluster_B <- rank_map[as.character(metacluster_B)]
names(metacluster_A) <- paste0("A_node_", seq_len(n_A))
names(metacluster_B) <- paste0("B_node_", seq_len(n_B))

message("  Metacluster distribution (Site A): ", paste(table(metacluster_A), collapse=" "), " nodes")
message("  Metacluster distribution (Site B): ", paste(table(metacluster_B), collapse=" "), " nodes")

# ---------------------------------------------------------------------------
# Save alignment result (sent back to both sites)
# The sites receive only the integer node→metacluster mapping.
# ---------------------------------------------------------------------------
alignment <- list(
  metacluster_A   = metacluster_A,   # integer vector length = n_nodes_A
  metacluster_B   = metacluster_B,   # integer vector length = n_nodes_B
  shared_markers  = shared_markers,
  K               = K_METACLUSTERS,
  corrected_mat   = corrected_mat,   # retained on server for visualisation only
  hclust_obj      = hc,
  method          = if (has_batchelor) "MNN" else "L2_fallback"
)

dir.create("results", showWarnings = FALSE)
saveRDS(alignment, "results/cluster_alignment.rds")
message("\nAlignment saved: results/cluster_alignment.rds")
message("Method used: ", alignment$method)
message("\nCluster alignment complete.")
