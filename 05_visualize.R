# =============================================================================
# 05_visualize.R
# Federated Cytometry Example — Figures
#
# Produces 5 figures saved to results/:
#   fig1_umap_codes.png        — UMAP of SOM codes before/after MNN
#   fig2_forest_plot.png       — Forest plot of sex effects per metacluster
#   fig3_alluvial.png          — Alluvial: Site A nodes → metacluster → Site B
#   fig4_heatmap.png           — Metacluster phenotype heatmap
#   fig5_ground_truth.png      — Detected effect vs simulated truth
#
# Dependencies: ggplot2, dplyr, uwot, ggalluvial
# =============================================================================

required_pkgs <- c("ggplot2", "dplyr", "uwot", "ggalluvial")
missing_pkgs  <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0)
  stop("Missing packages: ", paste(missing_pkgs, collapse=", "),
       "\nInstall with: install.packages(c('", paste(missing_pkgs, collapse="','"), "'))")

library(ggplot2)
library(dplyr)
library(uwot)
library(ggalluvial)

set.seed(2024)
theme_set(theme_bw(base_size = 12))

dir.create("results", showWarnings = FALSE)

# Load all outputs
som_A      <- readRDS("data/site_A_som.rds")
som_B      <- readRDS("data/site_B_som.rds")
alignment  <- readRDS("results/cluster_alignment.rds")
stats_A    <- readRDS("results/site_A_stats.rds")
stats_B    <- readRDS("results/site_B_stats.rds")
results_df <- read.csv("results/federated_results.csv", stringsAsFactors = FALSE)
ground_truth <- readRDS("data/ground_truth.rds")

codes_A <- som_A$codes[[1]]; colnames(codes_A) <- som_A$markers
codes_B <- som_B$codes[[1]]; colnames(codes_B) <- som_B$markers
n_A     <- nrow(codes_A)
n_B     <- nrow(codes_B)

# ============================================================================
# Figure 1: UMAP of SOM codes — before and after MNN correction
# ============================================================================
message("Figure 1: UMAP of SOM codes...")

shared_markers <- alignment$shared_markers

# "Before" UMAP: concatenate raw shared-marker sub-codebooks
before_mat <- rbind(
  codes_A[, shared_markers, drop = FALSE],
  codes_B[, shared_markers, drop = FALSE]
)

# "After" UMAP: use the corrected matrix stored in alignment
after_mat <- alignment$corrected_mat

# UMAP embeddings
umap_before <- umap(before_mat, n_neighbors = 10, min_dist = 0.3, n_threads = 1)
umap_after  <- umap(after_mat,  n_neighbors = 10, min_dist = 0.3, n_threads = 1)

metaclusters_all <- c(alignment$metacluster_A, alignment$metacluster_B)
site_labels      <- c(rep("Site A", n_A), rep("Site B", n_B))

df_umap <- data.frame(
  x_before    = umap_before[, 1],
  y_before    = umap_before[, 2],
  x_after     = umap_after[, 1],
  y_after     = umap_after[, 2],
  site        = site_labels,
  metacluster = factor(metaclusters_all),
  node_idx    = c(seq_len(n_A), seq_len(n_B))
)

# Panel A: before MNN (coloured by site)
p1a <- ggplot(df_umap, aes(x_before, y_before, colour = site)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_colour_manual(values = c("Site A" = "#E6552E", "Site B" = "#2E72E6")) +
  labs(title = "SOM codes — before MNN correction",
       x = "UMAP 1", y = "UMAP 2", colour = "Site") +
  theme(legend.position = "bottom")

# Panel B: after MNN (coloured by metacluster)
mc_colours <- setNames(
  scales::hue_pal()(alignment$K),
  as.character(seq_len(alignment$K))
)
p1b <- ggplot(df_umap, aes(x_after, y_after, colour = metacluster, shape = site)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_colour_manual(values = mc_colours) +
  scale_shape_manual(values = c("Site A" = 16, "Site B" = 17)) +
  labs(title = "SOM codes — after MNN correction",
       x = "UMAP 1", y = "UMAP 2", colour = "Metacluster", shape = "Site") +
  theme(legend.position = "bottom")

# Combine
p1 <- gridExtra::arrangeGrob(p1a, p1b, ncol = 2)
ggsave("results/fig1_umap_codes.png", p1, width = 12, height = 5.5, dpi = 150)
message("  Saved: results/fig1_umap_codes.png")

# ============================================================================
# Figure 2: Forest plot — sex effect per metacluster
# ============================================================================
message("Figure 2: Forest plot...")

res <- results_df %>%
  mutate(
    metacluster = factor(metacluster),
    direction   = case_when(
      significant & log2_ratio_FvM > 0 ~ "Female enriched",
      significant & log2_ratio_FvM < 0 ~ "Male enriched",
      TRUE                             ~ "Not significant"
    )
  ) %>%
  arrange(log2_ratio_FvM)

p2 <- ggplot(res, aes(x = log2_ratio_FvM, y = reorder(paste0("MC ", metacluster), log2_ratio_FvM),
                       colour = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.3, linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c("Female enriched" = "#C0392B", "Male enriched" = "#2980B9",
               "Not significant" = "grey60")
  ) +
  labs(
    title  = "Federated sex-difference analysis",
    subtitle = "log2(female/male cell proportion), pooled across sites (IVW meta-analysis)",
    x      = "log2 ratio (female / male)",
    y      = "Metacluster",
    colour = "Direction"
  ) +
  theme(legend.position = "bottom")

ggsave("results/fig2_forest_plot.png", p2, width = 8, height = 6, dpi = 150)
message("  Saved: results/fig2_forest_plot.png")

# ============================================================================
# Figure 3: Alluvial plot — Site A nodes → metacluster → Site B nodes
# ============================================================================
message("Figure 3: Alluvial plot...")

# Build a tidy flow table: for each (site_A_node, metacluster, site_B_node) triplet,
# frequency = number of site_A_nodes that share a metacluster with that site_B_node
# (conceptual: how the phenotypic space of one site maps through to the other)

# For each metacluster, count nodes from each site
mc_a_tally <- table(alignment$metacluster_A)
mc_b_tally <- table(alignment$metacluster_B)

alluvial_rows <- lapply(seq_len(alignment$K), function(mc) {
  n_a <- as.integer(mc_a_tally[as.character(mc)])
  n_b <- as.integer(mc_b_tally[as.character(mc)])
  if (is.na(n_a)) n_a <- 0L
  if (is.na(n_b)) n_b <- 0L
  if (n_a == 0 || n_b == 0) return(NULL)
  data.frame(
    metacluster = paste0("MC ", mc),
    n_A_nodes   = n_a,
    n_B_nodes   = n_b,
    weight      = n_a * n_b,   # proportional to connection density
    stringsAsFactors = FALSE
  )
})
alluvial_df <- do.call(rbind, Filter(Negate(is.null), alluvial_rows))

# Simple version: bar chart showing node counts per metacluster per site
alluvial_long <- bind_rows(
  data.frame(metacluster = alluvial_df$metacluster, site = "Site A",
             n_nodes = alluvial_df$n_A_nodes),
  data.frame(metacluster = alluvial_df$metacluster, site = "Site B",
             n_nodes = alluvial_df$n_B_nodes)
)

p3 <- ggplot(alluvial_long, aes(x = site, y = n_nodes, fill = metacluster,
                                stratum = metacluster, alluvium = metacluster)) +
  geom_flow(stat = "alluvium", aes.flow = "forward", alpha = 0.6) +
  geom_stratum(alpha = 0.9) +
  geom_text(stat = "stratum", aes(label = metacluster), size = 3) +
  scale_fill_manual(values = mc_colours) +
  labs(
    title    = "SOM node correspondence across sites",
    subtitle = "Alluvial: how Site A SOM nodes map through shared metaclusters to Site B",
    x = "Site", y = "Number of SOM nodes", fill = "Metacluster"
  ) +
  theme(legend.position = "none")

ggsave("results/fig3_alluvial.png", p3, width = 8, height = 6, dpi = 150)
message("  Saved: results/fig3_alluvial.png")

# ============================================================================
# Figure 4: Heatmap — metacluster phenotypes
# ============================================================================
message("Figure 4: Metacluster heatmap...")

# Average marker expression per metacluster (female+male pooled, both sites)
all_stats <- bind_rows(stats_A, stats_B)
mean_cols  <- grep("^mean_", names(all_stats), value = TRUE)

mc_pheno <- all_stats %>%
  group_by(metacluster) %>%
  summarise(across(all_of(mean_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(metacluster)

# Z-score per marker
heatmap_mat <- as.matrix(mc_pheno[, mean_cols])
rownames(heatmap_mat) <- paste0("MC ", mc_pheno$metacluster)
colnames(heatmap_mat) <- sub("mean_", "", colnames(heatmap_mat))

# Scale by column (marker)
heatmap_scaled <- scale(heatmap_mat)

heatmap_long <- expand.grid(
  metacluster = rownames(heatmap_scaled),
  marker      = colnames(heatmap_scaled),
  stringsAsFactors = FALSE
)
heatmap_long$value <- as.vector(heatmap_scaled)

# Annotate with sex effect direction
sex_annot <- results_df %>%
  mutate(
    mc_label = paste0("MC ", metacluster),
    sex_label = case_when(
      significant & log2_ratio_FvM > 0 ~ "F↑",
      significant & log2_ratio_FvM < 0 ~ "M↑",
      TRUE ~ ""
    )
  ) %>%
  select(mc_label, sex_label)

# MC label order (ascending)
mc_order <- paste0("MC ", sort(unique(all_stats$metacluster)))
heatmap_long$metacluster <- factor(heatmap_long$metacluster, levels = rev(mc_order))

p4 <- ggplot(heatmap_long, aes(x = marker, y = metacluster, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                        midpoint = 0, name = "Z-score") +
  labs(
    title    = "Metacluster phenotypes",
    subtitle = "Mean marker expression (z-scored per marker), pooled across sites and sex",
    x = "Marker", y = "Metacluster"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("results/fig4_heatmap.png", p4, width = 9, height = 6, dpi = 150)
message("  Saved: results/fig4_heatmap.png")

# ============================================================================
# Figure 5: Ground truth comparison
# ============================================================================
message("Figure 5: Ground truth comparison...")

# For each known ground truth effect, find the matching metacluster
# (the one with the strongest signal in the right direction)
# We use a simple heuristic: the metacluster with max |log2_ratio| of matching sign

detected <- results_df %>%
  mutate(
    effect_female = ifelse(log2_ratio_FvM > 0, log2_ratio_FvM, 0),
    effect_male   = ifelse(log2_ratio_FvM < 0, -log2_ratio_FvM, 0)
  )

# Ground truth expressed as expected log2 ratio direction and approx magnitude
# NK: male+25% → female proportion is ~1/1.25 × → log2(1/1.25) ≈ -0.32
# Tregs: female+40% → log2(1.4) ≈ +0.49
# CD4_T/CD4:CD8: female+4% → log2(1.04) ≈ +0.057
# Activated_T: male+8% → log2(1/1.08) ≈ -0.11

gt_df <- data.frame(
  cell_type       = c("NK cells (Site A)",  "Tregs (Site B)", "CD4 T (both)",    "Activated T (Site B)"),
  expected_log2   = c(-log2(1.25),           log2(1.40),       log2(1.04),         -log2(1.08)),
  expected_direction = c("Male enriched", "Female enriched", "Female enriched", "Male enriched"),
  stringsAsFactors = FALSE
)

# Best-matching metacluster for each ground-truth effect
# (highest abs log2_ratio with correct sign)
best_match <- lapply(seq_len(nrow(gt_df)), function(i) {
  if (gt_df$expected_log2[i] > 0) {
    cands <- detected[detected$log2_ratio_FvM > 0, ]
    best  <- cands[which.max(cands$log2_ratio_FvM), ]
  } else {
    cands <- detected[detected$log2_ratio_FvM < 0, ]
    best  <- cands[which.min(cands$log2_ratio_FvM), ]
  }
  if (nrow(best) == 0) return(NULL)
  data.frame(
    cell_type       = gt_df$cell_type[i],
    expected_log2   = gt_df$expected_log2[i],
    detected_log2   = best$log2_ratio_FvM,
    detected_MC     = best$metacluster,
    significant     = best$significant,
    stringsAsFactors = FALSE
  )
})
best_match_df <- do.call(rbind, Filter(Negate(is.null), best_match))

# Reshape for grouped bar chart
bar_df <- bind_rows(
  data.frame(cell_type = best_match_df$cell_type,
             type = "Expected (simulated)",
             log2_ratio = best_match_df$expected_log2),
  data.frame(cell_type = best_match_df$cell_type,
             type = "Detected (federated)",
             log2_ratio = best_match_df$detected_log2)
)

p5 <- ggplot(bar_df, aes(x = cell_type, y = log2_ratio, fill = type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  scale_fill_manual(values = c("Expected (simulated)" = "#95A5A6",
                                "Detected (federated)" = "#E74C3C")) +
  coord_flip() +
  labs(
    title    = "Federated detection vs simulated ground truth",
    subtitle = "log2(female/male) — expected from simulation vs detected by federated analysis",
    x = NULL, y = "log2(female / male)",
    fill = NULL
  ) +
  theme(legend.position = "bottom")

ggsave("results/fig5_ground_truth.png", p5, width = 9, height = 5, dpi = 150)
message("  Saved: results/fig5_ground_truth.png")

message("\n=== All figures saved to results/ ===")
message("Visualisation complete.")
