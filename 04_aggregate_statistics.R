# =============================================================================
# 04_aggregate_statistics.R
# Federated Cytometry Example — Central Server: Meta-Analysis
#
# Pools the two sites' aggregated statistics tables to test for sex differences
# per metacluster across the federated cohort.
#
# Method:
#   For each metacluster and each site, compute log-ratio of female:male
#   cell proportions per donor. Pool via weighted mean (inverse-variance
#   weighting on proportions via arcsin-sqrt stabilisation).
#
# Note: We use proportion-based testing here (not cell counts directly),
# because total cells per donor varies. We also use a simplified normal
# approximation suitable for a teaching example.
#
# Inputs:  results/site_A_stats.rds, results/site_B_stats.rds
# Outputs: results/federated_results.csv (printed to console)
# =============================================================================

set.seed(2024)

stats_A <- readRDS("results/site_A_stats.rds")
stats_B <- readRDS("results/site_B_stats.rds")

# Combine — the ONLY data the central server holds from the sites
# Align columns: shared markers get combined; site-specific markers filled with NA
all_cols <- union(names(stats_A), names(stats_B))
for (col in setdiff(all_cols, names(stats_A))) stats_A[[col]] <- NA_real_
for (col in setdiff(all_cols, names(stats_B))) stats_B[[col]] <- NA_real_
all_stats <- rbind(stats_A[, all_cols], stats_B[, all_cols])

metaclusters <- sort(unique(all_stats$metacluster))

# ---------------------------------------------------------------------------
# For each metacluster, estimate sex effect across sites
# ---------------------------------------------------------------------------
# Effect measure: log2(female_proportion / male_proportion)
# where proportion = n_cells(sex, mc) / total_cells(sex)
#
# Total cells per sex per site (from the stats table itself)
total_per_sex_site <- aggregate(n_cells ~ site + sex, data = all_stats, FUN = sum)

# Helper: get proportion and approximate SE
get_prop_and_se <- function(n_cells, n_total) {
  # arcsin-sqrt stabilised proportion
  p     <- n_cells / max(n_total, 1)
  p_safe <- (n_cells + 0.5) / (n_total + 1)   # add-half smoothing
  se    <- sqrt(p_safe * (1 - p_safe) / max(n_total, 1))
  list(p = p_safe, se = se)
}

results <- lapply(metaclusters, function(mc) {
  site_effects <- lapply(c("Site_A", "Site_B"), function(site) {
    sub <- all_stats[all_stats$metacluster == mc & all_stats$site == site, ]
    if (nrow(sub) == 0) return(NULL)

    n_female <- sub$n_cells[sub$sex == "female"]
    n_male   <- sub$n_cells[sub$sex == "male"]
    if (length(n_female) == 0) n_female <- 0L
    if (length(n_male)   == 0) n_male   <- 0L

    n_total_female <- total_per_sex_site$n_cells[
      total_per_sex_site$site == site & total_per_sex_site$sex == "female"]
    n_total_male <- total_per_sex_site$n_cells[
      total_per_sex_site$site == site & total_per_sex_site$sex == "male"]
    if (length(n_total_female) == 0 || n_total_female == 0) return(NULL)
    if (length(n_total_male)   == 0 || n_total_male   == 0) return(NULL)

    pf <- get_prop_and_se(n_female, n_total_female)
    pm <- get_prop_and_se(n_male,   n_total_male)

    # Log2 ratio
    log2_ratio <- log2(pf$p) - log2(pm$p)
    # Delta method SE for log2(p_f/p_m)
    se_log2 <- sqrt((pf$se / (pf$p * log(2)))^2 + (pm$se / (pm$p * log(2)))^2)

    list(
      site       = site,
      n_female   = n_female,
      n_male     = n_male,
      prop_f     = pf$p,
      prop_m     = pm$p,
      log2_ratio = log2_ratio,
      se_log2    = se_log2
    )
  })
  site_effects <- Filter(Negate(is.null), site_effects)
  if (length(site_effects) == 0) return(NULL)

  # Pool across sites via inverse-variance weighting
  weights    <- sapply(site_effects, function(x) 1 / x$se_log2^2)
  estimates  <- sapply(site_effects, function(x) x$log2_ratio)
  pooled_est <- sum(weights * estimates) / sum(weights)
  pooled_se  <- 1 / sqrt(sum(weights))
  z_score    <- pooled_est / pooled_se
  p_value    <- 2 * pnorm(-abs(z_score))

  ci_lo <- pooled_est - 1.96 * pooled_se
  ci_hi <- pooled_est + 1.96 * pooled_se

  data.frame(
    metacluster = mc,
    n_sites     = length(site_effects),
    n_female_total = sum(sapply(site_effects, `[[`, "n_female")),
    n_male_total   = sum(sapply(site_effects, `[[`, "n_male")),
    log2_ratio_FvM = round(pooled_est, 4),   # positive = females higher
    ci_lo          = round(ci_lo, 4),
    ci_hi          = round(ci_hi, 4),
    se             = round(pooled_se, 4),
    z_score        = round(z_score, 3),
    p_value        = p_value,
    stringsAsFactors = FALSE
  )
})

results_df <- do.call(rbind, Filter(Negate(is.null), results))
rownames(results_df) <- NULL

# BH multiple testing correction
results_df$p_adj_BH <- p.adjust(results_df$p_value, method = "BH")
results_df$significant <- results_df$p_adj_BH < 0.05

# Format p-values
results_df$p_value_fmt <- ifelse(
  results_df$p_value < 0.001,
  formatC(results_df$p_value, format = "e", digits = 2),
  round(results_df$p_value, 4)
)
results_df$p_adj_fmt <- ifelse(
  results_df$p_adj_BH < 0.001,
  formatC(results_df$p_adj_BH, format = "e", digits = 2),
  round(results_df$p_adj_BH, 4)
)

# Save
write.csv(results_df, "results/federated_results.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# Print summary
# ---------------------------------------------------------------------------
message("\n=== Federated Meta-Analysis Results ===")
message("(log2 ratio female/male cell proportion, pooled across sites)\n")

print_df <- results_df[, c("metacluster","n_sites","n_female_total","n_male_total",
                            "log2_ratio_FvM","ci_lo","ci_hi","p_adj_fmt","significant")]
colnames(print_df) <- c("MC","Sites","N_F","N_M","log2(F/M)","CI_lo","CI_hi","p_adj(BH)","sig")
print(print_df, row.names = FALSE)

sig_mcs <- results_df$metacluster[results_df$significant]
message("\nSignificant metaclusters (BH < 0.05): ",
        if (length(sig_mcs) > 0) paste(sig_mcs, collapse=", ") else "none")

pos_sig <- results_df[results_df$significant & results_df$log2_ratio_FvM > 0, ]
neg_sig <- results_df[results_df$significant & results_df$log2_ratio_FvM < 0, ]
message("  Female-enriched: ", if (nrow(pos_sig)>0) paste(pos_sig$metacluster, collapse=", ") else "none")
message("  Male-enriched:   ", if (nrow(neg_sig)>0) paste(neg_sig$metacluster, collapse=", ") else "none")

message("\nResults saved: results/federated_results.csv")
message("\nMeta-analysis complete.")
