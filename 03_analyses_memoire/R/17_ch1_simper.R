# ============================================================================
#  17_ch1_simper.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 17_ch1_simper.R\n------------------------------------------------------------------\n")

exiger("17_ch1_simper.R", "16_ch1_habitat.R", c("path_mat_kegg", "meta_combined", "aq_only_samples"))

# ==============================================================================
# SIMPER
# ==============================================================================
cat("\n=== SIMPER analyses ===\n")

simper_meta <- meta_combined[rownames(path_mat_kegg), ]

# -- Helper --------------------------------------------------------------------
run_simper_ch1 <- function(mat, grouping, label, filename_tag) {
  valid <- !is.na(grouping) & grouping != ""
  if (sum(valid) < 4 || length(unique(grouping[valid])) < 2) {
    cat("  Skipping", label, "(insufficient data)\n"); return(invisible(NULL))
  }
  cat("\n--", label, "--\n")
  sim <- simper(mat[valid, ], grouping[valid], permutations = 999)
  sm  <- summary(sim)
  all_dfs <- list()
  for (comp in names(sm)) {
    df              <- as.data.frame(sm[[comp]])
    df$pathway      <- rownames(df)
    df$comparison   <- comp
    df$label        <- label
    df$significant  <- ifelse(!is.na(df$p) & df$p < 0.05, "YES", "no")
    df <- df[order(df$average, decreasing = TRUE), ]
    cat("  Comparison:", comp, "\n")
    print(head(df[, c("pathway", "average", "sd", "ratio", "cumsum", "p")], 20))
    fname <- paste0("simper_", filename_tag, "_",
                    gsub("[^A-Za-z0-9]", "_", comp), ".csv")
    write.csv(df, fname, row.names = FALSE)
    cat("  Saved:", fname, "\n")
    all_dfs[[comp]] <- df
  }
  return(invisible(bind_rows(all_dfs)))
}

# -- 1. Mine vs KEGG - all habitats combined --------------------------------
run_simper_ch1(
  mat          = path_mat_kegg,
  grouping     = simper_meta$Dataset,
  label        = "Mine vs KEGG (all habitats)",
  filename_tag = "dataset_allhabitats"
)

# -- 2. Aquifer vs Soil/rhizosphere - all samples ---------------------------
hab_mask <- simper_meta$Habitat %in% c("aquifer", "soil/rhizosphere")
run_simper_ch1(
  mat          = path_mat_kegg[hab_mask, ],
  grouping     = simper_meta$Habitat[hab_mask],
  label        = "Aquifer vs Soil/rhizosphere",
  filename_tag = "habitat"
)

# -- 3. Mine vs KEGG - aquifer only -----------------------------------------
aq_in_simper  <- intersect(aq_only_samples, rownames(path_mat_kegg))
meta_aq_simper <- simper_meta[aq_in_simper, ]
run_simper_ch1(
  mat          = path_mat_kegg[aq_in_simper, ],
  grouping     = meta_aq_simper$Dataset,
  label        = "Mine vs KEGG (aquifer only)",
  filename_tag = "dataset_aquiferonly"
)

