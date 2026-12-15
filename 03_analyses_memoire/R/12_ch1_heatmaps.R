# ============================================================================
#  12_ch1_heatmaps.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 12_ch1_heatmaps.R\n------------------------------------------------------------------\n")

exiger("12_ch1_heatmaps.R", "01_data.R", c("meta_df", "count_mat", "meta_ko"))

# ==============================================================================
# RUN HEATMAPS
# ==============================================================================
subsets <- list(
  all         = list(samples = rownames(meta_df),
                     label   = "All samples"),
  pure        = list(samples = rownames(meta_df)[meta_df$Source == "pure"],
                     label   = "Pure"),
  co          = list(samples = rownames(meta_df)[meta_df$Source == "co"],
                     label   = "Co"),
  ps_pure     = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas" &
                                                   meta_df$Source == "pure"],
                     label   = "Pseudomonas pure"),
  ps_co       = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas" &
                                                   meta_df$Source == "co"],
                     label   = "Pseudomonas co"),
  ps_combined = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas"],
                     label   = "Pseudomonas combined")
)

for (subset_name in names(subsets)) {
  s         <- subsets[[subset_name]]
  samples   <- s$samples
  label     <- s$label
  meta_sub  <- meta_df[samples, ]
  count_sub <- count_mat[samples, ]
  
  cat("\n== Subset:", label, "(", length(samples), "samples) ==\n")
  
  cat("\n  Level: Category\n")
  cat_sub <- aggregate_heatmap(count_sub, "Category", meta_ko)
  plot_complex_heatmap(
    data_mat   = cat_sub,
    meta_sub   = meta_sub,
    top_n      = ncol(cat_sub),
    feat_label = "Category",
    filename   = paste0("heatmap_", subset_name, "_category.pdf")
  )
  
  cat("\n  Level: Pathway\n")
  path_sub <- aggregate_heatmap(count_sub, "Pathway", meta_ko)
  plot_complex_heatmap(
    data_mat   = path_sub,
    meta_sub   = meta_sub,
    top_n      = 30,
    feat_label = "Pathway",
    filename   = paste0("heatmap_", subset_name, "_pathway.pdf"),
    meta_ko    = meta_ko
  )
  
  cat("\n  Level: Function\n")
  plot_complex_heatmap(
    data_mat   = count_sub,
    meta_sub   = meta_sub,
    top_n      = 30,
    feat_label = "Function",
    filename   = paste0("heatmap_", subset_name, "_function.pdf"),
    meta_ko    = meta_ko
  )
}

cat("\n=== All heatmaps saved ===\n")

