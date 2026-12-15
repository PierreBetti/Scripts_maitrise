# ============================================================================
#  19_ch1_intraespece.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 19_ch1_intraespece.R\n------------------------------------------------------------------\n")

exiger("19_ch1_intraespece.R", "14_ch1_kegg.R", c("combined_clr", "meta_combined", "meta_ko_aligned"))

# ==============================================================================
# WITHIN-SPECIES HEATMAP + WILCOXON TEST
# ==============================================================================
cat("\n=== Within-species heatmap + Wilcoxon tests ===\n")

target_species <- if (exists("ESPECES_INTRA") && length(ESPECES_INTRA) > 0) {
  ESPECES_INTRA
} else {
  cat("ESPECES_INTRA absent : repli sur la selection historique.\n")
  c("Pseudomonas putida", "Pseudomonas fluorescens")
}
cat("Especes traitees :", paste(target_species, collapse = ", "), "\n")

for (sp in target_species) {
  
  cat("\n-- Species:", sp, "--\n")
  
  sp_samples <- meta_combined$sample[
    !is.na(meta_combined$Species) & meta_combined$Species == sp]
  n_mine <- sum(meta_combined[sp_samples, "Dataset"] == "Mine")
  n_kegg <- sum(meta_combined[sp_samples, "Dataset"] == "KEGG")
  if (n_mine < 3 || n_kegg < 3) {
    cat("  Effectifs insuffisants (", n_mine, " vs ", n_kegg, "), espece sautee.\n",
        sep = ""); next
  }
  
  sp_meta <- meta_combined[sp_samples, ]
  sp_clr  <- combined_clr[sp_samples,
                          intersect(colnames(combined_clr), meta_ko_aligned$ko)]
  cat("  Mine:", sum(sp_meta$Dataset == "Mine"),
      "| KEGG:", sum(sp_meta$Dataset == "KEGG"), "\n")
  
  sp_path  <- aggregate_by_pathway_kegg(sp_clr, meta_ko_aligned)
  feat_var <- apply(sp_path, 2, var)
  top30    <- names(sort(feat_var, decreasing = TRUE))[1:min(30, ncol(sp_path))]
  plot_mat <- t(sp_path[, top30])
  
  sv       <- apply(plot_mat, 2, var)
  keep_sp  <- intersect(names(sv[sv > 0]), rownames(sp_meta))
  plot_mat <- plot_mat[, keep_sp, drop = FALSE]
  sp_meta_f <- sp_meta[keep_sp, ]
  cat("  Samples after variance filter:", ncol(plot_mat), "\n")
  if (ncol(plot_mat) < 4) { cat("  Skipping.\n"); next }
  
  mine_cols <- keep_sp[sp_meta_f$Dataset == "Mine"]
  kegg_cols <- keep_sp[sp_meta_f$Dataset == "KEGG"]
  
  if (length(mine_cols) >= 2 && length(kegg_cols) >= 2) {
    wilcox_res <- lapply(top30, function(pw) {
      wt <- tryCatch(
        wilcox.test(as.numeric(plot_mat[pw, mine_cols]),
                    as.numeric(plot_mat[pw, kegg_cols]), exact = FALSE),
        error = function(e) list(p.value = NA_real_)
      )
      data.frame(Pathway   = pw,
                 p_value   = wt$p.value,
                 mean_Mine = mean(plot_mat[pw, mine_cols], na.rm = TRUE),
                 mean_KEGG = mean(plot_mat[pw, kegg_cols], na.rm = TRUE))
    })
    wilcox_df           <- do.call(rbind, wilcox_res)
    wilcox_df$p_adj_BH  <- p.adjust(wilcox_df$p_value, method = "BH")
    wilcox_df$direction <- ifelse(wilcox_df$mean_Mine > wilcox_df$mean_KEGG,
                                  "higher in aquifer", "higher in KEGG")
  } else {
    cat("  Not enough samples in one group for Wilcoxon.\n")
    wilcox_df <- data.frame(Pathway    = top30,
                            p_value   = NA_real_,
                            p_adj_BH  = NA_real_,
                            mean_Mine = rowMeans(plot_mat[top30, mine_cols, drop=FALSE]),
                            mean_KEGG = rowMeans(plot_mat[top30, kegg_cols, drop=FALSE]),
                            direction = NA_character_)
  }
  
  sp_tag <- gsub(" ", "_", sp)
  write.csv(wilcox_df, paste0("wilcoxon_pathways_", sp_tag, ".csv"), row.names = FALSE)
  cat("  Saved wilcoxon_pathways_", sp_tag, ".csv\n")
  
  sig <- wilcox_df[!is.na(wilcox_df$p_adj_BH) & wilcox_df$p_adj_BH < 0.05, ]
  cat("  Significant pathways (FDR < 0.05):", nrow(sig), "\n")
  if (nrow(sig) > 0)
    print(sig[order(sig$p_adj_BH), c("Pathway", "p_adj_BH", "direction")])
  
  row_labels <- sapply(top30, function(pw) {
    p <- wilcox_df$p_adj_BH[wilcox_df$Pathway == pw]
    if (length(p) == 0 || is.na(p)) return(pw)
    if (p < 0.01) return(paste0(pw, " **"))
    if (p < 0.05) return(paste0(pw, " *"))
    return(pw)
  })
  rownames(plot_mat) <- row_labels
  
  path_cats_sp <- sapply(top30, function(p) {
    cx <- meta_ko_aligned$Category[
      !is.na(meta_ko_aligned$Pathway) & meta_ko_aligned$Pathway == p]
    if (!length(cx)) return("OTHERS")
    names(sort(table(cx), decreasing = TRUE))[1]
  })
  path_cats_sp[is.na(path_cats_sp) | path_cats_sp == ""] <- "OTHERS"
  row_major_sp <- cat_to_major[path_cats_sp]
  row_major_sp[is.na(row_major_sp)] <- "Stress Response"
  row_split_sp <- factor(row_major_sp, levels = names(PAL_MAJOR))
  
  col_split_sp <- factor(sp_meta_f$Dataset, levels = c("Mine", "KEGG"))
  
  top_ann_sp <- HeatmapAnnotation(
    Habitat = sp_meta_f$Habitat,
    col     = list(Habitat = safe_colors(sp_meta_f$Habitat, PAL_HABITAT)),
    show_annotation_name = FALSE, show_legend = TRUE,
    annotation_legend_param = list(Habitat = list(title = "Habitat")))
  
  bot_ann_sp <- HeatmapAnnotation(
    Season = anno_text(
      ifelse(is.na(sp_meta_f$Season), "", sp_meta_f$Season),
      rot = 90, just = "right", gp = gpar(fontsize = 7, fontface = "bold")),
    show_annotation_name = FALSE)
  
  left_ann_sp <- rowAnnotation(
    Group = row_split_sp,
    col   = list(Group = PAL_MAJOR),
    show_annotation_name = FALSE, show_legend = TRUE,
    width = unit(3, "mm"))
  
  n_c_sp <- ncol(plot_mat); n_r_sp <- nrow(plot_mat)
  c_w_sp <- max(4, min(10, 120 / n_c_sp))
  c_h_sp <- max(5, min(12, 150 / n_r_sp))
  
  ht_sp <- Heatmap(
    plot_mat, name = "CLR", col = body_col,
    top_annotation    = top_ann_sp,
    bottom_annotation = bot_ann_sp,
    left_annotation   = left_ann_sp,
    row_split         = row_split_sp,
    column_split      = col_split_sp,
    cluster_rows             = TRUE,  cluster_columns          = TRUE,
    cluster_row_slices       = FALSE, cluster_column_slices    = FALSE,
    show_row_dend            = FALSE, show_column_dend         = TRUE,
    show_column_names        = FALSE, show_row_names           = TRUE,
    width                    = unit(n_c_sp * c_w_sp, "mm"),
    height                   = unit(n_r_sp * c_h_sp, "mm"),
    row_names_gp    = gpar(fontsize = max(6, min(10, c_h_sp)), fontface = "bold"),
    row_title_gp    = gpar(fontsize = 9,  fontface = "bold"),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    border          = TRUE,
    row_gap         = unit(2, "mm"),
    column_gap      = unit(3, "mm"),
    heatmap_legend_param = list(title = "CLR value", legend_height = unit(3, "cm"))
  )
  
  out_file  <- paste0("heatmap_within_species_", sp_tag, ".pdf")
  pdf_w_sp  <- (n_c_sp * c_w_sp) / 25.4 + 5.5
  pdf_h_sp  <- (n_r_sp * c_h_sp) / 25.4 + 4.0
  
  pdf(out_file, width = pdf_w_sp, height = pdf_h_sp)
  draw(ht_sp, merge_legend = TRUE,
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       padding = unit(c(2, 2, 2, 2), "mm"))
  grid.text(paste0(sp, " - Aquifer isolates vs KEGG reference genomes"),
            x = 0.5, y = 0.99, just = c("centre", "top"),
            gp = gpar(fontsize = 11, fontface = "bold"))
  grid.text("* FDR < 0.05   ** FDR < 0.01   (Wilcoxon rank-sum, BH correction)",
            x = 0.01, y = 0.01, just = c("left", "bottom"),
            gp = gpar(fontsize = 7, col = "grey40"))
  dev.off()
  cat("  Saved", out_file, "(", round(pdf_w_sp,1), "x", round(pdf_h_sp,1), "inches)\n")
}

cat("\n=== Within-species analysis complete ===\n")
for (sp in target_species) {
  tag <- gsub(" ", "_", sp)
  cat("  heatmap_within_species_", tag, ".png\n", sep = "")
  cat("  wilcoxon_pathways_", tag, ".csv\n", sep = "")
}
