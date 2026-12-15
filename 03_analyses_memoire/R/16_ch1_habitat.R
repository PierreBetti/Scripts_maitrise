# ============================================================================
#  16_ch1_habitat.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 16_ch1_habitat.R\n------------------------------------------------------------------\n")

exiger("16_ch1_habitat.R", "15d_ch1_restreindre_purs.R", c("combined_clr", "meta_combined", "d_combined"))

cat("\nJeu analyse :", nrow(meta_combined), "genomes",
    "(", sum(meta_combined$Dataset == "Mine"), "de cette etude,",
    sum(meta_combined$Dataset == "KEGG"), "references )\n")

# ==============================================================================
# AQUIFER vs SOIL PERMANOVA
# ==============================================================================
hab_samples <- meta_combined$sample[
  meta_combined$Habitat %in% c("aquifer", "soil/rhizosphere")]
meta_hab    <- meta_combined[hab_samples, ]
d_mat       <- as.matrix(d_combined)
d_hab       <- as.dist(d_mat[hab_samples, hab_samples])

cat("\nGroup sizes:\n"); print(table(meta_hab$Habitat))

bd_hab <- betadisper(d_hab, meta_hab$Habitat)
pt_hab <- permutest(bd_hab, permutations = 999)
cat("Betadisper [aquifer vs soil/rhizosphere]: p =",
    round(pt_hab$tab$`Pr(>F)`[1], 4),
    ifelse(pt_hab$tab$`Pr(>F)`[1] > 0.05, "(met)", "(VIOLATED)"), "\n")
noter_betadisper("Aquifere vs sol/rhizosphere", "KO", "Habitat",
                 pt_hab$tab$`Pr(>F)`[1], 2)

res_hab <- adonis2(d_hab ~ Species + Habitat,
                   data         = meta_hab,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(res_hab)
write.csv(as.data.frame(res_hab), "permanova_aquifer_vs_soil.csv")
cat("Saved permanova_aquifer_vs_soil.csv\n")

# -- Habitat without Species covariate -----------------------------------------
cat("\n-- Robustness check: Habitat-only PERMANOVA (no Species covariate) --\n")

res_hab_simple <- adonis2(d_hab ~ Habitat,
                          data         = meta_hab,
                          permutations = 999,
                          by           = "margin",
                          na.action    = na.omit)
print(res_hab_simple)
write.csv(as.data.frame(res_hab_simple), "permanova_habitat_only.csv")
cat("Saved permanova_habitat_only.csv\n")

r2_full   <- round(as.data.frame(res_hab)["Habitat",    "R2"], 4)
r2_simple <- round(as.data.frame(res_hab_simple)["Habitat", "R2"], 4)
p_simple  <- as.data.frame(res_hab_simple)["Habitat", "Pr(>F)"]

cat("\n  Full model   (Species + Habitat) - Habitat R2 =", r2_full,
    "  p =", as.data.frame(res_hab)["Habitat", "Pr(>F)"], "\n")
cat("  Simple model (Habitat only)       - Habitat R2 =", r2_simple,
    "  p =", p_simple, "\n")

if (!is.na(p_simple) && p_simple <= 0.05) {
  cat("  Habitat effect is significant in BOTH models.",
      "The result is robust - species composition does not explain away",
      "the habitat signal.\n")
} else {
  cat("  Habitat effect is NOT significant without the Species covariate.",
      "The signal depends on controlling for species composition.\n")
}


# ==============================================================================
# AQUIFER-ONLY COMPARISON (Mine vs KEGG)
# ==============================================================================
cat("\n=== Aquifer-only comparison (Mine vs KEGG) ===\n")

# -- Aquifer subset ------------------------------------------------------------
aq_only_samples <- meta_combined$sample[meta_combined$Habitat == "aquifer"]
meta_aq_only    <- meta_combined[aq_only_samples, ]
clr_aq_only     <- combined_clr[aq_only_samples, ]

cat("Aquifer-only subset:\n")
print(table(meta_aq_only$Dataset, meta_aq_only$Habitat))
cat("Species distribution (Mine):\n")
print(sort(table(meta_aq_only$Species[meta_aq_only$Dataset == "Mine"]),
           decreasing = TRUE))
cat("Species distribution (KEGG aquifer):\n")
print(sort(table(meta_aq_only$Species[meta_aq_only$Dataset == "KEGG"]),
           decreasing = TRUE))

# -- PERMANOVA -----------------------------------------------------------------
cat("\n-- PERMANOVA: Mine vs KEGG (aquifer only) --\n")
d_aq <- dist(clr_aq_only, method = "euclidean")

test_bd_aq <- function(grouping, label) {
  valid <- !is.na(grouping) & grouping != ""
  if (sum(valid) < 4 || length(unique(grouping[valid])) < 2)
    return(invisible(NULL))
  d_sub <- as.dist(as.matrix(d_aq)[valid, valid])
  bd    <- betadisper(d_sub, grouping[valid])
  pt    <- permutest(bd, permutations = 999)
  pv    <- pt$tab$`Pr(>F)`[1]
  cat("  Betadisper [", label, "]: p =", round(pv, 4),
      ifelse(pv > 0.05, "(met)", "(VIOLATED)"), "\n")
  noter_betadisper("Sous-ensemble aquifere (Mine vs KEGG)", "KO", label, pv,
                   length(unique(grouping[valid])))
}
test_bd_aq(meta_aq_only$Dataset, "Dataset")
test_bd_aq(meta_aq_only$Species, "Species")

perm_aq <- adonis2(d_aq ~ Species + Dataset,
                   data         = meta_aq_only,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(perm_aq)
write.csv(as.data.frame(perm_aq), "permanova_aquifer_mine_vs_kegg.csv")
cat("Saved permanova_aquifer_mine_vs_kegg.csv\n")

perm_aq_simple <- adonis2(d_aq ~ Dataset,
                          data         = meta_aq_only,
                          permutations = 999,
                          by           = "margin",
                          na.action    = na.omit)
cat("\n  Dataset-only model (no Species covariate):\n")
print(perm_aq_simple)
write.csv(as.data.frame(perm_aq_simple), "permanova_aquifer_dataset_only.csv")
cat("Saved permanova_aquifer_dataset_only.csv\n")

r2_full_aq   <- round(as.data.frame(perm_aq)["Dataset", "R2"], 4)
r2_simp_aq   <- round(as.data.frame(perm_aq_simple)["Dataset", "R2"], 4)
p_full_aq    <- as.data.frame(perm_aq)["Dataset", "Pr(>F)"]
p_simp_aq    <- as.data.frame(perm_aq_simple)["Dataset", "Pr(>F)"]
cat("\n  Full model   (Species + Dataset) - Dataset R2 =", r2_full_aq,
    "  p =", p_full_aq, "\n")
cat("  Simple model (Dataset only)       - Dataset R2 =", r2_simp_aq,
    "  p =", p_simp_aq, "\n")

# -- Hotelling T2 --------------------------------------------------------------
cat("\n-- Robust centroid test: PCoA + Hotelling T2 --\n")

max_k     <- min(nrow(meta_aq_only) - 1, 30)
pcoa_aq   <- cmdscale(d_aq, k = max_k, eig = TRUE)
eigenvals <- pcoa_aq$eig
eigenvals <- eigenvals[eigenvals > 0]
var_exp   <- cumsum(eigenvals) / sum(eigenvals)
n_axes    <- max(2, which(var_exp >= 0.80)[1])
n_axes    <- min(n_axes, ncol(pcoa_aq$points))
cat("  PCoA axes retained (>= 80% variance):", n_axes,
    "(", round(var_exp[n_axes] * 100, 1), "% explained)\n")
pcoa_scores <- as.data.frame(pcoa_aq$points[, 1:n_axes])
pcoa_scores$sample  <- rownames(pcoa_scores)
pcoa_scores$Dataset <- meta_aq_only$Dataset
pcoa_scores$Species <- meta_aq_only$Species

mat_mine <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "Mine",
                                  paste0("V", 1:n_axes)])
mat_kegg <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "KEGG",
                                  paste0("V", 1:n_axes)])

ht_overall <- hotelling_perm(mat_mine, mat_kegg)
cat("\n  Overall Mine vs KEGG aquifer:\n")
cat("    T2 =", ht_overall$T2,
    "| p =", ht_overall$p,
    "| n_Mine =", ht_overall$n_a,
    "| n_KEGG =", ht_overall$n_b, "\n")

MIN_N_PER_GROUP <- 5

aq_species_both <- names(which(
  table(pcoa_scores$Species[pcoa_scores$Dataset == "Mine"]) >= MIN_N_PER_GROUP &
    table(pcoa_scores$Species[pcoa_scores$Dataset == "KEGG"])[
      names(table(pcoa_scores$Species[pcoa_scores$Dataset == "Mine"]))] >= MIN_N_PER_GROUP
))
aq_species_both <- aq_species_both[!is.na(aq_species_both)]

hotelling_results <- list()
hotelling_results[["Overall"]] <- data.frame(
  Species    = "Overall",
  T2         = ht_overall$T2,
  p_value    = ht_overall$p,
  n_Mine     = ht_overall$n_a,
  n_KEGG     = ht_overall$n_b,
  axes_used  = n_axes
)

if (length(aq_species_both) > 0) {
  cat("\n  Per-species centroid tests (min", MIN_N_PER_GROUP, "per group):\n")
  for (sp in aq_species_both) {
    n_mine_sp <- sum(pcoa_scores$Dataset == "Mine" &
                       !is.na(pcoa_scores$Species) &
                       pcoa_scores$Species == sp)
    n_kegg_sp <- sum(pcoa_scores$Dataset == "KEGG" &
                       !is.na(pcoa_scores$Species) &
                       pcoa_scores$Species == sp)
    n_axes_sp <- min(n_axes, floor((n_mine_sp + n_kegg_sp) / 3))
    n_axes_sp <- max(2, n_axes_sp)
    
    m <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "Mine" &
                                 !is.na(pcoa_scores$Species) &
                                 pcoa_scores$Species == sp,
                               paste0("V", 1:n_axes_sp)])
    k <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "KEGG" &
                                 !is.na(pcoa_scores$Species) &
                                 pcoa_scores$Species == sp,
                               paste0("V", 1:n_axes_sp)])
    res <- hotelling_perm(m, k)
    cat("    ", sp, ": T2 =", res$T2,
        "| p =", res$p,
        "| n_Mine =", res$n_a,
        "| n_KEGG =", res$n_b,
        "| axes =", n_axes_sp, "\n")
    hotelling_results[[sp]] <- data.frame(
      Species   = sp,
      T2        = res$T2,
      p_value   = res$p,
      n_Mine    = res$n_a,
      n_KEGG    = res$n_b,
      axes_used = n_axes_sp
    )
  }
} else {
  cat("\n  No species had >=", MIN_N_PER_GROUP,
      "samples in both Mine and KEGG aquifer groups.\n")
  cat("  Per-species centroid tests skipped.\n")
  cat("  The overall test (n_Mine=46, n_KEGG=23) remains valid.\n")
}

hotelling_df <- do.call(rbind, hotelling_results)
write.csv(hotelling_df, "hotelling_aquifer_mine_vs_kegg.csv", row.names = FALSE)
cat("  Saved hotelling_aquifer_mine_vs_kegg.csv\n")
cat("  Note: Hotelling T2 tests centroid separation only, robust to unequal\n")
cat("  within-group dispersions unlike PERMANOVA.\n")

# -- PCA -----------------------------------------------------------------------
cat("\nRunning aquifer-only PCA...\n")
pca_aq   <- prcomp(clr_aq_only, center = TRUE, scale. = FALSE)
var_aq   <- summary(pca_aq)$importance[2, 1:2] * 100
cat("PC1:", round(var_aq[1], 1), "%  |  PC2:", round(var_aq[2], 1), "%\n")

scores_aq        <- as.data.frame(pca_aq$x[, 1:2])
scores_aq$sample <- rownames(scores_aq)
scores_aq        <- left_join(scores_aq, meta_aq_only, by = "sample")

save_aq_pca <- function(color_by, palette, shape_by = "Dataset",
                        shape_pal = SHP_DATASET, filename) {
  plot_data <- scores_aq[!is.na(scores_aq[[color_by]]), ]
  ellipse_data <- plot_data %>%
    group_by(.data[[color_by]]) %>%
    filter(n() >= 3) %>%
    ungroup()
  p <- ggplot(plot_data,
              aes(x = PC1, y = PC2, color = .data[[color_by]])) +
    geom_point(aes(shape = .data[[shape_by]]),
               size = 3, alpha = 0.85) +
    stat_ellipse(data = ellipse_data,
                 aes(group = .data[[color_by]]),
                 type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = shape_pal) +
    labs(color    = color_by,
         shape    = shape_by,
         subtitle = "Aquifer only",
         x        = paste0("PC1 (", round(var_aq[1], 1), "%)"),
         y        = paste0("PC2 (", round(var_aq[2], 1), "%)")) +
    guides(color = guide_legend(override.aes = list(linetype = 0,
                                                    shape = 16, size = 3))) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right")
  legend  <- get_legend(p)
  p_clean <- p + theme(legend.position = "none")
  final   <- plot_grid(p_clean, legend, ncol = 2, rel_widths = c(0.80, 0.20))
  ggsave(filename, final, width = 10, height = 6, dpi = 300)
  cat("Saved", filename, "\n")
}

save_aq_pca("Dataset", PAL_DATASET, filename = "PCA_aquifer_only_dataset.pdf")
save_aq_pca("Source",  PAL_SOURCE,  filename = "PCA_aquifer_only_source.pdf")

SHP_SOURCE_3 <- c("pure" = 16, "co" = 15, "KEGG_isolate" = 17)

aq_species <- sort(unique(na.omit(scores_aq$Species)))
pal_aq_sp  <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(aq_species)),
  aq_species
)

plot_data_sp    <- scores_aq[!is.na(scores_aq$Species), ]
ellipse_data_sp <- plot_data_sp %>%
  group_by(Species) %>%
  filter(n() >= 3) %>%
  ungroup() %>%
  filter(!grepl("^Pseudomonas sp", Species))

p_sp <- ggplot(plot_data_sp,
               aes(x = PC1, y = PC2, color = Species)) +
  geom_point(aes(shape = Source), size = 3, alpha = 0.85) +
  stat_ellipse(data        = ellipse_data_sp,
               aes(group   = Species),
               type        = "t", level = 0.95,
               linetype    = "dashed", linewidth = 0.7,
               show.legend = FALSE) +
  scale_color_manual(values = pal_aq_sp) +
  scale_shape_manual(values = SHP_SOURCE_3) +
  labs(color    = "Species",
       shape    = "Source",
       subtitle = "Aquifer only",
       x        = paste0("PC1 (", round(var_aq[1], 1), "%)"),
       y        = paste0("PC2 (", round(var_aq[2], 1), "%)")) +
  guides(color = guide_legend(override.aes = list(linetype = 0,
                                                  shape = 16, size = 3))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

legend_sp  <- get_legend(p_sp)
p_sp_clean <- p_sp + theme(legend.position = "none")
final_sp   <- plot_grid(p_sp_clean, legend_sp,
                        ncol = 2, rel_widths = c(0.60, 0.40))
ggsave("PCA_aquifer_only_species.pdf", final_sp,
       width = 16, height = 7, dpi = 300)
cat("Saved PCA_aquifer_only_species.pdf\n")


# -- Heatmap -------------------------------------------------------------------

cat("\nBuilding aquifer-only heatmap...\n")

clr_aq_hm    <- clr_aq_only[, intersect(colnames(clr_aq_only), meta_ko_aligned$ko)]
path_mat_aq2 <- aggregate_by_pathway_kegg(clr_aq_hm, meta_ko_aligned)

feat_var_aq2 <- apply(path_mat_aq2, 2, var)
top30_aq2    <- names(sort(feat_var_aq2, decreasing = TRUE))[
  1:min(30, ncol(path_mat_aq2))]
plot_mat_aq2 <- t(path_mat_aq2[, top30_aq2])

sv2          <- apply(plot_mat_aq2, 2, var)
keep_aq2     <- intersect(names(sv2[sv2 > 0]), rownames(meta_aq_only))
plot_mat_aq2 <- plot_mat_aq2[, keep_aq2, drop = FALSE]
meta_aq2     <- meta_aq_only[keep_aq2, ]
cat("  Samples after variance filter:", ncol(plot_mat_aq2), "\n")

path_cats_aq2 <- sapply(top30_aq2, function(p) {
  cx <- meta_ko_aligned$Category[
    !is.na(meta_ko_aligned$Pathway) & meta_ko_aligned$Pathway == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_aq2[is.na(path_cats_aq2) | path_cats_aq2 == ""] <- "OTHERS"
row_major_aq2 <- cat_to_major[path_cats_aq2]
row_major_aq2[is.na(row_major_aq2)] <- "Stress Response"
row_split_aq2 <- factor(row_major_aq2, levels = names(PAL_MAJOR))

col_split_aq2 <- factor(meta_aq2$Dataset, levels = c("Mine", "KEGG"))

top_ann_aq2 <- HeatmapAnnotation(
  Dataset = meta_aq2$Dataset,
  Source  = meta_aq2$Source,
  col     = list(
    Dataset = safe_colors(meta_aq2$Dataset, PAL_DATASET),
    Source  = safe_colors(meta_aq2$Source,  PAL_SOURCE)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_aq2 <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_aq2$Species), "sp.",
           str_extract(meta_aq2$Species, "\\S+$")),
    rot = 90, just = "right",
    gp  = gpar(fontsize = 6, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_aq2 <- rowAnnotation(
  Group = row_split_aq2,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width = unit(3, "mm")
)

n_c2 <- ncol(plot_mat_aq2); n_r2 <- nrow(plot_mat_aq2)
c_w2 <- max(3, min(8,  120 / n_c2))
c_h2 <- max(4, min(10, 150 / n_r2))

ht_aq2 <- Heatmap(
  plot_mat_aq2,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann_aq2,
  bottom_annotation = bot_ann_aq2,
  left_annotation   = left_ann_aq2,
  row_split         = row_split_aq2,
  column_split      = col_split_aq2,
  cluster_rows             = TRUE,  cluster_columns          = TRUE,
  cluster_row_slices       = FALSE, cluster_column_slices    = FALSE,
  show_row_dend            = FALSE, show_column_dend         = TRUE,
  show_column_names        = FALSE, show_row_names           = TRUE,
  width                    = unit(n_c2 * c_w2, "mm"),
  height                   = unit(n_r2 * c_h2, "mm"),
  row_names_gp    = gpar(fontsize = max(5, min(9, c_h2 * 1.1)), fontface = "bold"),
  row_title_gp    = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  border          = TRUE,
  row_gap         = unit(2, "mm"),
  column_gap      = unit(3, "mm"),
  heatmap_legend_param = list(title = "CLR value", legend_height = unit(3, "cm"))
)

pdf_w2 <- (n_c2 * c_w2) / 25.4 + 5
pdf_h2 <- (n_r2 * c_h2) / 25.4 + 3.5
pdf("heatmap_aquifer_only.pdf", width = pdf_w2, height = pdf_h2)
draw(ht_aq2, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("  Saved heatmap_aquifer_only.pdf (",
    round(pdf_w2, 1), "x", round(pdf_h2, 1), "inches)\n")

