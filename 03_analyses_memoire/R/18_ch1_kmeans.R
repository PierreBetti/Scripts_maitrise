# ============================================================================
#  18_ch1_kmeans.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 18_ch1_kmeans.R\n------------------------------------------------------------------\n")

exiger("18_ch1_kmeans.R", "16_ch1_habitat.R", c("combined_clr", "meta_combined", "meta_ko_aligned", "d_combined"))

set.seed(SEED)
cat("\nJeu utilise pour le k-means :", nrow(meta_combined), "genomes\n")
print(table(meta_combined$Dataset, meta_combined$Habitat))

# ==============================================================================
# K-MEANS HEATMAP
# ==============================================================================
cat("\nBuilding k-means heatmap (aquifer + soil/rhizosphere)...\n")

aq_soil_samples <- meta_combined$sample[
  meta_combined$Habitat %in% c("aquifer", "soil/rhizosphere")]
clr_aq_soil  <- combined_clr[aq_soil_samples, ]
meta_aq_soil <- meta_combined[aq_soil_samples, ]

path_mat_aq <- aggregate_by_pathway_kegg(
  clr_aq_soil[, intersect(colnames(clr_aq_soil), meta_ko_aligned$ko)],
  meta_ko_aligned
)

feat_var_aq <- apply(path_mat_aq, 2, var)
top30_aq    <- names(sort(feat_var_aq, decreasing = TRUE))[
  1:min(30, ncol(path_mat_aq))]
plot_mat_aq <- t(path_mat_aq[, top30_aq])

sv      <- apply(plot_mat_aq, 2, var)
keep_aq <- intersect(names(sv[sv > 0]), rownames(meta_aq_soil))
plot_mat_aq  <- plot_mat_aq[, keep_aq]
meta_aq_soil <- meta_aq_soil[keep_aq, ]

set.seed(42)
max_k_col  <- min(10, ncol(plot_mat_aq) - 1)
wss_col    <- sapply(1:max_k_col, function(k)
  kmeans(t(plot_mat_aq), centers = k, nstart = 25, iter.max = 100)$tot.withinss)
k_col      <- max(2, min(which.min(diff(wss_col)) + 1, 6))
cat("Optimal k for columns:", k_col, "\n")

max_k_row  <- min(10, nrow(plot_mat_aq) - 1)
wss_row    <- sapply(1:max_k_row, function(k)
  kmeans(plot_mat_aq, centers = k, nstart = 25, iter.max = 100)$tot.withinss)
k_row      <- max(2, min(which.min(diff(wss_row)) + 1, 6))
cat("Optimal k for rows:   ", k_row, "\n")

km_col         <- kmeans(t(plot_mat_aq), centers = k_col, nstart = 25, iter.max = 100)
km_row         <- kmeans(plot_mat_aq,    centers = k_row, nstart = 25, iter.max = 100)
col_km_cluster <- factor(paste0("C", km_col$cluster))
row_km_cluster <- factor(paste0("P", km_row$cluster))

pal_col_clust <- setNames(
  colorRampPalette(brewer.pal(8, "Dark2"))(k_col),
  paste0("C", seq_len(k_col))
)

path_cats_aq <- sapply(top30_aq, function(p) {
  cx <- meta_ko_aligned$Category[!is.na(meta_ko_aligned$Pathway) &
                                   meta_ko_aligned$Pathway == p]
  if (length(cx) == 0) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_aq[is.na(path_cats_aq) | path_cats_aq == ""] <- "OTHERS"
row_major_aq <- cat_to_major[path_cats_aq]
row_major_aq[is.na(row_major_aq)] <- "Stress Response"
row_split_aq <- factor(row_major_aq, levels = names(PAL_MAJOR))

top_ann_aq <- HeatmapAnnotation(
  Habitat = meta_aq_soil$Habitat,
  Dataset = meta_aq_soil$Dataset,
  col     = list(
    Habitat = safe_colors(meta_aq_soil$Habitat, PAL_HABITAT),
    Dataset = safe_colors(meta_aq_soil$Dataset, PAL_DATASET)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_aq <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_aq_soil$Species), "Pseudomonas sp.",
           meta_aq_soil$Species),
    rot = 90, just = "right",
    gp  = gpar(fontsize = 6, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_aq <- rowAnnotation(
  Group = row_split_aq,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(6, "mm")
)

n_c_aq <- ncol(plot_mat_aq); n_r_aq <- nrow(plot_mat_aq)
c_w_aq <- max(3, min(8,  120 / n_c_aq))
c_h_aq <- max(4, min(10, 150 / n_r_aq))

ht_aq <- Heatmap(
  plot_mat_aq,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann_aq,
  bottom_annotation = bot_ann_aq,
  left_annotation   = left_ann_aq,
  row_split         = row_split_aq,
  column_split      = col_km_cluster,
  cluster_rows             = TRUE,
  cluster_columns          = TRUE,
  cluster_row_slices       = FALSE,
  cluster_column_slices    = FALSE,
  show_row_dend            = FALSE,
  show_column_dend         = TRUE,
  show_column_names        = FALSE,
  show_row_names           = TRUE,
  width                    = unit(n_c_aq * c_w_aq, "mm"),
  height                   = unit(n_r_aq * c_h_aq, "mm"),
  row_names_gp             = gpar(fontsize = max(5, min(9, c_h_aq * 1.1)),
                                  fontface = "bold"),
  row_title_gp             = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp          = gpar(fontsize = 9,  fontface = "bold"),
  border                   = TRUE,
  row_gap                  = unit(2, "mm"),
  column_gap               = unit(2, "mm"),
  heatmap_legend_param     = list(title         = "CLR value",
                                  legend_height  = unit(3, "cm"))
)

pdf_w_aq <- (n_c_aq * c_w_aq) / 25.4 + 5
pdf_h_aq <- (n_r_aq * c_h_aq) / 25.4 + 3.5
pdf("heatmap_kegg_kmeans.pdf", width = pdf_w_aq, height = pdf_h_aq)
draw(ht_aq, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("Saved heatmap_kegg_kmeans.pdf (",
    round(pdf_w_aq, 1), "x", round(pdf_h_aq, 1), "inches)\n")

write.csv(
  data.frame(sample         = keep_aq,
             Habitat        = meta_aq_soil$Habitat,
             Dataset        = meta_aq_soil$Dataset,
             Species        = meta_aq_soil$Species,
             column_cluster = as.character(col_km_cluster),
             row.names      = NULL),
  "kmeans_column_clusters.csv", row.names = FALSE
)
cat("Saved kmeans_column_clusters.csv\n")

# -- PERMANOVA -----------------------------------------------------------------
cat("\n-- PERMANOVA: K-means cluster effect --\n")

meta_km <- meta_aq_soil[keep_aq, ]
meta_km$KM_cluster <- as.character(col_km_cluster)

d_mat_full <- as.matrix(d_combined)
d_km       <- as.dist(d_mat_full[keep_aq, keep_aq])

bd_km <- betadisper(d_km, meta_km$KM_cluster)
pt_km <- permutest(bd_km, permutations = 999)
cat("  Betadisper [K-means cluster]: p =",
    round(pt_km$tab$`Pr(>F)`[1], 4),
    ifelse(pt_km$tab$`Pr(>F)`[1] > 0.05, "(met)", "(VIOLATED)"), "\n")

perm_km <- adonis2(d_km ~ KM_cluster,
                   data         = meta_km,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(perm_km)
write.csv(as.data.frame(perm_km), "permanova_kmeans_clusters.csv")
cat("Saved permanova_kmeans_clusters.csv\n")

perm_km_hab <- adonis2(d_km ~ Habitat + KM_cluster,
                       data         = meta_km,
                       permutations = 999,
                       by           = "margin",
                       na.action    = na.omit)
print(perm_km_hab)
write.csv(as.data.frame(perm_km_hab), "permanova_kmeans_habitat_controlled.csv")
cat("Saved permanova_kmeans_habitat_controlled.csv\n")


# ==============================================================================
# SIMPER on k-means clusters
# ==============================================================================
cat("\n=== SIMPER on k-means clusters ===\n")

simper_km_mat <- path_mat_aq[keep_aq, ]
simper_km_grp <- col_km_cluster

cat("Matrix dimensions:", nrow(simper_km_mat), "samples x",
    ncol(simper_km_mat), "pathways\n")
cat("Cluster distribution:\n")
print(table(simper_km_grp))
cat("Habitat x Cluster cross-table:\n")
print(table(meta_aq_soil$Habitat, simper_km_grp))

# -- SIMPER --------------------------------------------------------------------
sim_km <- simper(simper_km_mat, simper_km_grp, permutations = 999)
sm_km  <- summary(sim_km)

for (comp in names(sm_km)) {
  df             <- as.data.frame(sm_km[[comp]])
  df$pathway     <- rownames(df)
  df$comparison  <- comp
  df$significant <- ifelse(!is.na(df$p) & df$p < 0.05, "YES", "no")
  
  grp_names    <- strsplit(comp, "_")[[1]]
  df$direction <- ifelse(df$ava > df$avb,
                         paste0("higher in ", grp_names[1]),
                         paste0("higher in ", grp_names[2]))
  
  df <- df[order(df$average, decreasing = TRUE), ]
  
  cat("\n-- Comparison:", comp, "--\n")
  cat("Top 20 contributing pathways:\n")
  print(df[1:min(20, nrow(df)),
           c("pathway", "average", "ava", "avb", "cumsum", "p",
             "significant", "direction")])
  
  fname <- paste0("simper_kmeans_", gsub("[^A-Za-z0-9]", "_", comp), ".csv")
  write.csv(df, fname, row.names = FALSE)
  cat("Saved:", fname, "\n")
  
}


# ==============================================================================
# K-MEANS PCA
# ==============================================================================
scores_km            <- scores_df %>% filter(sample %in% keep_aq)
scores_km$KM_cluster <- col_km_cluster[match(scores_km$sample, keep_aq)]

p_km <- ggplot(scores_km, aes(x = PC1, y = PC2)) +
  geom_point(aes(fill = Habitat, shape = Dataset),
             size = 3, alpha = 0.9, stroke = 1, color = "black") +
  stat_ellipse(aes(color = KM_cluster, group = KM_cluster),
               type = "t", level = 0.95,
               linetype = "dashed", linewidth = 0.9) +
  scale_fill_manual(values  = PAL_HABITAT) +
  scale_color_manual(values = pal_col_clust) +
  scale_shape_manual(values = SHP_DATASET_FILL) +
  labs(color = "K-means cluster",
       fill  = "Habitat",
       shape = "Dataset",
       x     = paste0("PC1 (", round(var_kegg[1], 1), "%)"),
       y     = paste0("PC2 (", round(var_kegg[2], 1), "%)")) +
  guides(
    fill  = guide_legend(override.aes = list(shape = 21, color = "black")),
    shape = guide_legend(override.aes = list(fill  = "grey60"))
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

legend_km  <- get_legend(p_km)
p_km_clean <- p_km + theme(legend.position = "none")
final_km   <- plot_grid(p_km_clean, legend_km, ncol = 2,
                        rel_widths = c(0.82, 0.18))
ggsave("PCA_kegg_kmeans.pdf", final_km, width = 10, height = 6, dpi = 300)
cat("Saved PCA_kegg_kmeans.pdf\n")

