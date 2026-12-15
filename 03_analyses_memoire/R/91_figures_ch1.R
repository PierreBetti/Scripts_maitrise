# ==============================================================================
#  91_figures_ch1.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 91_figures_ch1.R\n------------------------------------------------------------------\n")

exiger("91_figures_ch1.R", "master.R (run complet)",
       c("combined_clr", "meta_combined", "meta_aq_only", "clr_aq_only",
         "plot_mat_aq2", "meta_aq2", "row_split_aq2", "body_col",
         "PAL_HABITAT", "PAL_DATASET", "PAL_MAJOR"))

set.seed(SEED)

# -- Étiquettes ----------------------------------------------------------------
LBL_HABITAT <- c(aquifer = "aquifer", `soil/rhizosphere` = "soil / rhizosphere")
LBL_ORIGINE <- c(Mine = "this study", KEGG = "reference")
TIT_HABITAT <- "Habitat"
TIT_ORIGINE <- "Origin"
TIT_CLR     <- "CLR value"

FORMES <- c(Mine = 21, KEGG = 17)


# ==============================================================================
#  FIGURE : PCA à deux panneaux
# ==============================================================================

cat("\n-- Figure 1.6 --\n")

# -- Panneau A ----------------------------------------------------------------
pcaA <- prcomp(combined_clr, center = TRUE, scale. = FALSE)
varA <- summary(pcaA)$importance[2, 1:2] * 100
dfA  <- data.frame(PC1 = pcaA$x[, 1], PC2 = pcaA$x[, 2],
                   Habitat = meta_combined[rownames(pcaA$x), "Habitat"],
                   Dataset = meta_combined[rownames(pcaA$x), "Dataset"],
                   stringsAsFactors = FALSE)

cat("A :", nrow(dfA), "genomes |",
    paste(names(table(dfA$Dataset)), table(dfA$Dataset), collapse = "  "), "\n")

pA <- ggplot(mapping = aes(PC1, PC2)) +
  geom_point(data = subset(dfA, Dataset == "KEGG"),
             aes(color = Habitat, shape = Dataset),
             size = 2.1, alpha = 0.55, stroke = 0.4) +
  stat_ellipse(data = dfA, aes(group = Habitat, color = Habitat),
               linetype = "dashed", linewidth = 0.45, show.legend = FALSE) +
  geom_point(data = subset(dfA, Dataset == "Mine"),
             aes(fill = Habitat, shape = Dataset),
             size = 3.1, color = "grey15", stroke = 0.7) +
  scale_color_manual(values = PAL_HABITAT, labels = LBL_HABITAT,
                     name = TIT_HABITAT) +
  scale_fill_manual(values = PAL_HABITAT, guide = "none") +
  scale_shape_manual(values = FORMES, labels = LBL_ORIGINE,
                     name = TIT_ORIGINE) +
  guides(color = guide_legend(order = 1,
                              override.aes = list(shape = 16, alpha = 1)),
         shape = guide_legend(order = 2,
                              override.aes = list(color = "grey15",
                                                  fill = "grey60"))) +
  labs(x = paste0("PC1 (", round(varA[1], 1), " %)"),
       y = paste0("PC2 (", round(varA[2], 1), " %)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.key.size  = unit(4, "mm"))

# -- Panneau B ----------------------------------------------------------------
pcaB <- prcomp(clr_aq_only, center = TRUE, scale. = FALSE)
varB <- summary(pcaB)$importance[2, 1:2] * 100
dfB  <- data.frame(PC1 = pcaB$x[, 1], PC2 = pcaB$x[, 2],
                   Dataset = meta_aq_only[rownames(pcaB$x), "Dataset"],
                   stringsAsFactors = FALSE)

cat("B :", nrow(dfB), "genomes |",
    paste(names(table(dfB$Dataset)), table(dfB$Dataset), collapse = "  "), "\n")

pB <- ggplot(mapping = aes(PC1, PC2)) +
  geom_point(data = subset(dfB, Dataset == "KEGG"),
             aes(color = Dataset, shape = Dataset),
             size = 2.4, alpha = 0.75, stroke = 0.4) +
  stat_ellipse(data = dfB, aes(group = Dataset, color = Dataset),
               linetype = "dashed", linewidth = 0.45, show.legend = FALSE) +
  geom_point(data = subset(dfB, Dataset == "Mine"),
             aes(fill = Dataset, shape = Dataset),
             size = 3.2, color = "grey15", stroke = 0.7) +
  scale_color_manual(values = PAL_DATASET, labels = LBL_ORIGINE,
                     name = TIT_ORIGINE) +
  scale_fill_manual(values = PAL_DATASET, guide = "none") +
  scale_shape_manual(values = FORMES, labels = LBL_ORIGINE,
                     name = TIT_ORIGINE) +
  guides(color = guide_legend(override.aes =
                                list(shape = c(17, 21), fill = PAL_DATASET[c("KEGG", "Mine")],
                                     color = c(PAL_DATASET[["KEGG"]], "grey15")))) +
  labs(x = paste0("PC1 (", round(varB[1], 1), " %)"),
       y = paste0("PC2 (", round(varB[2], 1), " %)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.key.size  = unit(4, "mm"))

# -- Points superposés ---------------------------------------------------------
verifier_recouvrement <- function(df, nom) {
  m <- df[df$Dataset == "Mine", c("PC1", "PC2")]
  if (nrow(m) < 2) return(invisible(NULL))
  seuil <- 0.015 * max(diff(range(df$PC1)), diff(range(df$PC2)))
  dd <- as.matrix(dist(m)); diag(dd) <- Inf
  cat(nom, " : ", nrow(m), " genomes de cette etude, ",
      sum(apply(dd, 1, min) < seuil), " a moins de ", round(seuil, 2),
      " unite d'un voisin\n", sep = "")
  paires <- which(dd < seuil, arr.ind = TRUE)
  paires <- paires[paires[, 1] < paires[, 2], , drop = FALSE]
  for (k in seq_len(nrow(paires)))
    cat("    superposes : ", rownames(m)[paires[k, 1]], " / ",
        rownames(m)[paires[k, 2]], "\n", sep = "")
}
verifier_recouvrement(dfA, "Panneau A")
verifier_recouvrement(dfB, "Panneau B")

fig16 <- cowplot::plot_grid(pA, pB, ncol = 1, labels = c("(A)", "(B)"),
                            label_size = 11, label_fontface = "bold",
                            align = "v", axis = "lr")

ggsave("Figure_1-4_PCA_pseudomonas_purs.pdf", fig16,
       width = 7.2, height = 8.6)
cat("Ecrit Figure_1-4_PCA_pseudomonas_purs.pdf\n")


# ==============================================================================
#  FIGURE : heatmap du sous-ensemble aquifère
# ==============================================================================

cat("\n-- Figure 1.7 --\n")
cat(nrow(plot_mat_aq2), "voies x", ncol(plot_mat_aq2), "genomes\n")

split_col <- factor(LBL_ORIGINE[meta_aq2$Dataset],
                    levels = LBL_ORIGINE[c("Mine", "KEGG")])

top_ann <- HeatmapAnnotation(
  Dataset = meta_aq2$Dataset,
  col     = list(Dataset = safe_colors(meta_aq2$Dataset, PAL_DATASET)),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  annotation_legend_param = list(
    Dataset = list(title  = TIT_ORIGINE,
                   at     = c("Mine", "KEGG"),
                   labels = LBL_ORIGINE[c("Mine", "KEGG")]))
)

bot_ann <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_aq2$Species), "sp.",
           str_extract(meta_aq2$Species, "\\S+$")),
    rot = 90, just = "right", gp = gpar(fontsize = 6, fontface = "italic")),
  show_annotation_name = FALSE
)

left_ann <- rowAnnotation(
  Group = row_split_aq2,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width = unit(3, "mm")
)

n_c <- ncol(plot_mat_aq2); n_r <- nrow(plot_mat_aq2)
c_w <- max(3, min(8,  120 / n_c))
c_h <- max(4, min(10, 150 / n_r))

ht <- Heatmap(
  plot_mat_aq2,
  name              = TIT_CLR,
  col               = body_col,
  top_annotation    = top_ann,
  bottom_annotation = bot_ann,
  left_annotation   = left_ann,
  row_split         = row_split_aq2,
  column_split      = split_col,
  row_title         = NULL,
  cluster_rows          = TRUE,  cluster_columns       = TRUE,
  cluster_row_slices    = FALSE, cluster_column_slices = FALSE,
  show_row_dend         = FALSE, show_column_dend      = TRUE,
  show_column_names     = FALSE, show_row_names        = TRUE,
  width  = unit(n_c * c_w, "mm"),
  height = unit(n_r * c_h, "mm"),
  row_names_gp    = gpar(fontsize = max(5, min(9, c_h * 1.1))),
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  border     = TRUE,
  row_gap    = unit(2, "mm"),
  column_gap = unit(3, "mm"),
  heatmap_legend_param = list(title = TIT_CLR, legend_height = unit(3, "cm"))
)

larg <- (n_c * c_w) / 25.4 + 5.5
haut <- (n_r * c_h) / 25.4 + 3.5

pdf("Figure_1-5_heatmap_aquifere.pdf", width = larg, height = haut)
draw(ht, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

cat("Ecrit Figure_1-5_heatmap_aquifere.pdf (",
    round(larg, 1), "x", round(haut, 1), "pouces )\n")

cat("\n91_figures_ch1 : termine.\n")