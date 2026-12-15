# ============================================================================
#  14_ch1_kegg.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 14_ch1_kegg.R\n------------------------------------------------------------------\n")

exiger("14_ch1_kegg.R", "01_data.R", c("meta_df", "count_mat", "meta_ko", "mat"))

exiger_fichiers(c("Taxonomy_Pseudomonas.xlsx",
                  "KEGG_pseudomonas_KO_matrix.xlsx",
                  "KEGG_pseudomonas_metadata.xlsx"), "14_ch1_kegg.R")

# ==============================================================================
# KEGG ANALYSIS
# ==============================================================================
cat("\n=== Starting KEGG comparison analysis ===\n")

# -- Load Pseudomonas data ------------------------------------------------------
taxo        <- read_excel(chemin_donnees("Taxonomy_Pseudomonas.xlsx"))
raw_mat_full <- read_excel(chemin_donnees("KO_matrix_full.xlsx"))
raw_sample_cols <- setdiff(names(raw_mat_full), meta_cols)

parse_sample_meta_kegg <- function(s) {
  parts   <- str_split(s, "_")[[1]]
  barcode <- parts[4]; version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  source  <- ifelse(is_co, "co", "pure")
  data.frame(sample  = s,
             Genus   = parts[1],
             Aquifer = parts[2],
             Season  = parts[3],
             Source  = source,
             stringsAsFactors = FALSE)
}

meta_yours        <- bind_rows(lapply(sample_cols, parse_sample_meta_kegg))
rownames(meta_yours) <- meta_yours$sample
ps_samples           <- meta_yours$sample[meta_yours$Genus == "Pseudomonas"]
meta_yours           <- meta_yours[ps_samples, ]
cat("Your Pseudomonas samples (pure + co):", nrow(meta_yours),
    "(pure:", sum(meta_yours$Source == "pure"),
    "| co:", sum(meta_yours$Source == "co"), ")\n")

get_raw_col <- function(renamed, raw_cols) {
  parts     <- str_split(renamed, "_")[[1]]
  barcode   <- parts[4]; version <- parts[5]
  candidate <- if (grepl("\\.assembly", barcode)) {
    paste0(sub("\\.assembly$", "", barcode), "_", version)
  } else { paste0(barcode, "_", version) }
  if (candidate %in% raw_cols) return(candidate) else return(NA)
}

raw_map    <- sapply(ps_samples, get_raw_col, raw_cols = raw_sample_cols)
matched    <- !is.na(raw_map)
ps_samples <- ps_samples[matched]
meta_yours <- meta_yours[matched, ]
raw_map    <- raw_map[matched]

your_raw           <- t(as.matrix(raw_mat_full[, raw_map]))
rownames(your_raw) <- ps_samples
colnames(your_raw) <- raw_mat_full$ko

meta_yours$barcode <- sub(".*(barcode[0-9]+(\\.[0-9]+|\\.assembly)?).*",
                          "\\1", meta_yours$sample)
taxo_clean <- taxo %>%
  select(SampleID, Species) %>%
  filter(SampleID %in% meta_yours$barcode)
meta_yours <- meta_yours %>%
  left_join(taxo_clean, by = c("barcode" = "SampleID"))
meta_yours <- meta_yours %>%
  mutate(
    Species = str_extract(Species, "^\\S+\\s+\\S+"),
    Species = ifelse(is.na(Species), "Pseudomonas sp.", Species)
  )

cat("Species in your data:\n")
print(sort(table(meta_yours$Species), decreasing = TRUE))

# -- Load KEGG data -------------------------------------------------------------
kegg_mat  <- read_excel(chemin_donnees("KEGG_pseudomonas_KO_matrix.xlsx"))
kegg_meta <- read_excel(chemin_donnees("KEGG_pseudomonas_metadata.xlsx"))

kegg_raw           <- t(as.matrix(kegg_mat[, -1]))
colnames(kegg_raw) <- kegg_mat$ko
rownames(kegg_raw) <- names(kegg_mat)[-1]

cat("\nKEGG Pseudomonas samples:", nrow(kegg_raw), "\n")
cat("Habitat distribution:\n")
print(table(kegg_meta$Habitat))

# -- Align KO columns -----------------------------------------------------------
shared_kos <- intersect(colnames(your_raw), colnames(kegg_raw))
cat("\nKOs in your data:  ", ncol(your_raw))
cat("\nKOs in KEGG data:  ", ncol(kegg_raw))
cat("\nShared KOs:        ", length(shared_kos), "\n")
your_raw <- your_raw[, shared_kos]
kegg_raw <- kegg_raw[, shared_kos]

# -- Unified metadata -----------------------------------------------------------
meta_yours_unified <- meta_yours %>%
  mutate(Dataset = "Mine", Habitat = "aquifer") %>%
  select(sample, Dataset, Habitat, Season, Aquifer, Species, Source)

meta_kegg_unified <- kegg_meta %>%
  mutate(
    Dataset = "KEGG",
    Aquifer = NA_character_,
    Season  = NA_character_,
    Source  = "KEGG_isolate",
    Species = str_extract(organism, "^\\S+\\s+\\S+"),
    Species = ifelse(is.na(Species), "Pseudomonas sp.", Species),
    Habitat = ifelse(Habitat == "water/aquifer", "aquifer", Habitat)
  ) %>%
  select(sample, Dataset, Habitat, Season, Aquifer, Species, Source)

meta_combined        <- bind_rows(meta_yours_unified, meta_kegg_unified)
rownames(meta_combined) <- meta_combined$sample

# -- Pseudomonas sensu stricto -------------------------------------------------
excluded_genera <- c("Halopseudomonas", "Ectopseudomonas", "Thiopseudomonas",
                     "Metapseudomonas", "Rhodopseudomonas")

kegg_to_remove <- meta_combined$sample[
  meta_combined$Dataset == "KEGG" &
    stringr::str_extract(meta_combined$Species, "^\\S+") %in% excluded_genera
]

cat("\nRemoving", length(kegg_to_remove),
    "KEGG samples from reclassified genera:\n")
print(table(stringr::str_extract(
  meta_combined$Species[meta_combined$sample %in% kegg_to_remove], "^\\S+")))

meta_combined <- meta_combined[!meta_combined$sample %in% kegg_to_remove, ]
rownames(meta_combined) <- meta_combined$sample
kegg_raw      <- kegg_raw[!rownames(kegg_raw) %in% kegg_to_remove, ]

cat("\nCombined dataset overview (after filtering):\n")
print(table(meta_combined$Dataset, meta_combined$Habitat))
cat("Total samples remaining:", nrow(meta_combined), "\n")

# -- CLR normalisation ---------------------------------------------------------
combined_raw <- rbind(your_raw, kegg_raw)

clr_transform <- function(mat) {
  mat <- mat + 1
  t(apply(mat, 1, function(x) log(x / exp(mean(log(x))))))
}

combined_clr <- clr_transform(combined_raw)
cat("\nCLR applied:", nrow(combined_clr), "samples x",
    ncol(combined_clr), "KOs\n")


# ==============================================================================
# PERMANOVA
# ==============================================================================

d <- dist(combined_clr, method = "euclidean")

d_combined <- d

test_bd <- function(grouping, label) {
  valid <- !is.na(grouping) & grouping != ""
  if (sum(valid) < 4 || length(unique(grouping[valid])) < 2)
    return(invisible(NULL))
  d_mat <- as.matrix(d)
  d_sub <- as.dist(d_mat[valid, valid])
  bd    <- betadisper(d_sub, grouping[valid])
  pt    <- permutest(bd, permutations = 999)
  pv    <- pt$tab$`Pr(>F)`[1]
  cat("  Betadisper [", label, "]: p =", round(pv, 4),
      ifelse(pv > 0.05, "(met)", "(VIOLATED)"), "\n")
}

test_bd(meta_combined$Species, "Species")
test_bd(meta_combined$Habitat, "Habitat")

perm_result <- adonis2(d ~ Species + Habitat,
                       data         = meta_combined,
                       permutations = 999,
                       by           = "margin",
                       na.action    = na.omit)
print(perm_result)
write.csv(as.data.frame(perm_result), "permanova_kegg_comparison.csv")
cat("Saved permanova_kegg_comparison.csv\n")

cat("\n-- Within-species PERMANOVA (Mine vs KEGG) --\n")
shared_species <- intersect(
  unique(na.omit(meta_combined$Species[meta_combined$Dataset == "Mine"])),
  unique(na.omit(meta_combined$Species[meta_combined$Dataset == "KEGG"]))
)
cat("Species present in both datasets:",
    paste(shared_species, collapse = ", "), "\n")

within_sp_results <- list()
for (sp in shared_species) {
  sp_samples <- meta_combined$sample[!is.na(meta_combined$Species) &
                                       meta_combined$Species == sp]
  if (length(sp_samples) < 4) next
  sp_meta <- meta_combined[sp_samples, ]
  sp_clr  <- combined_clr[sp_samples, ]
  d_sp    <- dist(sp_clr, method = "euclidean")
  res     <- adonis2(d_sp ~ Dataset, data = sp_meta,
                     permutations = 999, by = "margin")
  cat("\n  Species:", sp, "(n =", length(sp_samples), ")\n")
  print(res)
  within_sp_results[[sp]] <- as.data.frame(res) %>% mutate(Species = sp)
}
if (length(within_sp_results) > 0) {
  write.csv(bind_rows(within_sp_results), "permanova_within_species.csv")
  cat("Saved permanova_within_species.csv\n")
}


# ==============================================================================
# KEGG PCA PLOTS
# ==============================================================================
cat("\nRunning KEGG PCA...\n")
pca_kegg <- prcomp(combined_clr, center = TRUE, scale. = FALSE)
var_kegg <- summary(pca_kegg)$importance[2, 1:2] * 100
cat("PC1:", round(var_kegg[1], 1), "%  |  PC2:", round(var_kegg[2], 1), "%\n")

scores_df        <- as.data.frame(pca_kegg$x[, 1:2])
scores_df$sample <- rownames(scores_df)
scores_df        <- left_join(scores_df, meta_combined, by = "sample")

# -- Helper: KEGG PCA plot -----------------------------------------------------
save_kegg_pca <- function(color_by, palette, filename) {
  p <- ggplot(scores_df,
              aes(x = PC1, y = PC2, color = .data[[color_by]])) +
    geom_point(aes(shape = Dataset), size = 3, alpha = 0.85) +
    stat_ellipse(aes(group = .data[[color_by]]),
                 type = "norm", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = SHP_DATASET) +
    labs(color = color_by,
         shape = "Dataset",
         x     = paste0("PC1 (", round(var_kegg[1], 1), "%)"),
         y     = paste0("PC2 (", round(var_kegg[2], 1), "%)")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right")
  legend  <- get_legend(p)
  p_clean <- p + theme(legend.position = "none")
  final   <- plot_grid(p_clean, legend, ncol = 2, rel_widths = c(0.82, 0.18))
  ggsave(filename, final, width = 10, height = 6, dpi = 300)
  cat("Saved", filename, "\n")
}

save_kegg_pca("Habitat", PAL_HABITAT, "PCA_kegg_habitat.pdf")
save_kegg_pca("Dataset", PAL_DATASET, "PCA_kegg_dataset.pdf")
save_kegg_pca("Source",  PAL_SOURCE,  "PCA_kegg_source.pdf")


# ==============================================================================
# KEGG PATHWAY HEATMAP
# ==============================================================================
cat("\nBuilding KEGG pathway heatmap...\n")

meta_ko_full <- mat[, meta_cols]
meta_ko_full$Pathway <- sub("\\s*-->.*$", "", meta_ko_full$Pathway)
meta_ko_full$Pathway <- sub("\\s*=>.*$",  "", meta_ko_full$Pathway)
meta_ko_full$Pathway <- trimws(meta_ko_full$Pathway)

aggregate_by_pathway_kegg <- function(clr_mat, meta_ko) {
  groups  <- meta_ko$Pathway
  keep    <- !is.na(groups) & groups != ""
  sub_mat <- clr_mat[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g)
    rowSums(sub_mat[, groups == g, drop = FALSE]))
}

shared_with_meta <- intersect(colnames(combined_clr), meta_ko_full$ko)
clr_for_heatmap  <- combined_clr[, shared_with_meta]
meta_ko_aligned  <- meta_ko_full[meta_ko_full$ko %in% shared_with_meta, ]

path_mat_kegg <- aggregate_by_pathway_kegg(clr_for_heatmap, meta_ko_aligned)
feat_var      <- apply(path_mat_kegg, 2, var)
top30_path    <- names(sort(feat_var, decreasing = TRUE))[1:min(30, ncol(path_mat_kegg))]
plot_mat_kegg <- t(path_mat_kegg[, top30_path])

path_cats <- sapply(top30_path, function(p) {
  cx <- meta_ko_aligned$Category[!is.na(meta_ko_aligned$Pathway) &
                                   meta_ko_aligned$Pathway == p]
  if (length(cx) == 0) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats[is.na(path_cats) | path_cats == ""] <- "OTHERS"
row_major_k  <- cat_to_major[path_cats]
row_major_k[is.na(row_major_k)] <- "Stress Response"
row_split_k  <- factor(row_major_k, levels = names(PAL_MAJOR))

sample_var   <- apply(plot_mat_kegg, 2, var)
keep_samples <- intersect(names(sample_var[sample_var > 0]),
                          rownames(meta_combined))
plot_mat_kegg <- plot_mat_kegg[, keep_samples]
meta_ht       <- meta_combined[keep_samples, ]

col_split_k <- factor(meta_ht$Habitat,
                      levels = names(PAL_HABITAT))  

top_ann_k <- HeatmapAnnotation(
  Source  = meta_ht$Source,
  Dataset = meta_ht$Dataset,
  col     = list(
    Source  = safe_colors(meta_ht$Source,  PAL_SOURCE),
    Dataset = safe_colors(meta_ht$Dataset, PAL_DATASET)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_k <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_ht$Species), "sp.",
           str_extract(meta_ht$Species, "\\S+$")),
    rot  = 90, just = "right",
    gp   = gpar(fontsize = 6, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_k <- rowAnnotation(
  Group = row_split_k,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

n_cols_k <- ncol(plot_mat_kegg); n_rows_k <- nrow(plot_mat_kegg)
cell_w_k <- max(3, min(8,  120 / n_cols_k))
cell_h_k <- max(4, min(10, 150 / n_rows_k))
row_fs_k <- max(5, min(9, cell_h_k * 1.1))

ht_k <- Heatmap(
  plot_mat_kegg,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann_k,
  bottom_annotation = bot_ann_k,
  left_annotation   = left_ann_k,
  row_split         = row_split_k,
  column_split      = col_split_k,
  cluster_rows             = TRUE,
  cluster_columns          = TRUE,
  cluster_row_slices       = FALSE,
  cluster_column_slices    = FALSE,
  show_row_dend            = FALSE,
  show_column_dend         = FALSE,
  show_column_names        = FALSE,
  show_row_names           = TRUE,
  width                    = unit(n_cols_k * cell_w_k, "mm"),
  height                   = unit(n_rows_k * cell_h_k, "mm"),
  row_names_gp             = gpar(fontsize = row_fs_k, fontface = "bold"),
  row_title_gp             = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp          = gpar(fontsize = 10, fontface = "bold"),
  border                   = TRUE,
  row_gap                  = unit(2, "mm"),
  column_gap               = unit(2, "mm"),
  heatmap_legend_param     = list(title         = "CLR value",
                                  legend_height  = unit(3, "cm"))
)

pdf_w_k <- (n_cols_k * cell_w_k) / 25.4 + 5
pdf_h_k <- (n_rows_k * cell_h_k) / 25.4 + 3.5
pdf("heatmap_kegg_pathway.pdf", width = pdf_w_k, height = pdf_h_k)
draw(ht_k, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("Saved heatmap_kegg_pathway.pdf (",
    round(pdf_w_k, 1), "x", round(pdf_h_k, 1), "inches)\n")


# ==============================================================================
#  EFFECTIFS
# ==============================================================================

cat("\n-- Effectifs du jeu combine --\n")

note_effectif("kegg_telecharges", nrow(kegg_meta),
              "genomes Pseudomonas rapatries de KEGG")
note_effectif("kegg_exclus_reclassifies", length(kegg_to_remove),
              "genres reclassifies retires (Halo-, Ecto-, Thio-, Meta-, Rhodo-)")
note_effectif("kegg_apres_filtres",
              sum(meta_combined$Dataset == "KEGG"),
              "genomes KEGG retenus apres filtres")
note_effectif("mine_dans_jeu_combine",
              sum(meta_combined$Dataset == "Mine"),
              "genomes Pseudomonas de cette etude")
note_effectif("jeu_combine_total", nrow(meta_combined),
              "total du jeu combine")
note_effectif("sous_ensemble_aquifere",
              sum(meta_combined$Habitat == "aquifer"),
              "genomes d'aquifere")
note_effectif("kegg_sol_rhizosphere",
              sum(meta_combined$Dataset == "KEGG" &
                  meta_combined$Habitat == "soil/rhizosphere"),
              "references KEGG sol/rhizosphere")
note_effectif("kegg_aquatiques",
              sum(meta_combined$Dataset == "KEGG" &
                  meta_combined$Habitat == "aquifer"),
              "references KEGG aquatiques")

cat("\nDataset x Habitat, jeu final :\n")
print(table(meta_combined$Dataset, meta_combined$Habitat))

utils::write.csv(as.data.frame.matrix(
                   table(meta_combined$Dataset, meta_combined$Habitat)),
                 file.path(DIR_TAB, "ch1_effectifs_jeu_combine.csv"))
