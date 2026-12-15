# KEGG Pseudomonas Merge & Analysis Script
# Compares ALL your Pseudomonas (pure + co) against KEGG non-clinical genomes
# PERMANOVA tests within-species differences (Mine vs KEGG, controlling for Species)
# Heatmap follows heatmap_ps_combined_pathway style with row split by major category group

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(RColorBrewer)
library(writexl)
library(ggplot2)
library(cowplot)
library(grid)

cat("WARNING ====> SOME OF THE CODE IS MESSY ESPECIALLY TOWARDS THE END\n")

# ══════════════════════════════════════════════════════════════════════════════
# LOAD YOUR PSEUDOMONAS DATA (pure + co)
# ══════════════════════════════════════════════════════════════════════════════
taxo <- read_excel("Taxonomy_Pseudomonas.xlsx")
mat  <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols   <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
sample_cols <- setdiff(names(mat), meta_cols)
sample_cols <- sample_cols[grepl("^[A-Z]", sample_cols)]

parse_sample_meta <- function(s) {
  parts   <- str_split(s, "_")[[1]]
  barcode <- parts[4]; version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  source  <- ifelse(is_co, "co", "pure")
  data.frame(sample = s, Genus = parts[1], Aquifer = parts[2],
             Season = parts[3], Source = source, stringsAsFactors = FALSE)
}

meta_yours <- bind_rows(lapply(sample_cols, parse_sample_meta))
rownames(meta_yours) <- meta_yours$sample

# Keep ALL Pseudomonas samples (pure + co)
ps_samples <- meta_yours$sample[meta_yours$Genus == "Pseudomonas"]
meta_yours <- meta_yours[ps_samples, ]
cat("Your Pseudomonas samples (pure + co):", nrow(meta_yours),
    "(pure:", sum(meta_yours$Source == "pure"),
    "| co:", sum(meta_yours$Source == "co"), ")\n")

# Raw KO matrix for your data (pre-CLR, for re-normalizing together with KEGG)
raw_mat_full    <- read_excel("KO_matrix_full.xlsx")
raw_sample_cols <- setdiff(names(raw_mat_full), meta_cols)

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

your_raw <- t(as.matrix(raw_mat_full[, raw_map]))
rownames(your_raw) <- ps_samples
colnames(your_raw) <- raw_mat_full$ko

# Add barcode for taxonomy join
meta_yours$barcode <- sub(".*(barcode[0-9]+(\\.[0-9]+|\\.assembly)?).*", "\\1",
                          meta_yours$sample)

# Join species from taxonomy file
taxo_clean <- taxo %>%
  select(SampleID, Species) %>%
  filter(SampleID %in% meta_yours$barcode)

meta_yours <- meta_yours %>%
  left_join(taxo_clean, by = c("barcode" = "SampleID"))

cat("Species in your data:\n")
print(sort(table(meta_yours$Species), decreasing = TRUE))

# ══════════════════════════════════════════════════════════════════════════════
# LOAD KEGG DATA
# ══════════════════════════════════════════════════════════════════════════════
kegg_mat  <- read_excel("KEGG_pseudomonas_KO_matrix.xlsx")
kegg_meta <- read_excel("KEGG_pseudomonas_metadata.xlsx")

kegg_raw           <- t(as.matrix(kegg_mat[, -1]))
colnames(kegg_raw) <- kegg_mat$ko
rownames(kegg_raw) <- names(kegg_mat)[-1]

cat("\nKEGG Pseudomonas samples:", nrow(kegg_raw), "\n")
cat("Habitat distribution:\n")
print(table(kegg_meta$Habitat))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — ALIGN KO COLUMNS
# ══════════════════════════════════════════════════════════════════════════════
shared_kos <- intersect(colnames(your_raw), colnames(kegg_raw))
cat("\nKOs in your data:  ", ncol(your_raw))
cat("\nKOs in KEGG data:  ", ncol(kegg_raw))
cat("\nShared KOs:        ", length(shared_kos), "\n")

your_raw <- your_raw[, shared_kos]
kegg_raw <- kegg_raw[, shared_kos]

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2 — BUILD UNIFIED METADATA
# ══════════════════════════════════════════════════════════════════════════════
meta_yours_unified <- meta_yours %>%
  mutate(
    Dataset = "Mine",
    Habitat = "aquifer"
  ) %>%
  select(sample, Dataset, Habitat, Season, Aquifer, Species, Source)

meta_kegg_unified <- kegg_meta %>%
  mutate(
    Dataset = "KEGG",
    Aquifer = NA_character_,
    Season  = NA_character_,
    Source  = "KEGG_isolate",
    Species = organism
  ) %>%
  select(sample, Dataset, Habitat, Season, Aquifer, Species, Source)

meta_combined <- bind_rows(meta_yours_unified, meta_kegg_unified)
rownames(meta_combined) <- meta_combined$sample

cat("\nCombined dataset overview:\n")
print(table(meta_combined$Dataset, meta_combined$Habitat))

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — CLR NORMALIZATION TOGETHER
# ══════════════════════════════════════════════════════════════════════════════
combined_raw <- rbind(your_raw, kegg_raw)

clr_transform <- function(mat) {
  mat <- mat + 1
  t(apply(mat, 1, function(x) log(x / exp(mean(log(x))))))
}

combined_clr <- clr_transform(combined_raw)
cat("\nCLR applied:", nrow(combined_clr), "samples x", ncol(combined_clr), "KOs\n")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4 — PERMANOVA
# Main question: within the same species, do Mine vs KEGG differ?
# Formula: Dataset + Species + Habitat + Source
# Species as covariate controls for taxonomic differences
# Dataset tests Mine vs KEGG after controlling for everything else
# ══════════════════════════════════════════════════════════════════════════════
cat("\n╔══════════════════════════════════════════════════════════════╗\n")
cat("║ PERMANOVA: Dataset + Species + Habitat + Source             ║\n")
cat("╚══════════════════════════════════════════════════════════════╝\n")

d <- dist(combined_clr, method = "euclidean")

test_bd <- function(grouping, label) {
  valid <- !is.na(grouping) & grouping != ""
  if (sum(valid) < 4 || length(unique(grouping[valid])) < 2) return(invisible(NULL))
  d_mat <- as.matrix(d)
  d_sub <- as.dist(d_mat[valid, valid])
  bd <- betadisper(d_sub, grouping[valid])
  pt <- permutest(bd, permutations = 999)
  pv <- pt$tab$`Pr(>F)`[1]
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

# Within-species PERMANOVA for species present in both Mine and KEGG
cat("\n── Within-species PERMANOVA (Mine vs KEGG) ──\n")
shared_species <- intersect(
  unique(na.omit(meta_combined$Species[meta_combined$Dataset == "Mine"])),
  unique(na.omit(meta_combined$Species[meta_combined$Dataset == "KEGG"]))
)
cat("Species present in both datasets:", paste(shared_species, collapse = ", "), "\n")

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
  within_sp_results[[sp]] <- as.data.frame(res) %>%
    mutate(Species = sp)
}

if (length(within_sp_results) > 0) {
  within_df <- bind_rows(within_sp_results)
  write.csv(within_df, "permanova_within_species.csv")
  cat("Saved permanova_within_species.csv\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5 — NMDS
# ══════════════════════════════════════════════════════════════════════════════
cat("\nRunning NMDS...\n")
set.seed(42)
nmds <- metaMDS(combined_clr, distance = "euclidean", k = 2,
                trymax = 100, autotransform = FALSE, trace = FALSE)
cat("Stress:", round(nmds$stress, 4), "\n")

scores_df        <- as.data.frame(scores(nmds, display = "sites"))
scores_df$sample <- rownames(scores_df)
scores_df        <- left_join(scores_df, meta_combined, by = "sample")

habitats    <- sort(unique(na.omit(scores_df$Habitat)))
pal_habitat <- setNames(brewer.pal(max(3, length(habitats)), "Set2")[seq_along(habitats)],
                        habitats)
pal_dataset <- c("Mine" = "#E74C3C", "KEGG" = "#3498DB")
pal_source  <- c("pure" = "#E74C3C", "co" = "#3498DB", "KEGG_isolate" = "#F39C12")

save_nmds <- function(color_by, palette, filename) {
  p <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2,
                             color = .data[[color_by]],
                             shape = Dataset)) +
    geom_point(size = 3, alpha = 0.85) +
    stat_ellipse(aes(group = .data[[color_by]]), type = "t",
                 level = 0.95, linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = c("Mine" = 16, "KEGG" = 17)) +
    labs(color = color_by, shape = "Dataset",
         subtitle = paste("Stress:", round(nmds$stress, 3))) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right")
  legend  <- get_legend(p)
  p_clean <- p + theme(legend.position = "none")
  final   <- plot_grid(p_clean, legend, ncol = 2, rel_widths = c(0.82, 0.18))
  ggsave(filename, final, width = 10, height = 6, dpi = 300)
  cat("Saved", filename, "\n")
}

save_nmds("Habitat", pal_habitat, "NMDS_kegg_habitat.pdf")
save_nmds("Dataset", pal_dataset, "NMDS_kegg_dataset.pdf")
save_nmds("Source",  pal_source,  "NMDS_kegg_source.pdf")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6 — HEATMAP (Pathway level, Category row split, like heatmap_ps_combined)
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding pathway heatmap...\n")

# Major category groups (same as main heatmap script)
major_groups <- list(
  "Resource Gathering" = c(
    "CARBON CATABOLISM PATHWAYS", "CENTRAL METABOLISM", "ENERGY METABOLISM",
    "NITROGEN METABOLISM", "PHOSPHORUS METABOLISM", "SULFUR METABOLISM",
    "TRANSPORTERS", "METABOLIC PATHWAYS", "ANABOLIC PATHWAYS", "BIOSYNTHESIS"
  ),
  "Community Interactions" = c(
    "ENVIRONMENTAL INFORMATION PROCESSING", "GENETIC PROCESSES",
    "CELLULAR PROCESSES", "CELLULAR STRUCTURE", "VIRUSES"
  ),
  "Stress Response" = c(
    "DEFENSE MECANISMS & STRESS REPONSES", "OTHERS"
  )
)
cat_to_major <- setNames(
  rep(names(major_groups), sapply(major_groups, length)),
  unlist(major_groups)
)
pal_major <- c("Resource Gathering"     = "#2E86AB",
               "Community Interactions" = "#A23B72",
               "Stress Response"        = "#F18F01")

# Aggregate by Pathway
meta_ko_full <- mat[, meta_cols]
meta_ko_full$Pathway <- sub("\\s*-->.*$", "", meta_ko_full$Pathway)
meta_ko_full$Pathway <- sub("\\s*=>.*$",  "", meta_ko_full$Pathway)
meta_ko_full$Pathway <- trimws(meta_ko_full$Pathway)

aggregate_by_pathway <- function(clr_mat, meta_ko) {
  groups  <- meta_ko$Pathway
  keep    <- !is.na(groups) & groups != ""
  sub_mat <- clr_mat[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}

# Only use shared KOs that exist in meta_ko_full
shared_with_meta <- intersect(colnames(combined_clr), meta_ko_full$ko)
clr_for_heatmap  <- combined_clr[, shared_with_meta]
meta_ko_aligned  <- meta_ko_full[meta_ko_full$ko %in% shared_with_meta, ]

path_mat <- aggregate_by_pathway(clr_for_heatmap, meta_ko_aligned)

# Top 30 most variable pathways
feat_var   <- apply(path_mat, 2, var)
top30_path <- names(sort(feat_var, decreasing = TRUE))[1:min(30, ncol(path_mat))]
plot_mat   <- t(path_mat[, top30_path])

# Get category for each pathway -> major group for row split
path_cats <- sapply(top30_path, function(p) {
  cx <- meta_ko_aligned$Category[!is.na(meta_ko_aligned$Pathway) &
                                   meta_ko_aligned$Pathway == p]
  if (length(cx) == 0) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats[is.na(path_cats) | path_cats == ""] <- "OTHERS"

row_major <- cat_to_major[path_cats]
row_major[is.na(row_major)] <- "Stress Response"
row_split <- factor(row_major, levels = names(pal_major))

# Remove zero-variance samples
sample_var   <- apply(plot_mat, 2, var)
keep_samples <- names(sample_var[sample_var > 0])
keep_samples <- intersect(keep_samples, rownames(meta_combined))
plot_mat     <- plot_mat[, keep_samples]
meta_ht      <- meta_combined[keep_samples, ]

# Column split by Habitat
col_split <- factor(meta_ht$Habitat)

# Palettes
seasons    <- sort(unique(na.omit(meta_ht$Season)))
pal_season <- setNames(brewer.pal(max(3, length(seasons)), "Set1")[seq_along(seasons)], seasons)

safe_colors <- function(values, palette) {
  present <- sort(unique(as.character(na.omit(values))))
  present <- present[present %in% names(palette)]
  palette[present]
}

# Top annotation: Dataset only (no Season/Aquifer — not meaningful for KEGG)
top_ann <- HeatmapAnnotation(
  Source  = meta_ht$Source,
  col     = list(
    Source  = safe_colors(meta_ht$Source,  pal_source)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

# Bottom annotation: Species as text
bot_ann <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_ht$Species), "sp.", str_extract(meta_ht$Species, "\\S+$")),
    rot  = 90, just = "right",
    gp   = gpar(fontsize = 6, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

# Left annotation: major group
left_ann <- rowAnnotation(
  Group = row_split,
  col   = list(Group = pal_major),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

n_cols <- ncol(plot_mat); n_rows <- nrow(plot_mat)
cell_w <- max(3, min(8,  120 / n_cols))
cell_h <- max(4, min(10, 150 / n_rows))
row_fs <- max(5, min(9, cell_h * 1.1))

body_col <- colorRamp2(seq(-3, 3, length.out = 9), viridis(9))

ht <- Heatmap(
  plot_mat,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann,
  bottom_annotation = bot_ann,
  left_annotation   = left_ann,
  row_split         = row_split,
  column_split      = col_split,
  cluster_rows            = TRUE,
  cluster_columns         = TRUE,
  cluster_row_slices      = FALSE,
  cluster_column_slices   = FALSE,
  show_row_dend           = FALSE,
  show_column_dend        = FALSE,
  show_column_names       = FALSE,
  show_row_names          = TRUE,
  width                   = unit(n_cols * cell_w, "mm"),
  height                  = unit(n_rows * cell_h, "mm"),
  row_names_gp            = gpar(fontsize = row_fs, fontface = "bold"),
  row_title_gp            = gpar(fontsize = 9, fontface = "bold"),
  column_title_gp         = gpar(fontsize = 10, fontface = "bold"),
  border                  = TRUE,
  row_gap                 = unit(2, "mm"),
  column_gap              = unit(2, "mm"),
  heatmap_legend_param    = list(title = "CLR value", legend_height = unit(3, "cm"))
)

pdf_w <- (n_cols * cell_w) / 25.4 + 5
pdf_h <- (n_rows * cell_h) / 25.4 + 3.5
pdf("heatmap_kegg_pathway.pdf", width = pdf_w, height = pdf_h)
draw(ht, merge_legend = TRUE, heatmap_legend_side = "right",
     annotation_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("Saved heatmap_kegg_pathway.pdf (", round(pdf_w,1), "x", round(pdf_h,1), "inches)\n")

cat("\n=== KEGG comparison analysis complete ===\n")
cat("Output files:\n")
cat("  permanova_kegg_comparison.csv   — full PERMANOVA\n")
cat("  permanova_within_species.csv    — Mine vs KEGG per species\n")
cat("  NMDS_kegg_habitat.pdf\n")
cat("  NMDS_kegg_dataset.pdf\n")
cat("  NMDS_kegg_source.pdf\n")
cat("  heatmap_kegg_pathway.pdf\n")

### last minute fix ###

# Fix species in your data
meta_yours <- meta_yours %>%
  mutate(
    Species = str_extract(Species, "^\\S+\\s+\\S+"),
    Species = ifelse(is.na(Species), "Pseudomonas sp.", Species)
  )

# Fix species + habitat in KEGG metadata
meta_kegg_unified <- meta_kegg_unified %>%
  mutate(
    Species = str_extract(Species, "^\\S+\\s+\\S+"),
    Species = ifelse(is.na(Species), "Pseudomonas sp.", Species),
    Habitat = ifelse(Habitat == "water/aquifer", "aquifer", Habitat)
  )

# Rebuild combined metadata
meta_combined <- bind_rows(meta_yours_unified, meta_kegg_unified)
rownames(meta_combined) <- meta_combined$sample

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7 — AQUIFER VS SOIL/RHIZOSPHERE PERMANOVA
# ══════════════════════════════════════════════════════════════════════════════

hab_samples <- meta_combined$sample[
  meta_combined$Habitat %in% c("aquifer", "soil/rhizosphere")]
meta_hab    <- meta_combined[hab_samples, ]
d_mat       <- as.matrix(d)
d_hab       <- as.dist(d_mat[hab_samples, hab_samples])

cat("Group sizes:\n")
print(table(meta_hab$Habitat))

# Betadisper
bd_hab <- betadisper(d_hab, meta_hab$Habitat)
pt_hab <- permutest(bd_hab, permutations = 999)
cat("Betadisper [aquifer vs soil/rhizosphere]: p =",
    round(pt_hab$tab$`Pr(>F)`[1], 4),
    ifelse(pt_hab$tab$`Pr(>F)`[1] > 0.05, "(met)", "(VIOLATED)"), "\n")

# PERMANOVA — control for Species since different habitats have different species
res_hab <- adonis2(d_hab ~ Species + Habitat,
                   data         = meta_hab,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(res_hab)
write.csv(as.data.frame(res_hab), "permanova_aquifer_vs_soil.csv")
cat("Saved permanova_aquifer_vs_soil.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8 — HEATMAP WITH K-MEANS CLUSTERING (aquifer + soil/rhizosphere only)
# Elbow method determines optimal k for both rows and columns independently
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding k-means heatmap (aquifer + soil/rhizosphere)...\n")

# ── Subset to aquifer + soil/rhizosphere ─────────────────────────────────────
aq_soil_samples <- meta_combined$sample[
  meta_combined$Habitat %in% c("aquifer", "soil/rhizosphere")]
clr_aq_soil  <- combined_clr[aq_soil_samples, ]
meta_aq_soil <- meta_combined[aq_soil_samples, ]

# Aggregate by pathway (reuse aligned meta_ko)
path_mat_aq <- aggregate_by_pathway(
  clr_aq_soil[, intersect(colnames(clr_aq_soil), meta_ko_aligned$ko)],
  meta_ko_aligned
)

feat_var_aq   <- apply(path_mat_aq, 2, var)
top30_aq      <- names(sort(feat_var_aq, decreasing = TRUE))[1:min(30, ncol(path_mat_aq))]
plot_mat_aq   <- t(path_mat_aq[, top30_aq])

# Remove zero-variance samples
sv            <- apply(plot_mat_aq, 2, var)
keep_aq       <- names(sv[sv > 0])
keep_aq       <- intersect(keep_aq, rownames(meta_aq_soil))
plot_mat_aq   <- plot_mat_aq[, keep_aq]
meta_aq_soil  <- meta_aq_soil[keep_aq, ]

# ── Elbow method for columns (samples) ───────────────────────────────────────
set.seed(42)
max_k     <- min(10, ncol(plot_mat_aq) - 1)
wss_col   <- sapply(1:max_k, function(k) {
  kmeans(t(plot_mat_aq), centers = k, nstart = 25, iter.max = 100)$tot.withinss
})
# Elbow: largest drop in WSS
deltas_col <- diff(wss_col)
k_col      <- which.min(deltas_col) + 1
k_col      <- max(2, min(k_col, 6))   # keep between 2 and 6
cat("Optimal k for columns (samples):", k_col, "\n")

# ── Elbow method for rows (pathways) ─────────────────────────────────────────
max_k_row <- min(10, nrow(plot_mat_aq) - 1)
wss_row   <- sapply(1:max_k_row, function(k) {
  kmeans(plot_mat_aq, centers = k, nstart = 25, iter.max = 100)$tot.withinss
})
deltas_row <- diff(wss_row)
k_row      <- which.min(deltas_row) + 1
k_row      <- max(2, min(k_row, 6))
cat("Optimal k for rows (pathways): ", k_row, "\n")

# ── Run k-means ───────────────────────────────────────────────────────────────
km_col <- kmeans(t(plot_mat_aq), centers = k_col, nstart = 25, iter.max = 100)
km_row <- kmeans(plot_mat_aq,    centers = k_row, nstart = 25, iter.max = 100)

col_km_cluster <- factor(paste0("C", km_col$cluster))
row_km_cluster <- factor(paste0("P", km_row$cluster))

# ── Row split: major group (same as before) ───────────────────────────────────
path_cats_aq <- sapply(top30_aq, function(p) {
  cx <- meta_ko_aligned$Category[!is.na(meta_ko_aligned$Pathway) &
                                   meta_ko_aligned$Pathway == p]
  if (length(cx) == 0) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_aq[is.na(path_cats_aq) | path_cats_aq == ""] <- "OTHERS"
row_major_aq <- cat_to_major[path_cats_aq]
row_major_aq[is.na(row_major_aq)] <- "Stress Response"
row_split_aq <- factor(row_major_aq, levels = names(pal_major))

# ── Palettes for k-means clusters ─────────────────────────────────────────────
#pal_col_clust <- setNames(
  colorRampPalette(brewer.pal(8, "Dark2"))(k_col),
  paste0("C", seq_len(k_col))
)
#pal_row_clust <- setNames(
  colorRampPalette(brewer.pal(8, "Accent"))(k_row),
  paste0("P", seq_len(k_row))
)
pal_hab2 <- c("aquifer" = "#2E86AB", "soil/rhizosphere" = "#A8C256")

# ── Annotations ───────────────────────────────────────────────────────────────
top_ann_aq <- HeatmapAnnotation(
  Habitat   = meta_aq_soil$Habitat,
  Dataset   = meta_aq_soil$Dataset,
  #KM_group  = col_km_cluster,
  col       = list(
    Habitat  = safe_colors(meta_aq_soil$Habitat,  pal_hab2),
    Dataset  = safe_colors(meta_aq_soil$Dataset,  pal_dataset) # I removed the "," here
    #KM_group = pal_col_clust
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_aq <- HeatmapAnnotation(
  Species = anno_text(
    ifelse(is.na(meta_aq_soil$Species), "Pseudomonas sp.", meta_aq_soil$Species),
    rot = 90, just = "right", gp = gpar(fontsize = 6, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_aq <- rowAnnotation(
  Group    = row_split_aq,
  #KM_group = row_km_cluster,
  col      = list(
    Group    = pal_major # I removed the "," here
    #KM_group = pal_row_clust
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(6, "mm")
)

# ── Build heatmap ─────────────────────────────────────────────────────────────
n_c <- ncol(plot_mat_aq); n_r <- nrow(plot_mat_aq)
c_w <- max(3, min(8,  120 / n_c))
c_h <- max(4, min(10, 150 / n_r))

ht_aq <- Heatmap(
  plot_mat_aq,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann_aq,
  bottom_annotation = bot_ann_aq,
  left_annotation   = left_ann_aq,
  row_split         = row_split_aq,
  column_split      = col_km_cluster,   
  cluster_rows            = TRUE,
  cluster_columns         = TRUE,
  cluster_row_slices      = FALSE,
  cluster_column_slices   = FALSE,
  show_row_dend           = FALSE,
  show_column_dend        = TRUE,
  show_column_names       = FALSE,
  show_row_names          = TRUE,
  width                   = unit(n_c * c_w, "mm"),
  height                  = unit(n_r * c_h, "mm"),
  row_names_gp            = gpar(fontsize = max(5, min(9, c_h * 1.1)),
                                 fontface = "bold"),
  row_title_gp            = gpar(fontsize = 9, fontface = "bold"),
  column_title_gp         = gpar(fontsize = 9, fontface = "bold"),
  border                  = TRUE,
  row_gap                 = unit(2, "mm"),
  column_gap              = unit(2, "mm"),
  heatmap_legend_param    = list(title = "CLR value", legend_height = unit(3, "cm"))
)

pdf_w <- (n_c * c_w) / 25.4 + 5
pdf_h <- (n_r * c_h) / 25.4 + 3.5
pdf("heatmap_kegg_kmeans.pdf", width = pdf_w, height = pdf_h)
draw(ht_aq, merge_legend = TRUE, heatmap_legend_side = "right",
     annotation_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("Saved heatmap_kegg_kmeans.pdf (", round(pdf_w,1), "x", round(pdf_h,1), "inches)\n")

# ── Save cluster assignments ───────────────────────────────────────────────────
cluster_df <- data.frame(
  sample         = keep_aq,
  Habitat        = meta_aq_soil$Habitat,
  Dataset        = meta_aq_soil$Dataset,
  Species        = meta_aq_soil$Species,
  column_cluster = as.character(col_km_cluster),
  row.names      = NULL
)
write.csv(cluster_df, "kmeans_column_clusters.csv", row.names = FALSE)
cat("Saved kmeans_column_clusters.csv\n")

cat("\n=== Steps 7 & 8 complete ===\n")
cat("  permanova_aquifer_vs_soil.csv\n")
cat("  heatmap_kegg_kmeans.pdf\n")
cat("  kmeans_column_clusters.csv\n")


# ══════════════════════════════════════════════════════════════════════════════
# STEP 9 — NMDS WITH K-MEANS CLUSTERING (aquifer + soil/rhizosphere only)
# ══════════════════════════════════════════════════════════════════════════════
# Subset NMDS scores to aquifer + soil/rhizosphere (same samples as k-means)
scores_km <- scores_df %>%
  filter(sample %in% keep_aq)

# Add k-means cluster (same order as keep_aq)
scores_km$KM_cluster <- col_km_cluster[match(scores_km$sample, keep_aq)]

# Palette for clusters (reuse k)
pal_km <- setNames(
  colorRampPalette(brewer.pal(8, "Dark2"))(length(unique(scores_km$KM_cluster))),
  sort(unique(scores_km$KM_cluster))
)

# NMDS plot with habitat-colored points + cluster-colored ellipses
p_km <- ggplot(scores_km, aes(x = NMDS1, y = NMDS2)) +
  
  # POINTS → Habitat
  geom_point(aes(fill = Habitat, shape = Dataset),
             size = 3, alpha = 0.9, stroke = 1, color = "black") +
  
  # ELLIPSES → K-means clusters
  stat_ellipse(aes(color = KM_cluster, group = KM_cluster),
               type = "t", level = 0.95,
               linetype = "dashed", linewidth = 0.9) +
  
  scale_fill_manual(values = pal_hab2) +
  scale_color_manual(values = pal_km) +
  scale_shape_manual(values = c("Mine" = 21, "KEGG" = 24)) +
  
  labs(color = "K-means cluster",
       fill  = "Habitat",
       shape = "Dataset",
       subtitle = paste("Stress:", round(nmds$stress, 3))) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, color = "black"))
  ) +
  
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

legend  <- get_legend(p_km)
p_clean <- p_km + theme(legend.position = "none")
final   <- plot_grid(p_clean, legend, ncol = 2, rel_widths = c(0.82, 0.18))

ggsave("NMDS_kegg_kmeans.pdf", final, width = 10, height = 6, dpi = 300)
cat("Saved NMDS_kegg_kmeans.pdf\n")


