# ══════════════════════════════════════════════════════════════════════════════
#
#  MASTER ANALYSIS PIPELINE
#  Chapter 1 — Pseudomonas in underground environments (KEGG comparison)
#  Chapter 2 — Bacterial communities in aquifers (PCA + Heatmaps)
#
#  All figures use the MASTER PALETTES defined in Section 1.
#  Never override those palettes elsewhere in the script.
#
#  Input files required (all in the working directory):
#    KO_matrix_normalized_renamed.xlsx  — main community matrix (CLR-normalised)
#    KO_matrix_full.xlsx                — raw counts (for re-CLR with KEGG data)
#    Taxonomy_Pseudomonas.xlsx          — barcode → species mapping
#    KEGG_pseudomonas_KO_matrix.xlsx    — produced by 1_KEGG_Pseudomonas.R
#    KEGG_pseudomonas_metadata.xlsx     — produced by 1_KEGG_Pseudomonas.R
#
# ══════════════════════════════════════════════════════════════════════════════

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(ggplot2)
library(RColorBrewer)
library(gridExtra)
library(cowplot)
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(grid)
library(omu)
library(writexl)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — MASTER PALETTES
# Define every color/shape mapping ONCE here.
# All plot functions downstream reference these objects — never redefine them.
# ══════════════════════════════════════════════════════════════════════════════

# ── Season ────────────────────────────────────────────────────────────────────
# Warm colour for summer, cool colour for winter — semantically intuitive
PAL_SEASON <- c(
  "summer" = "#E8602C",   # warm orange-red
  "winter" = "#4292C6"    # cool blue
)

# ── Aquifer (site) ────────────────────────────────────────────────────────────
PAL_AQUIFER <- c(
  "Rigaud"       = "#1B7837",   # forest green
  "Saint-Lazare" = "#9970AB"    # muted purple
)
# NOTE: these names must match EXACTLY what appears in your sample names
# (the second underscore-delimited field, e.g. Pseudomonas_Rigaud_summer_...).
# If your data uses different capitalisation or spelling, update the names here.

# ── Assembly source ───────────────────────────────────────────────────────────
# Distinct from Dataset palette so "pure" ≠ "Mine" and "co" ≠ "KEGG"
PAL_SOURCE <- c(
  "pure"         = "#D95F02",   # burnt orange  (circle, see SHP_SOURCE)
  "co"           = "#7570B3",   # slate blue    (triangle)
  "KEGG_isolate" = "#999999"    # grey
)
SHP_SOURCE <- c("pure" = 16, "co" = 17)   

# ── Dataset (Mine vs KEGG) ────────────────────────────────────────────────────
PAL_DATASET <- c(
  "Mine" = "#2C5F2E",   # dark forest green
  "KEGG" = "#AACC44"    # light olive
)
SHP_DATASET       <- c("Mine" = 16, "KEGG" = 17)   # simple shapes
SHP_DATASET_FILL  <- c("Mine" = 21, "KEGG" = 24)   # fillable shapes (k-means plot)

# ── Habitat (KEGG comparison) ─────────────────────────────────────────────────
PAL_HABITAT <- c(
  "aquifer"          = "#1F78B4",   # distinct blue
  "soil/rhizosphere" = "#33A02C"    # green
)

# ── Functional group row annotation (heatmaps) ────────────────────────────────
# Defined once — both the community heatmap and KEGG heatmap reference PAL_MAJOR
PAL_MAJOR <- c(
  "Resource Gathering"     = "#2E86AB",
  "Community Interactions" = "#A23B72",
  "Stress Response"        = "#F18F01"
)

# ── Genus palette (large — built dynamically but from a fixed sorted order) ───
# Built later once data is loaded (see Section 2), guaranteeing the same
# colour is always assigned to the same genus regardless of data order.

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — LOAD & PARSE MAIN DATA
# ══════════════════════════════════════════════════════════════════════════════
cat("Loading KO matrix...\n")
mat <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category",
                     "Subcategory_I", "Subcategory_II")
all_sample_cols <- setdiff(names(mat), meta_cols)
sample_cols     <- all_sample_cols[grepl("^[A-Z]", all_sample_cols)]

cat("Samples with taxonomy:", length(sample_cols), "\n")
cat("Samples dropped (no taxonomy):",
    length(all_sample_cols) - length(sample_cols), "\n")

# ── Parse metadata from sample names ──────────────────────────────────────────
# Format: Genus_Aquifer_Season_barcodeX_VX
parse_sample_meta <- function(s) {
  parts   <- str_split(s, "_")[[1]]
  barcode <- parts[4]
  version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  source  <- ifelse(is_co, "co", "pure")
  data.frame(sample  = s,
             Genus   = parts[1],
             Aquifer = parts[2],
             Season  = parts[3],
             Source  = source,
             stringsAsFactors = FALSE)
}

meta_df          <- bind_rows(lapply(sample_cols, parse_sample_meta))
rownames(meta_df) <- meta_df$sample

# ── Pair ID for co-occurring genomes ──────────────────────────────────────────
# "Pseudomonas_Rigaud_summer_barcode13.1_V1" → pair_id = "barcode13_V1"
# "Pseudomonas_Rigaud_summer_barcode13.2_V1" → pair_id = "barcode13_V1"  ✓ same pair
# "Pseudomonas_Rigaud_summer_barcode13.3_V2" → pair_id = "barcode13_V2"  ✓ different pair
# Pure samples get barcode_version as pair_id — no pairing intended.

meta_df <- meta_df %>%
  mutate(
    version      = str_split(sample, "_") %>% sapply(function(x) x[5]),
    barcode_raw  = str_split(sample, "_") %>% sapply(function(x) x[4]),
    barcode_base = ifelse(Source == "co",
                          gsub("\\.[0-9]+$", "", barcode_raw),  # barcode13.1 → barcode13
                          barcode_raw),                          # pure: unchanged
    pair_id      = paste(barcode_base, version, sep = "_")       # barcode13_V1
  ) %>%
  select(-barcode_raw, -barcode_base, -version)

# ── Sanity check ──────────────────────────────────────────────────────────────
cat("Pair ID distribution (co only — every entry should appear exactly 2x):\n")
print(sort(table(meta_df$pair_id[meta_df$Source == "co"]), decreasing = TRUE))

# ── Build count matrix ────────────────────────────────────────────────────────
count_mat           <- t(as.matrix(mat[, sample_cols]))
rownames(count_mat) <- sample_cols
colnames(count_mat) <- mat$ko
meta_ko             <- mat[, meta_cols]

meta_ko$Pathway <- sub("\\s*-->.*$", "", meta_ko$Pathway)
meta_ko$Pathway <- sub("\\s*=>.*$",  "", meta_ko$Pathway)
meta_ko$Pathway <- trimws(meta_ko$Pathway)
cat("Pathway column cleaned.\n")

# ── Build genus palette AFTER loading data ────────────────────────────────────
# Using sort() guarantees the mapping is identical every run regardless of
# the order genera appear in the data.
genera    <- sort(unique(meta_df$Genus))
PAL_GENUS <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(genera)),
  genera
)

cat("\nSeason:   "); print(table(meta_df$Season))
cat("Aquifer:  "); print(table(meta_df$Aquifer))
cat("Source:   "); print(table(meta_df$Source))
cat("Genus (top 10):\n")
print(sort(table(meta_df$Genus), decreasing = TRUE)[1:10])

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — PCA HELPERS
# prcomp() on CLR data = Aitchison PCA; Euclidean distance is correct here.
# scale. = FALSE because CLR values are already on a comparable scale.
# ══════════════════════════════════════════════════════════════════════════════

run_pca <- function(data_mat, level_name) {
  cat("\nRunning PCA at", level_name, "level...\n")
  pca     <- prcomp(data_mat, center = TRUE, scale. = FALSE)
  var_exp <- summary(pca)$importance[2, 1:2] * 100
  cat("  PC1:", round(var_exp[1], 1), "%  |  PC2:",
      round(var_exp[2], 1), "%  |  Combined:", round(sum(var_exp), 1), "%\n")
  return(pca)
}

# ── Plot: colour only ─────────────────────────────────────────────────────────
plot_pca <- function(pca, meta_df, color_by, level_name, palette) {
  var_exp   <- summary(pca)$importance[2, 1:2] * 100
  scores_df <- as.data.frame(pca$x[, 1:2])
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  ggplot(scores_df, aes(x = PC1, y = PC2, color = color_by)) +
    geom_point(size = 3, alpha = 0.8) +                          # no shape here
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    labs(title    = paste("PCA -", level_name),                  # ASCII hyphen
         subtitle = paste("Colour:", color_by),
         x        = paste0("PC1 (", round(var_exp[1], 1), "%)"),
         y        = paste0("PC2 (", round(var_exp[2], 1), "%)"),
         color    = color_by) +
    theme_bw(base_size = 11) +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 8),
          legend.key.size  = unit(0.4, "cm"))
}

# ── Plot: colour + shape (shape encodes Source) ───────────────────────────────
plot_pca_shape <- function(pca, meta_df, color_by, level_name, palette) {
  var_exp   <- summary(pca)$importance[2, 1:2] * 100
  scores_df <- as.data.frame(pca$x[, 1:2])
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  scores_df$Source   <- meta_df[scores_df$sample, "Source"]
  ggplot(scores_df, aes(x = PC1, y = PC2, color = color_by)) +
    geom_point(aes(shape = Source), size = 3.5, alpha = 0.85) +  # shape ONLY in geom_point
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = SHP_SOURCE) +
    labs(title    = paste("PCA -", level_name),                  # ASCII hyphen
         subtitle = paste("Colour:", color_by, "| Shape: Source"),
         x        = paste0("PC1 (", round(var_exp[1], 1), "%)"),
         y        = paste0("PC2 (", round(var_exp[2], 1), "%)"),
         color    = color_by,
         shape    = "Source") +
    theme_bw(base_size = 11) +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 8),
          legend.key.size  = unit(0.4, "cm"))
}

# ── Three-panel layout with one shared legend ───
arrange_shared_legend <- function(p1, p2, p3) {
  legend   <- get_legend(p1 + theme(legend.position = "right"))
  p1       <- p1 + theme(legend.position = "none")
  p2       <- p2 + theme(legend.position = "none")
  p3       <- p3 + theme(legend.position = "none")
  plot_row <- plot_grid(p1, p2, p3, ncol = 3, align = "hv")
  plot_grid(plot_row, legend, ncol = 2, rel_widths = c(0.85, 0.15))
}

# ── Hotelling T² function (permutation-based, avoids multivariate normality assumption) ──
hotelling_perm <- function(mat_a, mat_b, n_perm = 999, seed = 42) {
  set.seed(seed)
  n_a  <- nrow(mat_a); n_b  <- nrow(mat_b)
  if (n_a < 2 || n_b < 2) return(list(T2 = NA, p = NA))
  
  # Observed T² statistic
  calc_T2 <- function(x, y) {
    cx  <- colMeans(x); cy <- colMeans(y)
    nx  <- nrow(x);     ny <- nrow(y)
    S   <- ((nx - 1) * cov(x) + (ny - 1) * cov(y)) / (nx + ny - 2)
    if (det(S) < .Machine$double.eps) {
      S <- S + diag(ncol(S)) * 1e-8   # ridge if singular
    }
    d   <- cx - cy
    as.numeric(t(d) %*% solve(S) %*% d * nx * ny / (nx + ny))
  }
  
  obs_T2  <- calc_T2(mat_a, mat_b)
  combined <- rbind(mat_a, mat_b)
  labels   <- c(rep("a", n_a), rep("b", n_b))
  
  perm_T2 <- replicate(n_perm, {
    perm    <- sample(labels)
    calc_T2(combined[perm == "a", , drop = FALSE],
            combined[perm == "b", , drop = FALSE])
  })
  
  p_val <- mean(perm_T2 >= obs_T2)
  list(T2 = round(obs_T2, 4), p = p_val,
       n_a = n_a, n_b = n_b)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — COMPUTE PCA (ALL SAMPLES)
# ══════════════════════════════════════════════════════════════════════════════
cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

pca_cat  <- run_pca(cat_mat,   "Category")
pca_path <- run_pca(path_mat,  "Pathway")
pca_ko   <- run_pca(count_mat, "KO")

# ── All genera — shape = Source ───────────────────────────────────────────────
pdf("PCA_allgenera_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat,  meta_df, "Season", "Category", PAL_SEASON),
  plot_pca_shape(pca_path, meta_df, "Season", "Pathway",  PAL_SEASON),
  plot_pca_shape(pca_ko,   meta_df, "Season", "KO",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_allgenera_Season.pdf\n")

pdf("PCA_allgenera_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat,  meta_df, "Aquifer", "Category", PAL_AQUIFER),
  plot_pca_shape(pca_path, meta_df, "Aquifer", "Pathway",  PAL_AQUIFER),
  plot_pca_shape(pca_ko,   meta_df, "Aquifer", "KO",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_allgenera_Aquifer.pdf\n")

pdf("PCA_allgenera_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat,  meta_df, "Genus", "Category", PAL_GENUS),
  plot_pca_shape(pca_path, meta_df, "Genus", "Pathway",  PAL_GENUS),
  plot_pca_shape(pca_ko,   meta_df, "Genus", "KO",       PAL_GENUS)
)
dev.off()
cat("Saved PCA_allgenera_Genus.pdf\n")

# ── Pure-only ─────────────────────────────────────────────────────────────────
pure_samples <- rownames(meta_df)[meta_df$Source == "pure"]
meta_pure    <- meta_df[pure_samples, ]
count_pure   <- count_mat[pure_samples, ]
cat("\nPure samples:", nrow(meta_pure), "\n")

cat_pure  <- aggregate_by(count_pure, "Category", meta_ko)
path_pure <- aggregate_by(count_pure, "Pathway",  meta_ko)

pca_cat_pure  <- run_pca(cat_pure,   "Category (pure)")
pca_path_pure <- run_pca(path_pure,  "Pathway (pure)")
pca_ko_pure   <- run_pca(count_pure, "KO (pure)")

pdf("PCA_pure_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_pure,  meta_pure, "Season",  "Category (pure)", PAL_SEASON),
  plot_pca(pca_path_pure, meta_pure, "Season",  "Pathway (pure)",  PAL_SEASON),
  plot_pca(pca_ko_pure,   meta_pure, "Season",  "KO (pure)",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_pure_Season.pdf\n")

pdf("PCA_pure_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_pure,  meta_pure, "Aquifer", "Category (pure)", PAL_AQUIFER),
  plot_pca(pca_path_pure, meta_pure, "Aquifer", "Pathway (pure)",  PAL_AQUIFER),
  plot_pca(pca_ko_pure,   meta_pure, "Aquifer", "KO (pure)",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_pure_Aquifer.pdf\n")

pdf("PCA_pure_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_pure,  meta_pure, "Genus", "Category (pure)", PAL_GENUS),
  plot_pca(pca_path_pure, meta_pure, "Genus", "Pathway (pure)",  PAL_GENUS),
  plot_pca(pca_ko_pure,   meta_pure, "Genus", "KO (pure)",       PAL_GENUS)
)
dev.off()
cat("Saved PCA_pure_Genus.pdf\n")

# ── Co-only ───────────────────────────────────────────────────────────────────
co_samples <- rownames(meta_df)[meta_df$Source == "co"]
meta_co    <- meta_df[co_samples, ]
count_co   <- count_mat[co_samples, ]
cat("\nCo samples:", nrow(meta_co), "\n")

cat_co  <- aggregate_by(count_co, "Category", meta_ko)
path_co <- aggregate_by(count_co, "Pathway",  meta_ko)

pca_cat_co  <- run_pca(cat_co,   "Category (co)")
pca_path_co <- run_pca(path_co,  "Pathway (co)")
pca_ko_co   <- run_pca(count_co, "KO (co)")

pdf("PCA_co_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_co,  meta_co, "Season",  "Category (co)", PAL_SEASON),
  plot_pca(pca_path_co, meta_co, "Season",  "Pathway (co)",  PAL_SEASON),
  plot_pca(pca_ko_co,   meta_co, "Season",  "KO (co)",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_co_Season.pdf\n")

pdf("PCA_co_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_co,  meta_co, "Aquifer", "Category (co)", PAL_AQUIFER),
  plot_pca(pca_path_co, meta_co, "Aquifer", "Pathway (co)",  PAL_AQUIFER),
  plot_pca(pca_ko_co,   meta_co, "Aquifer", "KO (co)",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_co_Aquifer.pdf\n")

pdf("PCA_co_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_co,  meta_co, "Genus", "Category (co)", PAL_GENUS),
  plot_pca(pca_path_co, meta_co, "Genus", "Pathway (co)",  PAL_GENUS),
  plot_pca(pca_ko_co,   meta_co, "Genus", "KO (co)",       PAL_GENUS)
)
dev.off()
cat("Saved PCA_co_Genus.pdf\n")

# ── Pseudomonas pure ──────────────────────────────────────────────────────────
ps_pure_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas" &
                                       meta_df$Source == "pure"]
meta_ps_pure    <- meta_df[ps_pure_samples, ]
count_ps_pure   <- count_mat[ps_pure_samples, ]
cat("\nPseudomonas pure samples:", nrow(meta_ps_pure), "\n")

cat_ps_pure  <- aggregate_by(count_ps_pure, "Category", meta_ko)
path_ps_pure <- aggregate_by(count_ps_pure, "Pathway",  meta_ko)

pca_cat_ps_pure  <- run_pca(cat_ps_pure,   "Category (Ps. pure)")
pca_path_ps_pure <- run_pca(path_ps_pure,  "Pathway (Ps. pure)")
pca_ko_ps_pure   <- run_pca(count_ps_pure, "KO (Ps. pure)")

pdf("PCA_Pseudomonas_pure_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_ps_pure,  meta_ps_pure, "Season",  "Category (Ps. pure)", PAL_SEASON),
  plot_pca(pca_path_ps_pure, meta_ps_pure, "Season",  "Pathway (Ps. pure)",  PAL_SEASON),
  plot_pca(pca_ko_ps_pure,   meta_ps_pure, "Season",  "KO (Ps. pure)",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_Pseudomonas_pure_Season.pdf\n")

pdf("PCA_Pseudomonas_pure_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_ps_pure,  meta_ps_pure, "Aquifer", "Category (Ps. pure)", PAL_AQUIFER),
  plot_pca(pca_path_ps_pure, meta_ps_pure, "Aquifer", "Pathway (Ps. pure)",  PAL_AQUIFER),
  plot_pca(pca_ko_ps_pure,   meta_ps_pure, "Aquifer", "KO (Ps. pure)",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_Pseudomonas_pure_Aquifer.pdf\n")

# ── Pseudomonas co ────────────────────────────────────────────────────────────
ps_co_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas" &
                                     meta_df$Source == "co"]
meta_ps_co    <- meta_df[ps_co_samples, ]
count_ps_co   <- count_mat[ps_co_samples, ]
cat("Pseudomonas co samples:", nrow(meta_ps_co), "\n")

cat_ps_co  <- aggregate_by(count_ps_co, "Category", meta_ko)
path_ps_co <- aggregate_by(count_ps_co, "Pathway",  meta_ko)

pca_cat_ps_co  <- run_pca(cat_ps_co,   "Category (Ps. co)")
pca_path_ps_co <- run_pca(path_ps_co,  "Pathway (Ps. co)")
pca_ko_ps_co   <- run_pca(count_ps_co, "KO (Ps. co)")

pdf("PCA_Pseudomonas_co_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_ps_co,  meta_ps_co, "Season",  "Category (Ps. co)", PAL_SEASON),
  plot_pca(pca_path_ps_co, meta_ps_co, "Season",  "Pathway (Ps. co)",  PAL_SEASON),
  plot_pca(pca_ko_ps_co,   meta_ps_co, "Season",  "KO (Ps. co)",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_Pseudomonas_co_Season.pdf\n")

pdf("PCA_Pseudomonas_co_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca(pca_cat_ps_co,  meta_ps_co, "Aquifer", "Category (Ps. co)", PAL_AQUIFER),
  plot_pca(pca_path_ps_co, meta_ps_co, "Aquifer", "Pathway (Ps. co)",  PAL_AQUIFER),
  plot_pca(pca_ko_ps_co,   meta_ps_co, "Aquifer", "KO (Ps. co)",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_Pseudomonas_co_Aquifer.pdf\n")

# ── Pseudomonas combined (pure + co) — shape = Source ─────────────────────────
ps_all_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]
meta_ps_all    <- meta_df[ps_all_samples, ]
count_ps_all   <- count_mat[ps_all_samples, ]
cat("\nPseudomonas combined:", nrow(meta_ps_all), "samples",
    "(pure:", sum(meta_ps_all$Source == "pure"),
    "| co:", sum(meta_ps_all$Source == "co"), ")\n")

cat_ps_all  <- aggregate_by(count_ps_all, "Category", meta_ko)
path_ps_all <- aggregate_by(count_ps_all, "Pathway",  meta_ko)

pca_cat_ps_all  <- run_pca(cat_ps_all,   "Category (Ps. all)")
pca_path_ps_all <- run_pca(path_ps_all,  "Pathway (Ps. all)")
pca_ko_ps_all   <- run_pca(count_ps_all, "KO (Ps. all)")

pdf("PCA_Pseudomonas_combined_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat_ps_all,  meta_ps_all, "Season", "Category (Ps. all)", PAL_SEASON),
  plot_pca_shape(pca_path_ps_all, meta_ps_all, "Season", "Pathway (Ps. all)",  PAL_SEASON),
  plot_pca_shape(pca_ko_ps_all,   meta_ps_all, "Season", "KO (Ps. all)",       PAL_SEASON)
)
dev.off()
cat("Saved PCA_Pseudomonas_combined_Season.pdf\n")

pdf("PCA_Pseudomonas_combined_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat_ps_all,  meta_ps_all, "Aquifer", "Category (Ps. all)", PAL_AQUIFER),
  plot_pca_shape(pca_path_ps_all, meta_ps_all, "Aquifer", "Pathway (Ps. all)",  PAL_AQUIFER),
  plot_pca_shape(pca_ko_ps_all,   meta_ps_all, "Aquifer", "KO (Ps. all)",       PAL_AQUIFER)
)
dev.off()
cat("Saved PCA_Pseudomonas_combined_Aquifer.pdf\n")

pdf("PCA_Pseudomonas_combined_Source.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_pca_shape(pca_cat_ps_all,  meta_ps_all, "Source", "Category (Ps. all)", PAL_SOURCE),
  plot_pca_shape(pca_path_ps_all, meta_ps_all, "Source", "Pathway (Ps. all)",  PAL_SOURCE),
  plot_pca_shape(pca_ko_ps_all,   meta_ps_all, "Source", "KO (Ps. all)",       PAL_SOURCE)
)
dev.off()
cat("Saved PCA_Pseudomonas_combined_Source.pdf\n")

cat("\n=== All PCA plots saved ===\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4b — PERMANOVA
# Aquifer, season and genus effect on metabolic profiles 
# ══════════════════════════════════════════════════════════════════════════════

for (level in c("Category", "Pathway", "KO")) {
  
  mat_level <- switch(level,
                      "Category" = cat_mat,
                      "Pathway"  = path_mat,
                      "KO"       = count_mat
  )
  
  d_level <- dist(mat_level, method = "euclidean")
  meta_level <- meta_df[rownames(mat_level), ]
  
  cat("\n══ PERMANOVA —", level, "level ══\n")
  
  # Betadisper for each factor
  for (fac in c("Aquifer", "Season", "Genus")) {
    grp <- meta_level[[fac]]
    valid <- !is.na(grp)
    if (sum(valid) < 4 || length(unique(grp[valid])) < 2) next
    d_sub <- as.dist(as.matrix(d_level)[valid, valid])
    bd  <- betadisper(d_sub, grp[valid])
    pt  <- permutest(bd, permutations = 999)
    pv  <- pt$tab$`Pr(>F)`[1]
    cat("  Betadisper [", fac, "]: p =", round(pv, 4),
        ifelse(pv > 0.05, "(met)", "(VIOLATED)"), "\n")
  }
  
  # PERMANOVA : marginal effects controlled
  res <- adonis2(d_level ~ Genus + Aquifer + Season,
                 data         = meta_level,
                 permutations = 999,
                 by           = "margin",
                 na.action    = na.omit)
  print(res)
  write.csv(as.data.frame(res),
            paste0("permanova_ch2_", tolower(level), ".csv"))
  cat("Saved permanova_ch2_", tolower(level), ".csv\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4c — HOTELLING T²
# ══════════════════════════════════════════════════════════════════════════════

MIN_N_HT2 <- 5   # minimum sample

# ── Helper : PCoA + Hotelling T²───────

run_hotelling_ch2 <- function(mat, meta, factor_col, level_name,
                              min_n = MIN_N_HT2, n_perm = 999) {
  
  d       <- dist(mat, method = "euclidean")
  groups  <- meta[[factor_col]]
  valid   <- !is.na(groups) & groups != ""
  d_sub   <- as.dist(as.matrix(d)[valid, valid])
  g_sub   <- groups[valid]
  
  # PCoA (>= 80% variance)
  max_k    <- min(sum(valid) - 1, 30)
  pcoa_res <- cmdscale(d_sub, k = max_k, eig = TRUE)
  eigvals  <- pcoa_res$eig[pcoa_res$eig > 0]
  var_exp  <- cumsum(eigvals) / sum(eigvals)
  n_axes   <- max(2, which(var_exp >= 0.80)[1])
  n_axes   <- min(n_axes, ncol(pcoa_res$points))
  cat("  PCoA axes retained (>= 80%):", n_axes,
      "(", round(var_exp[n_axes] * 100, 1), "% explained)\n")
  
  scores        <- as.data.frame(pcoa_res$points[, 1:n_axes])
  scores$group  <- g_sub
  grp_sizes    <- table(g_sub)
  valid_groups <- names(grp_sizes[grp_sizes >= min_n])
  
  if (length(valid_groups) < 2) {
    cat("  Less than 2 groups with n >=", min_n, "— test ignored.\n")
    return(invisible(NULL))
  }
  
  pairs <- combn(valid_groups, 2, simplify = FALSE)
  cat("  Groups kept (n >=", min_n, "):", length(valid_groups),
      "| Tested pairs:", length(pairs), "\n")
  
  results <- lapply(pairs, function(pr) {
    g1 <- pr[1]; g2 <- pr[2]
    n1 <- sum(scores$group == g1)
    n2 <- sum(scores$group == g2)
    n_axes_pair <- min(n_axes, floor((n1 + n2) / 3))
    n_axes_pair <- max(2, n_axes_pair)
    
    mat_a <- as.matrix(scores[scores$group == g1,
                              paste0("V", 1:n_axes_pair)])
    mat_b <- as.matrix(scores[scores$group == g2,
                              paste0("V", 1:n_axes_pair)])
    
    res <- hotelling_perm(mat_a, mat_b, n_perm = n_perm)
    data.frame(
      level     = level_name,
      factor    = factor_col,
      group1    = g1,
      group2    = g2,
      n1        = n1,
      n2        = n2,
      T2        = res$T2,
      p_value   = res$p,
      axes_used = n_axes_pair,
      stringsAsFactors = FALSE
    )
  })
  
  res_df          <- do.call(rbind, results)
  res_df$p_adj_BH <- p.adjust(res_df$p_value, method = "BH")
  res_df[order(res_df$p_adj_BH), ]
}

# ── when betadisper violated ───────────────────────────────────────────────
violated_cases <- list(
  list(mat = cat_mat,   factor = "Aquifer", level = "Category"),
  list(mat = path_mat,  factor = "Aquifer", level = "Pathway"),
  list(mat = count_mat, factor = "Season",  level = "KO"),
  list(mat = cat_mat,   factor = "Genus",   level = "Category"),
  list(mat = path_mat,  factor = "Genus",   level = "Pathway"),
  list(mat = count_mat, factor = "Genus",   level = "KO")
)

all_ht2_results <- list()

for (case in violated_cases) {
  tag  <- paste(case$level, case$factor, sep = "_")
  meta_case <- meta_df[rownames(case$mat), ]
  cat("\n══ Hotelling T² |", case$level, "×", case$factor, "══\n")
  
  res <- run_hotelling_ch2(
    mat        = case$mat,
    meta       = meta_case,
    factor_col = case$factor,
    level_name = case$level
  )
  
  if (!is.null(res)) {
    all_ht2_results[[tag]] <- res
    print(res[, c("group1", "group2", "n1", "n2",
                  "T2", "p_value", "p_adj_BH", "axes_used")])
    
    n_sig <- sum(!is.na(res$p_adj_BH) & res$p_adj_BH < 0.05)
    cat("  Pairs with significantly different centroids",
        "(FDR < 0.05):", n_sig, "/", nrow(res), "\n")
  }
}

# ── Save ────────────────────────────────────────────────────────────────
if (length(all_ht2_results) > 0) {
  hotelling_ch2_df <- do.call(rbind, all_ht2_results)
  write.csv(hotelling_ch2_df,
            "hotelling_ch2_betadisper_violated.csv",
            row.names = FALSE)
  cat("\nSaved hotelling_ch2_betadisper_violated.csv\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — HEATMAP HELPERS
# ══════════════════════════════════════════════════════════════════════════════

# ── Major group definitions ───────────────────────────────────────────────────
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

get_major_group <- function(cats) {
  mg       <- cat_to_major[as.character(cats)]
  mg[is.na(mg)] <- "Stress Response"
  as.character(mg)
}

# ── Heatmap body colour scale ─────────────────────────────────────────────────
body_col <- colorRamp2(
  seq(-3, 3, length.out = 9),
  viridis(9, option = "viridis")
)

# ── Restrict a named palette to values actually present in 'values' ───────────
safe_colors <- function(values, palette) {
  present <- sort(unique(as.character(na.omit(values))))
  present <- present[present %in% names(palette)]
  palette[present]
}

# ── Aggregate KOs to pathway/category ────────────────────────────────────────
aggregate_heatmap <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g)
    rowSums(sub_mat[, groups == g, drop = FALSE]))
}

# ── Derive level vectors from ACTUAL data (not palette keys) -----------------
# Using sort(unique(...)) on the real data guarantees the factor levels always
# match the values that appear in meta_df regardless of capitalisation.
aquifers <- sort(unique(meta_df$Aquifer))
seasons  <- sort(unique(meta_df$Season))

# Validate palette keys cover the data; warn loudly if not.
missing_aq  <- setdiff(aquifers, names(PAL_AQUIFER))
missing_sea <- setdiff(seasons,  names(PAL_SEASON))
if (length(missing_aq)  > 0) warning("PAL_AQUIFER missing keys: ", paste(missing_aq,  collapse=", "), " -- update Section 1.")
if (length(missing_sea) > 0) warning("PAL_SEASON  missing keys: ", paste(missing_sea, collapse=", "), " -- update Section 1.")
cat("Aquifer levels in data:", paste(aquifers, collapse=", "), "\n")
cat("Season  levels in data:", paste(seasons,  collapse=", "), "\n")

# ── Main heatmap function ---------------------------------------------------

plot_complex_heatmap <- function(data_mat, meta_sub, top_n, feat_label,
                                 filename, meta_ko = NULL) {
  
  # Select top N most variable features
  feature_var <- apply(data_mat, 2, var)
  top_ids     <- names(sort(feature_var, decreasing = TRUE))[
    seq_len(min(top_n, ncol(data_mat)))]
  plot_mat    <- t(data_mat[, top_ids])   # features x samples
  
  # Row labels and category mapping
  if (!is.null(meta_ko) && feat_label == "Function") {
    fn <- meta_ko$Function[match(top_ids, meta_ko$ko)]
    fn <- ifelse(!is.na(fn) & nchar(trimws(fn)) > 0, fn, top_ids)
    fn <- ifelse(nchar(fn) > 55, paste0(substr(fn, 1, 52), "..."), fn)
    rownames(plot_mat) <- fn
    row_cats <- meta_ko$Category[match(top_ids, meta_ko$ko)]
    
  } else if (!is.null(meta_ko) && feat_label == "Pathway") {
    row_cats <- sapply(top_ids, function(p) {
      cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
      if (length(cx) == 0) return(NA)
      names(sort(table(cx), decreasing = TRUE))[1]
    })
  } else {
    row_cats <- rep(NA, nrow(plot_mat))
  }
  
  row_cats  <- ifelse(is.na(row_cats) | trimws(row_cats) == "",
                      "OTHERS", as.character(row_cats))
  row_major <- get_major_group(row_cats)
  row_split <- factor(row_major, levels = names(PAL_MAJOR))
  
  # Remove zero-variance samples
  sample_var   <- apply(plot_mat, 2, var)
  keep_samples <- intersect(colnames(plot_mat)[sample_var > 0],
                            rownames(meta_sub))
  plot_mat <- plot_mat[, keep_samples, drop = FALSE]
  meta_sub <- meta_sub[keep_samples, , drop = FALSE]
  cat("  Samples after variance filter:", ncol(plot_mat), "\n")
  
  if (ncol(plot_mat) < 2) {
    cat("  Skipping — not enough samples\n"); return(invisible(NULL))
  }
  
  # Column split: Aquifer x Season
  # Factor levels come from master palette — same order every time
  col_split <- factor(
    paste(meta_sub$Aquifer, meta_sub$Season, sep = "\n"),
    levels = c(
      paste(aquifers[1], seasons[1], sep = "\n"),
      paste(aquifers[1], seasons[2], sep = "\n"),
      paste(aquifers[2], seasons[1], sep = "\n"),
      paste(aquifers[2], seasons[2], sep = "\n")
    )
  )
  
  # Top annotation: Aquifer + Season (colours from master palettes)
  top_ann <- HeatmapAnnotation(
    Aquifer = meta_sub$Aquifer,
    Season  = meta_sub$Season,
    col     = list(
      Aquifer = safe_colors(meta_sub$Aquifer, PAL_AQUIFER),
      Season  = safe_colors(meta_sub$Season,  PAL_SEASON)
    ),
    show_annotation_name     = FALSE,
    show_legend              = TRUE,
    annotation_legend_param  = list(
      Aquifer = list(title = "Aquifer"),
      Season  = list(title = "Season")
    )
  )
  
  # Bottom annotation: Genus as text (no colour bar)
  bot_ann <- HeatmapAnnotation(
    Genus = anno_text(
      meta_sub$Genus,
      rot  = 90, just = "right",
      gp   = gpar(fontsize = 7, fontface = "bold")
    ),
    show_annotation_name = FALSE
  )
  
  # Left annotation: functional major group
  left_ann <- rowAnnotation(
    Group = row_split,
    col   = list(Group = PAL_MAJOR),
    show_annotation_name = FALSE,
    show_legend          = TRUE,
    width                = unit(3, "mm")
  )
  
  # Dynamic cell dimensions
  n_cols <- ncol(plot_mat); n_rows <- nrow(plot_mat)
  cell_w <- max(3, min(8,  120 / n_cols))
  cell_h <- max(4, min(10, 150 / n_rows))
  row_fs <- max(5, min(9, cell_h * 1.1))
  
  ht <- Heatmap(
    plot_mat,
    name              = "CLR",
    col               = body_col,
    top_annotation    = top_ann,
    bottom_annotation = bot_ann,
    left_annotation   = left_ann,
    row_split         = row_split,
    column_split      = col_split,
    cluster_rows             = TRUE,
    cluster_columns          = TRUE,
    cluster_row_slices       = FALSE,
    cluster_column_slices    = FALSE,
    show_row_dend            = FALSE,
    show_column_dend         = FALSE,
    show_column_names        = FALSE,
    show_row_names           = TRUE,
    width                    = unit(n_cols * cell_w, "mm"),
    height                   = unit(n_rows * cell_h, "mm"),
    row_names_gp             = gpar(fontsize = row_fs, fontface = "bold"),
    row_title_gp             = gpar(fontsize = 9,  fontface = "bold"),
    column_title_gp          = gpar(fontsize = 10, fontface = "bold"),
    border                   = TRUE,
    row_gap                  = unit(2, "mm"),
    column_gap               = unit(2, "mm"),
    heatmap_legend_param     = list(title         = "CLR value",
                                    legend_height  = unit(3, "cm"))
  )
  
  margin_w <- 5; margin_h <- 3.5
  pdf_w    <- (n_cols * cell_w) / 25.4 + margin_w
  pdf_h    <- (n_rows * cell_h) / 25.4 + margin_h
  pdf(filename, width = pdf_w, height = pdf_h)
  draw(ht, merge_legend = TRUE,
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       padding = unit(c(2, 2, 2, 2), "mm"))
  dev.off()
  cat("  Saved", filename,
      "(", round(pdf_w, 1), "x", round(pdf_h, 1), "inches)\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — RUN HEATMAPS
# ══════════════════════════════════════════════════════════════════════════════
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
  
  # Category
  cat("\n  Level: Category\n")
  cat_sub <- aggregate_heatmap(count_sub, "Category", meta_ko)
  plot_complex_heatmap(
    data_mat   = cat_sub,
    meta_sub   = meta_sub,
    top_n      = ncol(cat_sub),
    feat_label = "Category",
    filename   = paste0("heatmap_", subset_name, "_category.pdf")
  )
  
  # Pathway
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
  
  # Function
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

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6b — KEGG DOWNLOAD (Chapter 1)
# Downloads KO profiles for all Pseudomonas genomes from KEGG API.
# Set DOWNLOAD_KEGG <- TRUE the FIRST time you run this script, or whenever
# you want a fresh download.  After the files exist on disk, set it back to
# FALSE so the slow API calls are skipped on subsequent runs.
# ══════════════════════════════════════════════════════════════════════════════

DOWNLOAD_KEGG <- TRUE   # <-- set FALSE once the xlsx files exist

if (DOWNLOAD_KEGG) {
  cat("Fetching Pseudomonas genome list from KEGG...\n")
  kegg_list_url <- "https://rest.kegg.jp/list/organism"
  response      <- tryCatch(readLines(kegg_list_url), error = function(e) NULL)
  if (is.null(response)) stop("Could not reach KEGG API. Check your internet connection.")
  
  org_df <- do.call(rbind, lapply(strsplit(response, "\t"), function(x) {
    if (length(x) >= 3) data.frame(T_number=x[1], org_code=x[2], name=x[3], stringsAsFactors=FALSE)
    else NULL
  }))
  pseudo_df <- org_df[grepl("Pseudomonas", org_df$name, ignore.case=TRUE), ]
  cat("Pseudomonas genomes found:", nrow(pseudo_df), "\n")
  
  # Download KO profiles
  cat("Downloading KO profiles (this may take several minutes)...\n")
  ko_list <- list(); failed <- c(); n <- nrow(pseudo_df)
  for (i in seq_len(n)) {
    org <- pseudo_df$org_code[i]
    raw <- tryCatch(readLines(paste0("https://rest.kegg.jp/link/ko/", org), warn=FALSE), error=function(e) NULL)
    if (is.null(raw) || length(raw) == 0) { failed <- c(failed, org); next }
    ko_ids <- sub("ko:", "", sub(".*\t", "", raw))
    ko_ids <- ko_ids[grepl("^K\\d+$", ko_ids)]
    if (length(ko_ids) > 0) {
      kc <- as.data.frame(table(ko_ids)); names(kc) <- c("ko","count")
      kc$sample <- paste0(org, "_KEGG"); ko_list[[org]] <- kc
    }
    if (i %% 10 == 0) cat("  Downloaded", i, "/", n, "\n")
    Sys.sleep(0.3)
  }
  cat("Download complete:", length(ko_list), "genomes,", length(failed), "failed\n")
  
  # Fetch metadata
  cat("Fetching genome metadata...\n")
  clinical_kw <- "clinical|hospital|patient|blood|lung|infection|wound|human|medical|sputum|urine|burn|nosocomial|pathogen|virulence"
  meta_list   <- list()
  for (i in seq_along(names(ko_list))) {
    org   <- names(ko_list)[i]
    t_num <- pseudo_df$T_number[pseudo_df$org_code == org]
    raw   <- tryCatch(readLines(paste0("https://rest.kegg.jp/get/genome:", t_num), warn=FALSE), error=function(e) NULL)
    if (is.null(raw)) next
    gf <- function(field) { l <- raw[grepl(paste0("^",field), raw)]; if (!length(l)) return(NA); trimws(sub(paste0("^",field,"\\s+"),"",l[1])) }
    meta_list[[org]] <- data.frame(sample=paste0(org,"_KEGG"), org_code=org,
                                   organism=pseudo_df$name[pseudo_df$org_code==org],
                                   definition=gf("DEFINITION"), comment=gf("COMMENT"), stringsAsFactors=FALSE)
    if (i %% 20 == 0) cat("  Metadata:", i, "/", length(ko_list), "\n")
    Sys.sleep(0.3)
  }
  meta_df_kegg <- dplyr::bind_rows(meta_list)
  
  # Map habitats, filter
  meta_df_kegg <- meta_df_kegg %>%
    mutate(
      Species = stringr::str_extract(organism, "^\\S+\\s+\\S+"),
      text    = paste(definition, comment),
      Habitat = dplyr::case_when(
        grepl(clinical_kw, text, ignore.case=TRUE) ~ "clinical",
        grepl("soil|rhizosphere|rhizo|plant|root|sediment|compost|agricultural|forest|leaf|phyllosphere", text, ignore.case=TRUE) ~ "soil/rhizosphere",
        grepl("water|aquatic|lake|river|stream|marine|ocean|sea|groundwater|aquifer|spring|freshwater|subsurface", text, ignore.case=TRUE) ~ "water/aquifer",
        grepl("air|atmosphere|aerosol|indoor", text, ignore.case=TRUE) ~ "air",
        TRUE ~ "other/unknown"
      ),
      Source = "KEGG_isolate", Season = NA_character_
    ) %>% select(-text)
  
  cat("Habitat distribution BEFORE filtering:\n"); print(table(meta_df_kegg$Habitat))
  meta_df_kegg <- meta_df_kegg %>% filter(!Habitat %in% c("clinical","air","other/unknown"))
  ko_list      <- ko_list[names(ko_list) %in% meta_df_kegg$org_code]
  cat("Habitat distribution AFTER filtering:\n");  print(table(meta_df_kegg$Habitat))
  
  # Build and save KO matrix
  kegg_matrix <- dplyr::bind_rows(ko_list) %>%
    tidyr::pivot_wider(names_from=sample, values_from=count, values_fill=0)
  writexl::write_xlsx(list(KO_matrix=kegg_matrix),  "KEGG_pseudomonas_KO_matrix.xlsx")
  writexl::write_xlsx(list(metadata=meta_df_kegg),  "KEGG_pseudomonas_metadata.xlsx")
  cat("Saved KEGG_pseudomonas_KO_matrix.xlsx and KEGG_pseudomonas_metadata.xlsx\n")
  cat("Set DOWNLOAD_KEGG <- FALSE to skip this step next time.\n")
  
} else {
  if (!file.exists("KEGG_pseudomonas_KO_matrix.xlsx") || !file.exists("KEGG_pseudomonas_metadata.xlsx")) {
    stop("KEGG files not found. Set DOWNLOAD_KEGG <- TRUE and re-run to download them.")
  }
  cat("KEGG files found on disk, skipping download.\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6c — CO HEATMAP WITH NESTED PAIR GROUPING (Chapter 2)
#
# Samples grouped first by Aquifer × Season (outer split, large gap),
# then by co-occurring group within each community block (inner split,
# small gap) so all members of the same group appear side by side.
# Only groups with >= 2 genomes are included.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 6c: Co heatmap with nested pair grouping ===\n")

co_samp     <- rownames(meta_df)[meta_df$Source == "co"]
meta_co_ht  <- meta_df[co_samp, ]
count_co_ht <- count_mat[co_samp, ]

# ── Keep only groups with at least 2 genomes ──────────────────────────────────
pair_sizes_co  <- table(meta_co_ht$pair_id)
complete_pairs <- names(pair_sizes_co[pair_sizes_co >= 2])
singletons     <- names(pair_sizes_co[pair_sizes_co < 2])

if (length(singletons) > 0)
  cat("Excluding", length(singletons), "singleton(s):",
      paste(singletons, collapse = ", "), "\n")
cat("Groups retained (n >= 2):", length(complete_pairs), "\n")
print(sort(pair_sizes_co[complete_pairs], decreasing = TRUE))

keep_complete  <- rownames(meta_co_ht)[meta_co_ht$pair_id %in% complete_pairs]
meta_co_ht     <- meta_co_ht[keep_complete, ]
count_co_ht    <- count_co_ht[keep_complete, ]

# ── Aggregate to pathway level, top 30 most variable ─────────────────────────
path_co_ht  <- aggregate_heatmap(count_co_ht, "Pathway", meta_ko)
feat_var_co <- apply(path_co_ht, 2, var)
top30_co    <- names(sort(feat_var_co, decreasing = TRUE))[1:min(30, ncol(path_co_ht))]
plot_mat_co <- t(path_co_ht[, top30_co])   # pathways × samples

# ── Remove zero-variance samples ──────────────────────────────────────────────
sv_co       <- apply(plot_mat_co, 2, var)
keep_co     <- intersect(names(sv_co[sv_co > 0]), rownames(meta_co_ht))
plot_mat_co <- plot_mat_co[, keep_co, drop = FALSE]
meta_co_ht  <- meta_co_ht[keep_co, ]
cat("Co samples after variance filter:", ncol(plot_mat_co), "\n")

# ── Row functional group ──────────────────────────────────────────────────────
path_cats_co <- sapply(top30_co, function(p) {
  cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_co[is.na(path_cats_co) | path_cats_co == ""] <- "OTHERS"
row_major_co <- cat_to_major[path_cats_co]
row_major_co[is.na(row_major_co)] <- "Stress Response"
row_split_co <- factor(row_major_co, levels = names(PAL_MAJOR))

# ── Nested column split: Community (outer) → Group (inner) ───────────────────
# When column_split is a data frame, ComplexHeatmap creates one slice per
# unique Community × Group combination. column_gap therefore needs a vector
# of length = (n_unique_combinations − 1), not length 2.
community_label <- factor(
  paste(meta_co_ht$Aquifer, meta_co_ht$Season, sep = "\n"),
  levels = c(
    paste(aquifers[1], seasons[1], sep = "\n"),
    paste(aquifers[1], seasons[2], sep = "\n"),
    paste(aquifers[2], seasons[1], sep = "\n"),
    paste(aquifers[2], seasons[2], sep = "\n")
  )
)

col_split_nested <- data.frame(
  Community = community_label,
  Group     = factor(meta_co_ht$pair_id)
)

# Derive the slice order as ComplexHeatmap will arrange them:
# sorted by Community factor level, then Group within each block.
slice_order <- col_split_nested %>%
  mutate(col_idx = seq_len(nrow(.))) %>%
  arrange(Community, Group) %>%
  select(Community, Group) %>%
  distinct()

n_slices <- nrow(slice_order)
cat("Unique column slices:", n_slices, "\n")
print(slice_order)

# Build gap vector of length (n_slices - 1):
#   5 mm where Community changes between consecutive slices (outer boundary)
#   1 mm where only Group changes within the same community (inner boundary)
gap_mm <- sapply(2:n_slices, function(i) {
  if (as.character(slice_order$Community[i]) !=
      as.character(slice_order$Community[i - 1])) 5 else 1
})
col_gap_units <- unit(gap_mm, "mm")
cat("Gap vector (mm):", gap_mm, "\n")

# ── Annotations ───────────────────────────────────────────────────────────────
top_ann_co <- HeatmapAnnotation(
  Aquifer = meta_co_ht$Aquifer,
  Season  = meta_co_ht$Season,
  col     = list(
    Aquifer = safe_colors(meta_co_ht$Aquifer, PAL_AQUIFER),
    Season  = safe_colors(meta_co_ht$Season,  PAL_SEASON)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_co <- HeatmapAnnotation(
  Genus = anno_text(
    meta_co_ht$Genus, rot = 90, just = "right",
    gp = gpar(fontsize = 7, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_co <- rowAnnotation(
  Group = row_split_co,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

# ── Dynamic cell sizing ───────────────────────────────────────────────────────
n_c_co <- ncol(plot_mat_co); n_r_co <- nrow(plot_mat_co)
c_w_co <- max(4, min(10, 120 / n_c_co))
c_h_co <- max(4, min(10, 150 / n_r_co))

# ── Build heatmap ─────────────────────────────────────────────────────────────
ht_co_nested <- Heatmap(
  plot_mat_co,
  name              = "CLR",
  col               = body_col,
  top_annotation    = top_ann_co,
  bottom_annotation = bot_ann_co,
  left_annotation   = left_ann_co,
  row_split         = row_split_co,
  column_split      = col_split_nested,
  cluster_rows             = TRUE,
  cluster_columns          = TRUE,
  cluster_row_slices       = FALSE,
  cluster_column_slices    = FALSE,
  show_row_dend            = FALSE,
  show_column_dend         = FALSE,
  show_column_names        = FALSE,
  show_row_names           = TRUE,
  width                    = unit(n_c_co * c_w_co, "mm"),
  height                   = unit(n_r_co * c_h_co, "mm"),
  column_gap      = col_gap_units,
  row_gap         = unit(2, "mm"),
  row_names_gp    = gpar(fontsize = max(5, min(9, c_h_co * 1.1)),
                         fontface = "bold"),
  row_title_gp    = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  border          = TRUE,
  heatmap_legend_param = list(title        = "CLR value",
                              legend_height = unit(3, "cm"))
)

# ── Save ──────────────────────────────────────────────────────────────────────
pdf_w_co <- (n_c_co * c_w_co) / 25.4 + 5
pdf_h_co <- (n_r_co * c_h_co) / 25.4 + 3.5
pdf("heatmap_co_pathway_paired.pdf", width = pdf_w_co, height = pdf_h_co)
draw(ht_co_nested,
     merge_legend           = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding                = unit(c(2, 2, 2, 2), "mm"))
dev.off()
cat("Saved heatmap_co_pathway_paired.pdf (",
    round(pdf_w_co, 1), "x", round(pdf_h_co, 1), "inches)\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — KEGG ANALYSIS (Chapter 1)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Starting KEGG comparison analysis ===\n")

# ── Load your Pseudomonas data ─────────────────────────────────────────────────
taxo        <- read_excel("Taxonomy_Pseudomonas.xlsx")
raw_mat_full <- read_excel("KO_matrix_full.xlsx")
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

# Map renamed sample IDs back to raw column names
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

# Join species taxonomy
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

# ── Load KEGG data ─────────────────────────────────────────────────────────────
kegg_mat  <- read_excel("KEGG_pseudomonas_KO_matrix.xlsx")
kegg_meta <- read_excel("KEGG_pseudomonas_metadata.xlsx")

kegg_raw           <- t(as.matrix(kegg_mat[, -1]))
colnames(kegg_raw) <- kegg_mat$ko
rownames(kegg_raw) <- names(kegg_mat)[-1]

cat("\nKEGG Pseudomonas samples:", nrow(kegg_raw), "\n")
cat("Habitat distribution:\n")
print(table(kegg_meta$Habitat))

# ── Align KO columns ───────────────────────────────────────────────────────────
shared_kos <- intersect(colnames(your_raw), colnames(kegg_raw))
cat("\nKOs in your data:  ", ncol(your_raw))
cat("\nKOs in KEGG data:  ", ncol(kegg_raw))
cat("\nShared KOs:        ", length(shared_kos), "\n")
your_raw <- your_raw[, shared_kos]
kegg_raw <- kegg_raw[, shared_kos]

# ── Unified metadata ───────────────────────────────────────────────────────────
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

# ── Filter: keep only true Pseudomonas genus ───────────────────────────────────
# Halopseudomonas, Ectopseudomonas, Thiopseudomonas, Metapseudomonas, and
# Rhodopseudomonas are still listed under the Pseudomonas umbrella in KEGG but
# have been reclassified into separate genera in modern taxonomy. They are
# phylogenetically and functionally divergent enough to act as extreme outliers
# in ordination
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

# ── CLR normalisation (together) ──────────────────────────────────────────────
combined_raw <- rbind(your_raw, kegg_raw)

clr_transform <- function(mat) {
  mat <- mat + 1
  t(apply(mat, 1, function(x) log(x / exp(mean(log(x))))))
}

combined_clr <- clr_transform(combined_raw)
cat("\nCLR applied:", nrow(combined_clr), "samples x",
    ncol(combined_clr), "KOs\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 8 — PERMANOVA (Chapter 1)
# ══════════════════════════════════════════════════════════════════════════════

d <- dist(combined_clr, method = "euclidean")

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

# Within-species PERMANOVA (Mine vs KEGG for species in both datasets)
cat("\n── Within-species PERMANOVA (Mine vs KEGG) ──\n")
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

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 9 — KEGG PCA PLOTS (Chapter 1)
# Replaces metaMDS(combined_clr, ...).
# scores_df is rebuilt here with PC1/PC2; Section 13 depends on it.
# ══════════════════════════════════════════════════════════════════════════════
cat("\nRunning KEGG PCA...\n")
pca_kegg <- prcomp(combined_clr, center = TRUE, scale. = FALSE)
var_kegg <- summary(pca_kegg)$importance[2, 1:2] * 100
cat("PC1:", round(var_kegg[1], 1), "%  |  PC2:", round(var_kegg[2], 1), "%\n")

scores_df        <- as.data.frame(pca_kegg$x[, 1:2])
scores_df$sample <- rownames(scores_df)
scores_df        <- left_join(scores_df, meta_combined, by = "sample")

# ── Helper: KEGG PCA plot ─────────────────────────────────────────────────────
save_kegg_pca <- function(color_by, palette, filename) {
  p <- ggplot(scores_df,
              aes(x = PC1, y = PC2, color = .data[[color_by]])) +  # shape removed here
    geom_point(aes(shape = Dataset), size = 3, alpha = 0.85) +     # shape only here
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

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 10 — KEGG PATHWAY HEATMAP (Chapter 1)
# ══════════════════════════════════════════════════════════════════════════════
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

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 11 — AQUIFER vs SOIL PERMANOVA (Chapter 1)
# ══════════════════════════════════════════════════════════════════════════════
hab_samples <- meta_combined$sample[
  meta_combined$Habitat %in% c("aquifer", "soil/rhizosphere")]
meta_hab    <- meta_combined[hab_samples, ]
d_mat       <- as.matrix(d)
d_hab       <- as.dist(d_mat[hab_samples, hab_samples])

cat("\nGroup sizes:\n"); print(table(meta_hab$Habitat))

bd_hab <- betadisper(d_hab, meta_hab$Habitat)
pt_hab <- permutest(bd_hab, permutations = 999)
cat("Betadisper [aquifer vs soil/rhizosphere]: p =",
    round(pt_hab$tab$`Pr(>F)`[1], 4),
    ifelse(pt_hab$tab$`Pr(>F)`[1] > 0.05, "(met)", "(VIOLATED)"), "\n")

res_hab <- adonis2(d_hab ~ Species + Habitat,
                   data         = meta_hab,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(res_hab)
write.csv(as.data.frame(res_hab), "permanova_aquifer_vs_soil.csv")
cat("Saved permanova_aquifer_vs_soil.csv\n")

# ── Robustness check: Habitat effect without Species covariate ────────────────
# If the Habitat signal holds in a covariate-free model, it strengthens the
# argument that aquifer isolates are genuinely functionally distinct from
# soil/rhizosphere strains — not an artefact of species composition control.
cat("\n── Robustness check: Habitat-only PERMANOVA (no Species covariate) ──\n")

res_hab_simple <- adonis2(d_hab ~ Habitat,
                          data         = meta_hab,
                          permutations = 999,
                          by           = "margin",
                          na.action    = na.omit)
print(res_hab_simple)
write.csv(as.data.frame(res_hab_simple), "permanova_habitat_only.csv")
cat("Saved permanova_habitat_only.csv\n")

# Interpret automatically so the console output is self-explanatory
r2_full   <- round(as.data.frame(res_hab)["Habitat",    "R2"], 4)
r2_simple <- round(as.data.frame(res_hab_simple)["Habitat", "R2"], 4)
p_simple  <- as.data.frame(res_hab_simple)["Habitat", "Pr(>F)"]

cat("\n  Full model   (Species + Habitat) — Habitat R² =", r2_full,
    "  p =", as.data.frame(res_hab)["Habitat", "Pr(>F)"], "\n")
cat("  Simple model (Habitat only)       — Habitat R² =", r2_simple,
    "  p =", p_simple, "\n")

if (!is.na(p_simple) && p_simple <= 0.05) {
  cat("  Habitat effect is significant in BOTH models.",
      "The result is robust — species composition does not explain away",
      "the habitat signal.\n")
} else {
  cat("  Habitat effect is NOT significant without the Species covariate.",
      "The signal depends on controlling for species composition.\n")
}


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 11b — AQUIFER-ONLY COMPARISON (Mine vs KEGG)
# Subsets to aquifer samples only from both datasets, then compares your
# isolates directly against KEGG aquifer reference genomes with habitat held
# constant by design. Focal variable = Dataset (Mine vs KEGG).
# Includes: PERMANOVA + betadisper, PCA coloured by Dataset/Species, heatmap.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 11b: Aquifer-only comparison (Mine vs KEGG) ===\n")

# ── Subset to aquifer samples only ────────────────────────────────────────────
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

# ── PERMANOVA: Dataset effect within aquifer, controlling for Species ────────── #
cat("\n── PERMANOVA: Mine vs KEGG (aquifer only) ──\n")
d_aq <- dist(clr_aq_only, method = "euclidean")

# Betadisper checks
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
}
test_bd_aq(meta_aq_only$Dataset, "Dataset")
test_bd_aq(meta_aq_only$Species, "Species")

# PERMANOVA: Species covariate + Dataset focal variable
perm_aq <- adonis2(d_aq ~ Species + Dataset,
                   data         = meta_aq_only,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(perm_aq)
write.csv(as.data.frame(perm_aq), "permanova_aquifer_mine_vs_kegg.csv")
cat("Saved permanova_aquifer_mine_vs_kegg.csv\n")

# Robustness: Dataset-only model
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
cat("\n  Full model   (Species + Dataset) — Dataset R² =", r2_full_aq,
    "  p =", p_full_aq, "\n")
cat("  Simple model (Dataset only)       — Dataset R² =", r2_simp_aq,
    "  p =", p_simp_aq, "\n")

# ── Robust centroid test: PCoA + Hotelling T² (dispersion-robust) ───────────── #
# The test is run: (a) Mine vs KEGG pooled, (b) per species with >= 4 samples
# in both groups for a species-controlled version.
cat("\n── Robust centroid test: PCoA + Hotelling T² ──\n")

# Run PCoA on the aquifer-only euclidean distance matrix
# Request enough axes to comfortably exceed the 80% variance threshold,
# then trim to exactly what's needed. Cap at n-1 (max possible from cmdscale).
max_k     <- min(nrow(meta_aq_only) - 1, 30)
pcoa_aq   <- cmdscale(d_aq, k = max_k, eig = TRUE)
eigenvals <- pcoa_aq$eig
eigenvals <- eigenvals[eigenvals > 0]
var_exp   <- cumsum(eigenvals) / sum(eigenvals)
n_axes    <- max(2, which(var_exp >= 0.80)[1])
# Safety cap: never request more axes than cmdscale actually returned
n_axes    <- min(n_axes, ncol(pcoa_aq$points))
cat("  PCoA axes retained (>= 80% variance):", n_axes,
    "(", round(var_exp[n_axes] * 100, 1), "% explained)\n")
pcoa_scores <- as.data.frame(pcoa_aq$points[, 1:n_axes])
pcoa_scores$sample  <- rownames(pcoa_scores)
pcoa_scores$Dataset <- meta_aq_only$Dataset
pcoa_scores$Species <- meta_aq_only$Species

# Hotelling T² 
# (a) Overall Mine vs KEGG aquifer
mat_mine <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "Mine",
                                  paste0("V", 1:n_axes)])
mat_kegg <- as.matrix(pcoa_scores[pcoa_scores$Dataset == "KEGG",
                                  paste0("V", 1:n_axes)])

ht_overall <- hotelling_perm(mat_mine, mat_kegg)
cat("\n  Overall Mine vs KEGG aquifer:\n")
cat("    T² =", ht_overall$T2,
    "| p =", ht_overall$p,
    "| n_Mine =", ht_overall$n_a,
    "| n_KEGG =", ht_overall$n_b, "\n")

# (b) Per species with >= 4 samples in both groups
# Minimum 5 samples per group required — below this, n < p makes the
# covariance matrix singular and T² explodes to nonsensical values.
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
    # Cap axes so dimensions never exceed floor(n_total / 3)
    # This prevents singular covariance matrices with small n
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
    cat("    ", sp, ": T² =", res$T2,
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
cat("  Note: Hotelling T² tests centroid separation only, robust to unequal\n")
cat("  within-group dispersions unlike PERMANOVA.\n")

# ── PCA : aquifer only ───────────────────────────────────────────────────────── #
cat("\nRunning aquifer-only PCA...\n")
pca_aq   <- prcomp(clr_aq_only, center = TRUE, scale. = FALSE)
var_aq   <- summary(pca_aq)$importance[2, 1:2] * 100
cat("PC1:", round(var_aq[1], 1), "%  |  PC2:", round(var_aq[2], 1), "%\n")

scores_aq        <- as.data.frame(pca_aq$x[, 1:2])
scores_aq$sample <- rownames(scores_aq)
scores_aq        <- left_join(scores_aq, meta_aq_only, by = "sample")

# Helper for aquifer-only PCA plots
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

# Species plot — coloured by species, shaped by Source (3 shapes)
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

cat("\n=== Section 11b PCA plots complete ===\n")
cat("  PCA_aquifer_only_dataset.pdf\n")
cat("  PCA_aquifer_only_source.pdf\n")
cat("  PCA_aquifer_only_species.pdf\n")

# ── Heatmap: aquifer only, split Mine vs KEGG ─────────────────────────────────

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

# Row functional group assignment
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

# Column split: Mine vs KEGG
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

cat("\n=== Section 11b complete ===\n")
cat("  heatmap_aquifer_only.pdf\n")
cat("  permanova_aquifer_mine_vs_kegg.csv\n")
cat("  permanova_aquifer_dataset_only.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 11c — SIMPER (Chapter 1)
# Identifies which pathways drive multivariate differences between groups.
# Requires: path_mat_kegg (Section 10), aq_only_samples (Section 11b).
# All three comparisons run on the full pathway matrix (not just top 30).
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 11c: SIMPER analyses (Chapter 1) ===\n")

# path_mat_kegg is samples × pathways — correct orientation for simper()
# Re-align metadata to match the rows of path_mat_kegg
simper_meta <- meta_combined[rownames(path_mat_kegg), ]

# ── Helper: run SIMPER, print top 20, save CSV ─────────────────────────────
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
    # Sort by contribution (average), print top 20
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

# ── 1. Mine vs KEGG — all habitats combined ────────────────────────────────
run_simper_ch1(
  mat          = path_mat_kegg,
  grouping     = simper_meta$Dataset,
  label        = "Mine vs KEGG (all habitats)",
  filename_tag = "dataset_allhabitats"
)

# ── 2. Aquifer vs Soil/rhizosphere — all samples ───────────────────────────
hab_mask <- simper_meta$Habitat %in% c("aquifer", "soil/rhizosphere")
run_simper_ch1(
  mat          = path_mat_kegg[hab_mask, ],
  grouping     = simper_meta$Habitat[hab_mask],
  label        = "Aquifer vs Soil/rhizosphere",
  filename_tag = "habitat"
)

# ── 3. Mine vs KEGG — aquifer only ─────────────────────────────────────────
aq_in_simper  <- intersect(aq_only_samples, rownames(path_mat_kegg))
meta_aq_simper <- simper_meta[aq_in_simper, ]
run_simper_ch1(
  mat          = path_mat_kegg[aq_in_simper, ],
  grouping     = meta_aq_simper$Dataset,
  label        = "Mine vs KEGG (aquifer only)",
  filename_tag = "dataset_aquiferonly"
)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 12 — K-MEANS HEATMAP (Chapter 1)
# ══════════════════════════════════════════════════════════════════════════════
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

# Elbow method — columns (samples)
set.seed(42)
max_k_col  <- min(10, ncol(plot_mat_aq) - 1)
wss_col    <- sapply(1:max_k_col, function(k)
  kmeans(t(plot_mat_aq), centers = k, nstart = 25, iter.max = 100)$tot.withinss)
k_col      <- max(2, min(which.min(diff(wss_col)) + 1, 6))
cat("Optimal k for columns:", k_col, "\n")

# Elbow method — rows (pathways)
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

# Row split by major group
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

# Annotations — use PAL_HABITAT and PAL_DATASET from master palette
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

# ── PERMANOVA: K-means cluster effect ─────────────────────────────────────────
cat("\n── PERMANOVA: K-means cluster effect ──\n")

# Build metadata for the aquifer+soil subset used in the heatmap
meta_km <- meta_aq_soil[keep_aq, ]
meta_km$KM_cluster <- as.character(col_km_cluster)

# Subset the full distance matrix to these samples
d_mat_full <- as.matrix(d)
d_km       <- as.dist(d_mat_full[keep_aq, keep_aq])

# Betadisper: check homogeneity of dispersions between C1 and C2
bd_km <- betadisper(d_km, meta_km$KM_cluster)
pt_km <- permutest(bd_km, permutations = 999)
cat("  Betadisper [K-means cluster]: p =",
    round(pt_km$tab$`Pr(>F)`[1], 4),
    ifelse(pt_km$tab$`Pr(>F)`[1] > 0.05, "(met)", "(VIOLATED)"), "\n")

# PERMANOVA: K-means cluster as sole predictor
perm_km <- adonis2(d_km ~ KM_cluster,
                   data         = meta_km,
                   permutations = 999,
                   by           = "margin",
                   na.action    = na.omit)
print(perm_km)
write.csv(as.data.frame(perm_km), "permanova_kmeans_clusters.csv")
cat("Saved permanova_kmeans_clusters.csv\n")

# PERMANOVA: K-means + Habitat (controlled model)
perm_km_hab <- adonis2(d_km ~ Habitat + KM_cluster,
                       data         = meta_km,
                       permutations = 999,
                       by           = "margin",
                       na.action    = na.omit)
print(perm_km_hab)
write.csv(as.data.frame(perm_km_hab), "permanova_kmeans_habitat_controlled.csv")
cat("Saved permanova_kmeans_habitat_controlled.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 12b — SIMPER on k-means clusters (Chapter 1)
# Identifies which pathways define C1 vs C2.
# Requirements: path_mat_aq, keep_aq, col_km_cluster (all defined in Section 12)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 12b: SIMPER on k-means clusters ===\n")

# SIMPER matrix: samples x all pathways (not restricted to top 30)
# path_mat_aq contains all aq_soil samples x all pathways
# Restrict to samples retained after variance filter (keep_aq)
simper_km_mat <- path_mat_aq[keep_aq, ]
simper_km_grp <- col_km_cluster   # named in the same order as keep_aq

cat("Matrix dimensions:", nrow(simper_km_mat), "samples x",
    ncol(simper_km_mat), "pathways\n")
cat("Cluster distribution:\n")
print(table(simper_km_grp))
cat("Habitat x Cluster cross-table:\n")
print(table(meta_aq_soil$Habitat, simper_km_grp))

# ── SIMPER ────────────────────────────────────────────────────────────────────
sim_km <- simper(simper_km_mat, simper_km_grp, permutations = 999)
sm_km  <- summary(sim_km)

for (comp in names(sm_km)) {
  df             <- as.data.frame(sm_km[[comp]])
  df$pathway     <- rownames(df)
  df$comparison  <- comp
  df$significant <- ifelse(!is.na(df$p) & df$p < 0.05, "YES", "no")
  
  # Direction: ava = mean of group 1 (alphabetical), avb = mean of group 2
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
  
  # Console summary: significant pathways only
  sig <- df[df$significant == "YES", ]
  cat("\nSignificant pathways (p < 0.05):", nrow(sig), "\n")
  if (nrow(sig) > 0) {
    cat("  Enriched in", grp_names[1], ":",
        sum(sig$direction == paste0("higher in ", grp_names[1])), "\n")
    cat("  Enriched in", grp_names[2], ":",
        sum(sig$direction == paste0("higher in ", grp_names[2])), "\n")
    cat("Top 10 significant:\n")
    print(head(sig[, c("pathway", "average", "cumsum", "p", "direction")], 10))
  }
}

cat("\n=== Section 12b complete ===\n")
cat("  Output file: simper_kmeans_C1_C2.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 13 — K-MEANS PCA (Chapter 1)
# Uses scores_df (PC1/PC2) built in Section 9 and col_km_cluster / keep_aq
# from Section 12 — both already in your environment.
# var_kegg is also already available from Section 9.
# ══════════════════════════════════════════════════════════════════════════════
scores_km            <- scores_df %>% filter(sample %in% keep_aq)
scores_km$KM_cluster <- col_km_cluster[match(scores_km$sample, keep_aq)]

p_km <- ggplot(scores_km, aes(x = PC1, y = PC2)) +
  # Points: Habitat (fill) + Dataset (shape, fillable)
  geom_point(aes(fill = Habitat, shape = Dataset),
             size = 3, alpha = 0.9, stroke = 1, color = "black") +
  # Ellipses: k-means clusters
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


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 14 — WITHIN-SPECIES HEATMAP + WILCOXON TEST
# Pathway-level heatmap for P. putida and P. fluorescens split by Dataset
# (aquifer isolates vs KEGG reference genomes of the same species).
# Per-pathway Wilcoxon rank-sum test (Mine vs KEGG) with BH FDR correction.
# Rationale: non-parametric test appropriate for small n; BH controls false
# discovery rate across the 30 pathways tested simultaneously.
# Significant pathways marked directly on row labels: * FDR<0.05  ** FDR<0.01
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Within-species heatmap + Wilcoxon tests ===\n")

target_species <- c("Pseudomonas putida", "Pseudomonas fluorescens")

for (sp in target_species) {
  
  cat("\n-- Species:", sp, "--\n")
  
  # Subset samples for this species
  sp_samples <- meta_combined$sample[
    !is.na(meta_combined$Species) & meta_combined$Species == sp]
  if (length(sp_samples) < 4) { cat("  Too few samples, skipping.\n"); next }
  
  sp_meta <- meta_combined[sp_samples, ]
  sp_clr  <- combined_clr[sp_samples,
                          intersect(colnames(combined_clr), meta_ko_aligned$ko)]
  cat("  Mine:", sum(sp_meta$Dataset == "Mine"),
      "| KEGG:", sum(sp_meta$Dataset == "KEGG"), "\n")
  
  # Aggregate to pathway level, top 30 most variable
  sp_path  <- aggregate_by_pathway_kegg(sp_clr, meta_ko_aligned)
  feat_var <- apply(sp_path, 2, var)
  top30    <- names(sort(feat_var, decreasing = TRUE))[1:min(30, ncol(sp_path))]
  plot_mat <- t(sp_path[, top30])
  
  # Remove zero-variance samples
  sv       <- apply(plot_mat, 2, var)
  keep_sp  <- intersect(names(sv[sv > 0]), rownames(sp_meta))
  plot_mat <- plot_mat[, keep_sp, drop = FALSE]
  sp_meta_f <- sp_meta[keep_sp, ]
  cat("  Samples after variance filter:", ncol(plot_mat), "\n")
  if (ncol(plot_mat) < 4) { cat("  Skipping.\n"); next }
  
  # Wilcoxon rank-sum test per pathway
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
  
  # Report significant pathways to console
  sig <- wilcox_df[!is.na(wilcox_df$p_adj_BH) & wilcox_df$p_adj_BH < 0.05, ]
  cat("  Significant pathways (FDR < 0.05):", nrow(sig), "\n")
  if (nrow(sig) > 0)
    print(sig[order(sig$p_adj_BH), c("Pathway", "p_adj_BH", "direction")])
  
  # Mark significant pathways on row labels
  row_labels <- sapply(top30, function(pw) {
    p <- wilcox_df$p_adj_BH[wilcox_df$Pathway == pw]
    if (length(p) == 0 || is.na(p)) return(pw)
    if (p < 0.01) return(paste0(pw, " **"))
    if (p < 0.05) return(paste0(pw, " *"))
    return(pw)
  })
  rownames(plot_mat) <- row_labels
  
  # Row split by major functional group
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
  
  # Column split by Dataset
  col_split_sp <- factor(sp_meta_f$Dataset, levels = c("Mine", "KEGG"))
  
  # Annotations
  # Habitat is the ecologically relevant variable for this comparison:
  # "aquifer" for your isolates, actual KEGG habitat for reference genomes.
  # Season shown as bottom text for your isolates only (NA for KEGG).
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
  
  # Dynamic cell sizing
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
  grid.text(paste0(sp, " — Aquifer isolates vs KEGG reference genomes"),
            x = 0.5, y = 0.99, just = c("centre", "top"),
            gp = gpar(fontsize = 11, fontface = "bold"))
  grid.text("* FDR < 0.05   ** FDR < 0.01   (Wilcoxon rank-sum, BH correction)",
            x = 0.01, y = 0.01, just = c("left", "bottom"),
            gp = gpar(fontsize = 7, col = "grey40"))
  dev.off()
  cat("  Saved", out_file, "(", round(pdf_w_sp,1), "x", round(pdf_h_sp,1), "inches)\n")
}

cat("\n=== Within-species analysis complete ===\n")
cat("  heatmap_within_species_Pseudomonas_putida.pdf\n")
cat("  heatmap_within_species_Pseudomonas_fluorescens.pdf\n")
cat("  wilcoxon_pathways_Pseudomonas_putida.csv\n")
cat("  wilcoxon_pathways_Pseudomonas_fluorescens.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 15 — FUNCTIONAL COMPLEMENTARITY TEST (Chapter 2)
#
# Test (A) — Global: within-group mean pairwise Spearman rho
#   Tests whether co-occurring genomes are more functionally dissimilar
#   than random groupings from the same community.
#   Interpretation accounts for BOTH significance AND direction of rho:
#     rho < 0 + p sig → true complementarity (anti-correlated)
#     rho > 0 but < null + p sig → functional niche partitioning
#     rho > null + p sig → functional redundancy
#
# Test (B) — Per-pathway: within-group SD permutation test
#   For each pathway, computes mean within-group SD across all groups.
#   Tests whether this is higher than expected from random groupings.
#   High within-group SD = co-occurring genomes differ more for that
#   pathway than chance → pathway is a site of functional differentiation.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 16: Functional complementarity ===\n")

# ── Subset: co-occurring genomes, groups with >= 2 members ───────────────────
co_s       <- rownames(meta_df)[meta_df$Source == "co"]
meta_comp  <- meta_df[co_s, ]
count_comp <- count_mat[co_s, ]

pair_sizes  <- table(meta_comp$pair_id)
valid_pairs <- names(pair_sizes[pair_sizes >= 2])
singletons  <- names(pair_sizes[pair_sizes < 2])

if (length(singletons) > 0)
  cat("Excluding", length(singletons), "singleton(s):",
      paste(singletons, collapse = ", "), "\n")
cat("Groups retained (n >= 2):", length(valid_pairs), "\n")
print(sort(pair_sizes[valid_pairs], decreasing = TRUE))

meta_comp  <- meta_comp[meta_comp$pair_id %in% valid_pairs, ]
count_comp <- count_comp[rownames(meta_comp), ]

# ── Aggregate to pathway level ────────────────────────────────────────────────
path_comp <- aggregate_by(count_comp, "Pathway", meta_ko)

# ── Pathway name cleaning + deduplication ────────────────────────────────────
# MUST happen before obs_sd and perm_sd_mat are computed — otherwise
# indices into those arrays will be wrong after names are removed.
# trimws() catches "Transporters " vs "Transporters" type near-duplicates.
colnames(path_comp) <- trimws(colnames(path_comp))
pathway_names       <- colnames(path_comp)

dup_pathways <- pathway_names[duplicated(pathway_names)]
if (length(dup_pathways) > 0) {
  cat("WARNING: duplicate pathway names after trimming — deduplicating:\n")
  print(dup_pathways)
  pathway_names <- pathway_names[!duplicated(pathway_names)]
  path_comp     <- path_comp[, pathway_names, drop = FALSE]
  cat("Pathways after deduplication:", length(pathway_names), "\n")
} else {
  cat("No duplicate pathway names found.\n")
}

cat("Pathways:", length(pathway_names), "| Samples:", nrow(path_comp), "\n\n")

community <- paste(meta_comp$Aquifer, meta_comp$Season)

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

# ── Mean pairwise Spearman rho (all C(n,2) combinations within group) ─────────
compute_pair_rho <- function(path_mat, meta, pairs) {
  results <- lapply(pairs, function(p) {
    idx <- which(meta$pair_id == p)
    if (length(idx) < 2) return(NULL)
    combos   <- combn(idx, 2, simplify = FALSE)
    rho_vals <- sapply(combos, function(ci)
      cor(path_mat[ci[1], ], path_mat[ci[2], ],
          method = "spearman", use = "complete.obs"))
    mean_rho <- mean(rho_vals, na.rm = TRUE)
    genera   <- paste(unique(meta$Genus[idx]), collapse = " / ")
    data.frame(pair_id   = p,
               n_genomes = length(idx),
               n_combos  = length(combos),
               genera    = genera,
               aquifer   = meta$Aquifer[idx[1]],
               season    = meta$Season[idx[1]],
               rho       = round(mean_rho, 4))
  })
  do.call(rbind, results)
}

# ── Mean within-group SD for one pathway ──────────────────────────────────────
# High SD = genomes in the group differ greatly for this pathway.
compute_within_group_sd <- function(path_mat, meta, pairs, pw) {
  sapply(pairs, function(p) {
    idx <- which(meta$pair_id == p)
    if (length(idx) < 2) return(NA_real_)
    sd(path_mat[idx, pw], na.rm = TRUE)
  })
}

# ══════════════════════════════════════════════════════════════════════════════
# TEST (A) — GLOBAL SPEARMAN ANTI-CORRELATION
# ══════════════════════════════════════════════════════════════════════════════
pair_rho_df  <- compute_pair_rho(path_comp, meta_comp, valid_pairs)
obs_mean_rho <- mean(pair_rho_df$rho, na.rm = TRUE)

cat("── Per-group Spearman rho ──\n")
print(pair_rho_df[, c("pair_id", "n_genomes", "genera",
                      "aquifer", "season", "rho")])
cat("\nObserved mean within-group rho:", round(obs_mean_rho, 4), "\n")
cat("Groups with rho < 0 (complementary):",
    sum(pair_rho_df$rho < 0, na.rm = TRUE), "/", nrow(pair_rho_df), "\n\n")

# ── Permutation null ──────────────────────────────────────────────────────────
set.seed(42)
n_perm    <- 999
perm_rhos <- replicate(n_perm, {
  perm_pairs <- meta_comp$pair_id
  for (comm in unique(community)) {
    idx             <- which(community == comm)
    perm_pairs[idx] <- sample(meta_comp$pair_id[idx])
  }
  perm_sizes <- table(perm_pairs)
  perm_valid <- names(perm_sizes[perm_sizes >= 2])
  if (length(perm_valid) == 0) return(NA_real_)
  perm_df <- compute_pair_rho(
    path_comp,
    meta_comp %>% mutate(pair_id = perm_pairs),
    perm_valid
  )
  mean(perm_df$rho, na.rm = TRUE)
})
perm_rhos <- perm_rhos[!is.na(perm_rhos)]

p_lower     <- mean(perm_rhos <= obs_mean_rho)
p_higher    <- mean(perm_rhos >= obs_mean_rho)
p_two_sided <- 2 * min(p_lower, p_higher)

cat("── Permutation test (n =", length(perm_rhos), "permutations) ──\n")
cat("Null mean rho:     ", round(mean(perm_rhos), 4), "\n")
cat("Observed mean rho: ", round(obs_mean_rho, 4), "\n")
cat("p (obs < null):    ", round(p_lower, 4),
    "<- obs rho lower than random\n")
cat("p (obs > null):    ", round(p_higher, 4),
    "<- obs rho higher than random\n")
cat("p (two-sided):     ", round(p_two_sided, 4), "\n")

interpretation <- dplyr::case_when(
  p_two_sided  >  0.05 ~
    "No significant difference from random groupings",
  p_lower      <= 0.05 & obs_mean_rho < 0 ~
    "Significant functional complementarity (rho < 0: genomes anti-correlated)",
  p_lower      <= 0.05 & obs_mean_rho >= 0 ~
    "Significant functional niche partitioning (rho > 0 but lower than random)",
  p_higher     <= 0.05 ~
    "Significant functional redundancy (rho higher than random)",
  TRUE ~ "Ambiguous"
)
cat("Interpretation:", interpretation, "\n\n")

# ── Save Test (A) outputs ─────────────────────────────────────────────────────
write.csv(
  pair_rho_df %>%
    mutate(
      direction = dplyr::case_when(
        rho <  0              ~ "complementary (anti-correlated)",
        rho >= 0 & rho < obs_mean_rho ~ "below-average similarity",
        rho >= obs_mean_rho   ~ "above-average similarity"
      ),
      vs_null = dplyr::case_when(
        rho < mean(perm_rhos) ~ "lower than null (more dissimilar than random)",
        TRUE                  ~ "higher than null (more similar than random)"
      )
    ) %>%
    select(pair_id, n_genomes, n_combos, genera,
           aquifer, season, rho, direction, vs_null),
  "complementarity_pergroup_rho.csv",
  row.names = FALSE
)

write.csv(
  data.frame(
    n_groups              = nrow(pair_rho_df),
    obs_mean_rho          = round(obs_mean_rho, 4),
    null_mean_rho         = round(mean(perm_rhos), 4),
    n_groups_rho_negative = sum(pair_rho_df$rho < 0, na.rm = TRUE),
    p_lower               = round(p_lower, 4),
    p_higher              = round(p_higher, 4),
    p_two_sided           = round(p_two_sided, 4),
    interpretation        = interpretation
  ),
  "complementarity_global_summary.csv",
  row.names = FALSE
)
cat("Saved complementarity_pergroup_rho.csv\n")
cat("Saved complementarity_global_summary.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# TEST (B) — PER-PATHWAY WITHIN-GROUP SD PERMUTATION TEST
#
# For each pathway: is mean within-group SD higher than expected by chance?
# Null: permute group labels within Aquifer x Season blocks (999 perms).
# p-value: proportion of null means >= observed (one-tailed).
# BH correction across all pathways.
# Minimum reportable p = 1/(n_perm+1) to avoid exact zeros.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n-- Per-pathway within-group SD permutation test --\n")

# Observed mean within-group SD per pathway (uses cleaned pathway_names)
obs_sd_per_pathway <- sapply(pathway_names, function(pw) {
  sds <- compute_within_group_sd(path_comp, meta_comp, valid_pairs, pw)
  mean(sds, na.rm = TRUE)
})

# Null distribution (pathways x permutations matrix)
cat("Building null distribution (999 permutations)...\n")
set.seed(42)
perm_sd_mat <- replicate(n_perm, {
  perm_pairs <- meta_comp$pair_id
  for (comm in unique(community)) {
    idx             <- which(community == comm)
    perm_pairs[idx] <- sample(meta_comp$pair_id[idx])
  }
  perm_sizes <- table(perm_pairs)
  perm_valid <- names(perm_sizes[perm_sizes >= 2])
  if (length(perm_valid) == 0) return(rep(NA_real_, length(pathway_names)))
  meta_perm <- meta_comp %>% mutate(pair_id = perm_pairs)
  sapply(pathway_names, function(pw) {
    sds <- compute_within_group_sd(path_comp, meta_perm, perm_valid, pw)
    mean(sds, na.rm = TRUE)
  })
})
# perm_sd_mat: pathways x permutations

min_p <- 1 / (n_perm + 1)

pw_results <- lapply(seq_along(pathway_names), function(i) {
  pw       <- pathway_names[i]
  obs_sd   <- obs_sd_per_pathway[i]
  null_sds <- perm_sd_mat[i, ]
  null_sds <- null_sds[!is.na(null_sds)]
  raw_p    <- mean(null_sds >= obs_sd)
  p_val    <- ifelse(raw_p == 0, min_p, raw_p)
  data.frame(
    Pathway        = pw,
    n_groups       = sum(!is.na(compute_within_group_sd(
      path_comp, meta_comp, valid_pairs, pw))),
    obs_mean_SD    = round(obs_sd, 4),
    null_mean_SD   = round(mean(null_sds, na.rm = TRUE), 4),
    SD_vs_null     = round(obs_sd - mean(null_sds, na.rm = TRUE), 4),
    p_value        = p_val,
    p_adj_BH       = NA_real_,
    differentiated = NA_character_
  )
})

pw_df          <- do.call(rbind, pw_results)
pw_df$p_adj_BH <- p.adjust(pw_df$p_value, method = "BH")
pw_df$differentiated <- ifelse(
  !is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05,
  "yes (higher within-group variation than random)",
  "no"
)
pw_df <- pw_df[order(pw_df$SD_vs_null, decreasing = TRUE), ]

n_sig <- sum(!is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05)
cat("Pathways with significantly higher within-group variation (FDR<0.05):",
    n_sig, "\n")
if (n_sig > 0) {
  sig_pw <- pw_df[!is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05, ]
  print(sig_pw[, c("Pathway", "obs_mean_SD", "null_mean_SD",
                   "SD_vs_null", "p_adj_BH")])
}
write.csv(pw_df, "complementarity_per_pathway.csv", row.names = FALSE)
cat("Saved complementarity_per_pathway.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 15b — COMPLEMENTARITY HEATMAP
#
# One column per GENOME.
# Value = CLR_genome - mean(CLR_of_group_members) per pathway.
#   High (yellow in viridis) = genome has MORE potential than group average
#   Low  (purple in viridis) = genome has LESS potential than group average
# Within a group: if genome A is yellow and genome B is purple for the same
# pathway → functional compensation between co-occurring genomes.
#
# Viridis palette (11 breakpoints, consistent with all other heatmaps).
# Columns grouped: Community (outer, 5 mm gap) → Group (inner, 1 mm gap).
# Pathways with significantly higher within-group SD starred (* FDR<0.05,
# ** FDR<0.01) from Test (B).
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding complementarity heatmap...\n")

# ── Top 30 most variable pathways (uses cleaned, deduplicated names) ──────────
top30_comp <- names(sort(apply(path_comp, 2, var),
                         decreasing = TRUE))[1:min(30, ncol(path_comp))]

# ── Per-genome deviation from group mean ─────────────────────────────────────
dev_mat <- sapply(rownames(meta_comp), function(s) {
  p        <- meta_comp[s, "pair_id"]
  idx      <- which(meta_comp$pair_id == p)
  grp_mean <- colMeans(path_comp[idx, top30_comp, drop = FALSE])
  path_comp[s, top30_comp] - grp_mean
})
rownames(dev_mat) <- top30_comp   # pathways x genomes

# ── Row labels: add FDR stars from Test (B) ───────────────────────────────────
row_labels_comp <- sapply(top30_comp, function(pw) {
  p <- pw_df$p_adj_BH[pw_df$Pathway == pw]
  if (length(p) == 0 || is.na(p)) return(pw)
  if (p < 0.01) return(paste0(pw, " **"))
  if (p < 0.05) return(paste0(pw, " *"))
  return(pw)
})
rownames(dev_mat) <- row_labels_comp

# ── Row functional group ──────────────────────────────────────────────────────
path_cats_comp <- sapply(top30_comp, function(p) {
  cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_comp[is.na(path_cats_comp) | path_cats_comp == ""] <- "OTHERS"
row_major_comp <- cat_to_major[path_cats_comp]
row_major_comp[is.na(row_major_comp)] <- "Stress Response"
row_split_comp <- factor(row_major_comp, levels = names(PAL_MAJOR))

# ── Nested column split: Community (outer) → Group (inner) ───────────────────
community_label_comp <- factor(
  paste(meta_comp$Aquifer, meta_comp$Season, sep = "\n"),
  levels = c(
    paste(aquifers[1], seasons[1], sep = "\n"),
    paste(aquifers[1], seasons[2], sep = "\n"),
    paste(aquifers[2], seasons[1], sep = "\n"),
    paste(aquifers[2], seasons[2], sep = "\n")
  )
)

col_split_comp <- data.frame(
  Community = community_label_comp,
  Group     = factor(meta_comp$pair_id)
)

# Gap vector: 5 mm between communities, 1 mm between groups within community
slice_order_comp <- col_split_comp %>%
  mutate(col_idx = seq_len(nrow(.))) %>%
  arrange(Community, Group) %>%
  select(Community, Group) %>%
  distinct()

n_slices_comp <- nrow(slice_order_comp)
gap_mm_comp   <- sapply(2:n_slices_comp, function(i) {
  if (as.character(slice_order_comp$Community[i]) !=
      as.character(slice_order_comp$Community[i - 1])) 5 else 1
})
col_gap_comp <- unit(gap_mm_comp, "mm")
cat("Column slices:", n_slices_comp,
    "| Gap vector (mm):", gap_mm_comp, "\n")

# ── Colour scale: viridis ────────────────────────────────────

dev_max <- max(abs(dev_mat), na.rm = TRUE)

# Cap at 95th percentile of absolute deviations so outlier pathways
# (e.g. Transporters) don't compress all other values into the middle
# of the scale. Values beyond the cap simply show the max/min colour.
dev_cap <- quantile(abs(dev_mat), 0.95, na.rm = TRUE)
dev_col <- colorRamp2(
  seq(-dev_cap, dev_cap, length.out = 11),
  viridis(11, option = "viridis")
)
cat("Colour scale capped at 95th percentile:",
    round(dev_cap, 2), "(max:", round(dev_max, 2), ")\n")

# ── Annotations ───────────────────────────────────────────────────────────────
top_ann_comp <- HeatmapAnnotation(
  Aquifer = meta_comp$Aquifer,
  Season  = meta_comp$Season,
  col = list(
    Aquifer = safe_colors(meta_comp$Aquifer, PAL_AQUIFER),
    Season  = safe_colors(meta_comp$Season,  PAL_SEASON)
  ),
  show_annotation_name = FALSE,
  show_legend          = TRUE
)

bot_ann_comp <- HeatmapAnnotation(
  Genus = anno_text(
    meta_comp$Genus, rot = 90, just = "right",
    gp = gpar(fontsize = 7, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

left_ann_comp <- rowAnnotation(
  Group = row_split_comp,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

# ── Dynamic cell sizing ───────────────────────────────────────────────────────
n_c_comp <- ncol(dev_mat); n_r_comp <- nrow(dev_mat)
c_w_comp <- max(4, min(10, 120 / n_c_comp))
c_h_comp <- max(4, min(10, 150 / n_r_comp))

# ── Build heatmap ─────────────────────────────────────────────────────────────
ht_comp <- Heatmap(
  dev_mat,
  name              = "CLR deviation\nfrom group mean",
  col               = dev_col,
  top_annotation    = top_ann_comp,
  bottom_annotation = bot_ann_comp,
  left_annotation   = left_ann_comp,
  row_split         = row_split_comp,
  column_split      = col_split_comp,
  cluster_rows             = TRUE,
  cluster_columns          = TRUE,
  cluster_row_slices       = FALSE,
  cluster_column_slices    = FALSE,
  show_row_dend            = FALSE,
  show_column_dend         = FALSE,
  show_column_names        = FALSE,
  show_row_names           = TRUE,
  width                    = unit(n_c_comp * c_w_comp, "mm"),
  height                   = unit(n_r_comp * c_h_comp, "mm"),
  column_gap      = col_gap_comp,
  row_gap         = unit(2, "mm"),
  row_names_gp    = gpar(fontsize = max(5, min(9, c_h_comp * 1.1)),
                         fontface = "bold"),
  row_title_gp    = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  border          = TRUE,
  heatmap_legend_param = list(
    title         = "CLR deviation\n(genome - group mean)",
    legend_height = unit(6, "cm"),
    at            = c(-dev_cap, -dev_cap/2, 0, dev_cap/2, dev_cap),
    labels        = c(
      paste0("-", round(dev_cap, 1), "\n(below avg)"),
      paste0("-", round(dev_cap/2, 1)),
      "0\n(= group avg)",
      paste0("+", round(dev_cap/2, 1)),
      paste0("+", round(dev_cap, 1), "\n(above avg)")
    )
  )
)

# ── Save ──────────────────────────────────────────────────────────────────────
pdf_w_comp <- (n_c_comp * c_w_comp) / 25.4 + 6
pdf_h_comp <- (n_r_comp * c_h_comp) / 25.4 + 4
pdf("heatmap_complementarity.pdf",
    width = pdf_w_comp, height = pdf_h_comp)
draw(ht_comp,
     merge_legend           = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding                = unit(c(2, 2, 2, 2), "mm"))
grid.text(
  "Functional complementarity of co-occurring genome groups",
  x = 0.5, y = 0.99, just = c("centre", "top"),
  gp = gpar(fontsize = 11, fontface = "bold")
)
grid.text(
  paste0("Yellow = above group average  |  Purple = below group average  |  ",
         "* FDR < 0.05   ** FDR < 0.01   (within-group SD permutation test, BH correction)"),
  x = 0.01, y = 0.005, just = c("left", "bottom"),
  gp = gpar(fontsize = 7, col = "grey40")
)
dev.off()
cat("Saved heatmap_complementarity.pdf (",
    round(pdf_w_comp, 1), "x", round(pdf_h_comp, 1), "inches)\n")

cat("\n=== Sections 16 & 16b complete ===\n")
cat("  complementarity_pergroup_rho.csv\n")
cat("  complementarity_global_summary.csv\n")
cat("  complementarity_per_pathway.csv\n")
cat("  heatmap_complementarity.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 15c — COMPLEMENTARITY VISUALIZATION PANEL (Chapter 2)
#
# Three figures built from the Section 16 results (pw_df, path_comp,
# meta_comp, valid_pairs, pair_rho_df must all be in the environment).
#
# Figure 1 — Bar chart: which pathways show non-random functional
#   differentiation? Ranked by SD_vs_null, coloured by significance.
#
# Figure 2 — Slope/dot plot: what does compensation look like within groups?
#   For the top significant pathways, each genome shown as a dot (coloured
#   by genus), lines connect genomes within the same group. Points above 0
#   = above-average potential for that pathway; below 0 = below-average.
#   When one genome is above and its partner below → compensation.
#
# Figure 3 — Observed vs null SD scatterplot: how does the permutation
#   test work visually? x = null mean SD, y = observed mean SD.
#   Points above the diagonal = more differentiated than random.
#   Significant pathways labelled.
#
# Outputs:
#   plot_complementarity_barchart.pdf
#   plot_complementarity_slopeplot.pdf
#   plot_complementarity_scatter.pdf
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 16c: Complementarity visualization panel ===\n")

if (!requireNamespace("ggrepel", quietly = TRUE))
  install.packages("ggrepel")
library(ggrepel)

# ── Shared theme ──────────────────────────────────────────────────────────────
theme_comp <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text       = element_text(face = "bold", size = 9),
    legend.position  = "right"
  )

# Significance palette for Figures 1 and 3
PAL_SIG <- c(
  "FDR < 0.01"  = "#B2182B",   # dark red
  "FDR < 0.05"  = "#F4A582",   # salmon
  "not significant" = "grey70"
)

# Replaces unicode characters that PDF fonts can't render with ASCII equivalents.
sanitize_label <- function(x) {
  x <- gsub("\u03B2", "beta",  x)   # β → beta
  x <- gsub("\u03B1", "alpha", x)   # α → alpha
  x <- gsub("\u03B3", "gamma", x)   # γ → gamma
  x <- gsub("\u2013",  "-",    x)   # – → -
  x <- gsub("\u2014",  "-",    x)   # — → -
  x <- gsub("\u2212",  "-",    x)   # − → -
  x <- gsub("\u2019",  "'",    x)   # ' → '
  x
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 1 — PATHWAY DIFFERENTIATION BAR CHART
# Ranked horizontal bars: SD_vs_null for every pathway.
# Only pathways with SD_vs_null > 0 shown (others not differentiated at all).
# Coloured by FDR significance tier.
# ══════════════════════════════════════════════════════════════════════════════
cat("Building Figure 1: bar chart...\n")

bar_df <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%   # significant only
  mutate(
    sig_tier = dplyr::case_when(
      p_adj_BH < 0.01 ~ "FDR < 0.01",
      p_adj_BH < 0.05 ~ "FDR < 0.05"
    ),
    sig_tier  = factor(sig_tier, levels = c("FDR < 0.01", "FDR < 0.05")),
    pw_label  = ifelse(nchar(Pathway) > 45,
                       paste0(substr(Pathway, 1, 42), "..."),
                       Pathway),
    pw_label  = reorder(pw_label, SD_vs_null)
  )

bar_df <- bar_df %>% mutate(pw_label = sanitize_label(as.character(pw_label)),
                            pw_label = reorder(pw_label, SD_vs_null))

cat("Significant pathways in bar chart:", nrow(bar_df), "\n")

n_paths <- nrow(bar_df)
bar_h   <- max(3, n_paths * 0.30)

p1 <- ggplot(bar_df,
             aes(x = SD_vs_null, y = pw_label, fill = sig_tier)) +
  geom_col(width = 0.75) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey30") +
  scale_fill_manual(values = c("FDR < 0.01" = "#B2182B",
                               "FDR < 0.05" = "#F4A582"),
                    name = "Significance") +
  labs(
    title    = "Functional differentiation between co-occurring genomes",
    subtitle = paste0(nrow(bar_df), " pathways with significantly higher",
                      " within-group variation than random"),
    x        = "SD above null expectation\n(observed mean within-group SD - permutation null mean)",
    y        = NULL,
    caption  = "Within-group SD permutation test (n = 999 permutations, BH correction)."
  ) +
  theme_comp +
  theme(
    axis.text.y     = element_text(size = 8),
    legend.position = "bottom"
  )

ggsave("plot_complementarity_barchart.pdf", p1,
       width = 9, height = bar_h, dpi = 300, limitsize = FALSE)
cat("Saved plot_complementarity_barchart.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 2 — SLOPE / DOT PLOT (top significant pathways)
#
# For each of the top 8 significant pathways (ranked by SD_vs_null):
#   - One dot per genome, coloured by genus
#   - Grey lines connect genomes within the same co-occurring group
#   - y = CLR deviation from group mean (0 = group average)
#   - x = genus (ordered by median deviation across all groups)
#   - When a line slopes strongly, one genus compensates the other
# ══════════════════════════════════════════════════════════════════════════════
cat("Building Figure 2: slope/dot plot...\n")

top_sig <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  arrange(desc(SD_vs_null)) %>%
  slice_head(n = 8)

if (nrow(top_sig) == 0) {
  cat("No significant pathways — skipping slope plot.\n")
} else {
  cat("Pathways used in slope plot:\n")
  print(top_sig[, c("Pathway", "obs_mean_SD", "null_mean_SD",
                    "SD_vs_null", "p_adj_BH")])
  
  # Build long-format data: one row per genome × pathway
  slope_data <- lapply(top_sig$Pathway, function(pw) {
    rows <- lapply(valid_pairs, function(p) {
      idx      <- which(meta_comp$pair_id == p)
      vals     <- path_comp[idx, pw]
      grp_mean <- mean(vals, na.rm = TRUE)
      data.frame(
        Pathway   = pw,
        pair_id   = p,
        Genus     = meta_comp$Genus[idx],
        deviation = vals - grp_mean,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, rows)
  })
  slope_data <- do.call(rbind, slope_data)
  
  # Order genera on x by their median deviation across top pathways
  genus_order <- slope_data %>%
    group_by(Genus) %>%
    summarise(med = median(deviation, na.rm = TRUE), .groups = "drop") %>%
    arrange(med) %>%
    pull(Genus)
  slope_data$Genus <- factor(slope_data$Genus, levels = genus_order)
  
  # Truncate pathway names for facet labels, preserve significance tier
  slope_data <- slope_data %>%
    left_join(top_sig %>%
                select(Pathway, p_adj_BH, SD_vs_null) %>%
                mutate(
                  sig_label = dplyr::case_when(
                    p_adj_BH < 0.01 ~ "**",
                    p_adj_BH < 0.05 ~ "*",
                    TRUE            ~ ""
                  ),
                  facet_label = paste0(
                    sanitize_label(
                      ifelse(nchar(Pathway) > 38,
                             paste0(substr(Pathway, 1, 35), "..."),
                             Pathway)
                    ),
                    " ", sig_label,
                    "\n(SD above null: +", round(SD_vs_null, 2), ")"
                  )
                )
    )
  
  # Fix facet order to match SD_vs_null ranking
  facet_levels <- slope_data %>%
    distinct(Pathway, facet_label, SD_vs_null) %>%
    arrange(desc(SD_vs_null)) %>%
    pull(facet_label)
  slope_data$facet_label <- factor(slope_data$facet_label,
                                   levels = facet_levels)
  
  n_cols_slope <- 2
  n_rows_slope <- ceiling(nrow(top_sig) / n_cols_slope)
  
  LEGEND_NROW <- 3   # <-- change this to control legend layout
  
  p2 <- ggplot(slope_data,
               aes(x = Genus, y = deviation)) +
    geom_line(aes(group = pair_id),
              color = "grey55", alpha = 0.35, linewidth = 0.45) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey30", linewidth = 0.5) +
    geom_point(aes(color = Genus),
               size = 2.2, alpha = 0.85,
               position = position_jitter(width = 0.07, seed = 42)) +
    scale_color_manual(values = PAL_GENUS,
                       name   = "Genus",
                       guide  = guide_legend(nrow     = LEGEND_NROW,
                                             byrow    = FALSE,
                                             override.aes = list(size = 4))) +
    facet_wrap(~ facet_label,
               scales = "free_y",
               ncol   = 4) +           # 4 columns → 2 rows for 8 pathways
    labs(
      title    = "Within-group functional compensation - top differentiated pathways",
      subtitle = paste0(nrow(top_sig), " pathways with significantly higher within-group",
                        " variation than random (FDR < 0.05)"),
      x        = NULL,                 # no x axis title
      y        = "CLR deviation from group mean",
      caption  = paste0(
        "Each line connects genomes from the same co-occurring group.\n",
        "Points above 0 = higher potential than group average;",
        " below 0 = lower potential.\n",
        "Steep slopes indicate strong functional compensation within a group."
      )
    ) +
    theme_comp +
    theme(
      axis.text.x      = element_blank(),   # remove genus tick labels
      axis.ticks.x     = element_blank(),   # remove genus tick marks
      legend.position  = "bottom",
      legend.text      = element_text(size = 9),
      legend.title     = element_text(size = 10, face = "bold"),
      legend.key.size  = unit(0.5, "cm"),
      legend.spacing.x = unit(0.3, "cm")
    )
  
  ggsave("plot_complementarity_slopeplot.pdf", p2,
         width = 14, height = 10, dpi = 300, limitsize = FALSE)
  cat("Saved plot_complementarity_slopeplot.pdf\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 3 — OBSERVED vs NULL SD SCATTERPLOT
#
# Each point = one pathway.
# x = null mean within-group SD (what random pairs would show)
# y = observed mean within-group SD (what co-occurring groups actually show)
# Diagonal = y = x (no difference from random)
# Points above diagonal = more differentiated than random.
# Significant points labelled with pathway name (ggrepel).
# ══════════════════════════════════════════════════════════════════════════════

# ── Assign functional major group to each pathway ─────────────────────────────
scatter_df <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%   # significant only
  mutate(
    sig_tier = dplyr::case_when(
      p_adj_BH < 0.01 ~ "FDR < 0.01",
      p_adj_BH < 0.05 ~ "FDR < 0.05"
    ),
    sig_tier = factor(sig_tier, levels = c("FDR < 0.01", "FDR < 0.05")),
    # Assign functional major group (same logic as heatmaps)
    Category = sapply(Pathway, function(pw) {
      cx <- meta_ko$Category[!is.na(meta_ko$Pathway) &
                               trimws(meta_ko$Pathway) == pw]
      if (!length(cx)) return("OTHERS")
      names(sort(table(cx), decreasing = TRUE))[1]
    }),
    MajorGroup = dplyr::case_when(
      Category %in% names(cat_to_major) ~ cat_to_major[Category],
      TRUE                              ~ "Stress Response"
    ),
    MajorGroup = factor(MajorGroup, levels = names(PAL_MAJOR)),
    # Label: truncate long names
    point_label = ifelse(nchar(Pathway) > 35,
                         paste0(substr(Pathway, 1, 32), "..."),
                         Pathway)
  )

scatter_df <- scatter_df %>%
  mutate(point_label = sanitize_label(point_label),
         Pathway     = sanitize_label(Pathway))

cat("Significant pathways in scatter:", nrow(scatter_df), "\n")

# Axis range scoped to significant points only
axis_min <- min(c(scatter_df$obs_mean_SD, scatter_df$null_mean_SD),
                na.rm = TRUE) * 0.97
axis_max <- max(c(scatter_df$obs_mean_SD, scatter_df$null_mean_SD),
                na.rm = TRUE) * 1.03

p3 <- ggplot(scatter_df,
             aes(x    = null_mean_SD,
                 y    = obs_mean_SD,
                 color = MajorGroup,
                 shape = sig_tier)) +
  # Diagonal reference (y = x)
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey40", linewidth = 0.6) +
  annotate("text",
           x = axis_min + (axis_max - axis_min) * 0.55,
           y = axis_min + (axis_max - axis_min) * 0.48,
           label = "No difference\nfrom random",
           color = "grey40", size = 3, hjust = 0, angle = 42) +
  geom_point(size = 3.2, alpha = 0.9) +
  #geom_text_repel(                # removing the label names "point_label" for visual clarity
    #aes(label = point_label), 
    #size          = 2.8,
    #max.overlaps  = 25,
    #segment.color = "grey60",
    #segment.size  = 0.3,
    #box.padding   = 0.45,
    #show.legend   = FALSE
  #) +
  # Functional group colour — same palette as heatmaps
  scale_color_manual(values = PAL_MAJOR, name = "Functional group") +
  # Shape encodes FDR tier
  scale_shape_manual(values = c("FDR < 0.01" = 17,   # filled triangle
                                "FDR < 0.05" = 16),  # filled circle
                     name = "Significance") +
  scale_x_continuous(limits = c(axis_min, axis_max)) +
  scale_y_continuous(limits = c(axis_min, axis_max)) +
  coord_fixed() +
  labs(
    title    = "Co-occurring genomes are more functionally differentiated than random",
    subtitle = paste0(
      nrow(scatter_df), " significant pathways (FDR < 0.05) | ",
      "all points above the diagonal by definition"
    ),
    x       = "Null mean within-group SD\n(expected from random groupings)",
    y       = "Observed mean within-group SD\n(actual co-occurring groups)",
    caption = paste0(
      "Only statistically significant pathways shown (FDR < 0.05, BH correction).\n",
      "Points above the dashed diagonal = co-occurring genomes differ more ",
      "for this pathway than expected by chance."
    )
  ) +
  theme_comp +
  theme(legend.position = "right")

ggsave("plot_complementarity_scatter.pdf", p3,
       width = 9, height = 8, dpi = 300)
cat("Saved plot_complementarity_scatter.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
#
#  SECTION 15d — PAIRWISE METABOLIC COMPLEMENTARITY CSV
#
#  Requires (already in environment from Section 15):
#    path_comp     — samples × pathways CLR matrix (pathway-aggregated)
#    meta_comp     — metadata: pair_id, Genus, Aquifer, Season
#    valid_pairs   — co-occurrence groups with >= 2 members
#    pw_df         — per-pathway Test (B) results (SD_vs_null, p_adj_BH)
#
#  Produces three CSV files:
#
#  (1) complementarity_pairwise_by_pathway.csv
#      One row per genome pair × significant pathway.
#      Columns: pair_id, Aquifer, Season, group_size, Sample_A, Sample_B,
#               Genus_A, Genus_B, Pathway, CLR_dev_A, CLR_dev_B,
#               delta_AB (A - B), abs_delta, higher_genus, lower_genus,
#               direction, compensation_type, pathway_FDR, pathway_SD_vs_null
#
#  (2) complementarity_genus_pairs_by_pathway.csv
#      For each significant pathway × genus pair combination:
#      how many groups show compensatory patterns, in which direction,
#      and what is the mean magnitude?
#
#  (3) complementarity_overall_genus_profile.csv
#      Across ALL significant pathways: for each genus pair, how often
#      is a compensatory pattern observed, in which direction, and over
#      which pathways?
#      This is the most interpretable output for biological discussion:
#      "Pseudomonas has higher metabolic potential than Microbacterium for
#      N pathways" type of summary.
#
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== Section 15d: Pairwise complementarity CSV ===\n")

# ── Use significant pathways from Test (B) ────────────────────────────────────
sig_pathways <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  select(Pathway, obs_mean_SD, null_mean_SD, SD_vs_null, p_adj_BH) %>%
  rename(
    pathway_obs_SD    = obs_mean_SD,
    pathway_null_SD   = null_mean_SD,
    pathway_SD_vs_null = SD_vs_null,
    pathway_FDR       = p_adj_BH
  )

cat("Significant pathways:", nrow(sig_pathways), "\n")
cat("Co-occurring groups:  ", length(valid_pairs), "\n")

# ── Build pairwise comparisons ────────────────────────────────────────────────
pairwise_rows <- list()

for (p in valid_pairs) {
  
  idx <- which(meta_comp$pair_id == p)
  if (length(idx) < 2) next
  
  group_aquifer <- meta_comp$Aquifer[idx[1]]
  group_season  <- meta_comp$Season[idx[1]]
  group_size    <- length(idx)
  
  # Group mean CLR for each significant pathway
  group_means <- colMeans(
    path_comp[idx, sig_pathways$Pathway, drop = FALSE],
    na.rm = TRUE
  )
  
  # All pairwise genome combinations within the group
  combos <- combn(idx, 2, simplify = FALSE)
  
  for (combo in combos) {
    i <- combo[1]; j <- combo[2]
    sample_A <- rownames(meta_comp)[i]
    sample_B <- rownames(meta_comp)[j]
    genus_A  <- meta_comp$Genus[i]
    genus_B  <- meta_comp$Genus[j]
    
    for (pw in sig_pathways$Pathway) {
      
      # CLR deviation from group mean for each genome
      dev_A <- path_comp[sample_A, pw] - group_means[[pw]]
      dev_B <- path_comp[sample_B, pw] - group_means[[pw]]
      delta <- dev_A - dev_B   # positive = A > B
      
      # Direction (standardised: always put higher genus first)
      if (abs(delta) < 1e-10) {
        higher_genus <- "equal"
        lower_genus  <- "equal"
        direction    <- "equal"
      } else if (delta > 0) {
        higher_genus <- genus_A
        lower_genus  <- genus_B
        direction    <- paste0(genus_A, " > ", genus_B)
      } else {
        higher_genus <- genus_B
        lower_genus  <- genus_A
        direction    <- paste0(genus_B, " > ", genus_A)
      }
      
      # Compensation type
      comp_type <- dplyr::case_when(
        dev_A >  1e-10 & dev_B < -1e-10 ~
          "compensatory (A above / B below group mean)",
        dev_A < -1e-10 & dev_B >  1e-10 ~
          "compensatory (B above / A below group mean)",
        dev_A >  1e-10 & dev_B >  1e-10 ~
          "both above group mean",
        dev_A < -1e-10 & dev_B < -1e-10 ~
          "both below group mean",
        TRUE ~ "equal"
      )
      
      pw_info <- sig_pathways[sig_pathways$Pathway == pw, ]
      
      pairwise_rows[[length(pairwise_rows) + 1]] <- data.frame(
        pair_id            = p,
        Aquifer            = group_aquifer,
        Season             = group_season,
        group_size         = group_size,
        Sample_A           = sample_A,
        Sample_B           = sample_B,
        Genus_A            = genus_A,
        Genus_B            = genus_B,
        Pathway            = pw,
        CLR_dev_A          = round(dev_A, 4),
        CLR_dev_B          = round(dev_B, 4),
        delta_AB           = round(delta, 4),
        abs_delta          = round(abs(delta), 4),
        higher_genus       = higher_genus,
        lower_genus        = lower_genus,
        direction          = direction,
        compensation_type  = comp_type,
        pathway_FDR        = round(pw_info$pathway_FDR, 4),
        pathway_SD_vs_null = round(pw_info$pathway_SD_vs_null, 4),
        stringsAsFactors   = FALSE
      )
    }
  }
}

pairwise_df <- do.call(rbind, pairwise_rows)

# Sort: most significant pathways first, then largest delta
pairwise_df <- pairwise_df %>%
  arrange(pathway_FDR, desc(abs_delta))

cat("\nTotal pairwise comparisons written:", nrow(pairwise_df), "\n")
cat("Breakdown by compensation type:\n")
print(table(pairwise_df$compensation_type))

write.csv(pairwise_df,
          "complementarity_pairwise_by_pathway.csv",
          row.names = FALSE)
cat("Saved complementarity_pairwise_by_pathway.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# CSV 2 — GENUS PAIR × PATHWAY SUMMARY
# For each (Pathway × genus pair × dominant genus) combination:
#   how many groups show a compensatory pattern, and what is the typical
#   magnitude and direction of the difference?
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding CSV 2: genus pair × pathway summary...\n")

genus_pair_pw <- pairwise_df %>%
  filter(grepl("^compensatory", compensation_type)) %>%
  mutate(
    # Canonical genus pair: alphabetical order to group A-vs-B and B-vs-A
    genus_pair = paste(
      pmin(as.character(Genus_A), as.character(Genus_B)),
      pmax(as.character(Genus_A), as.character(Genus_B)),
      sep = " vs "
    )
  ) %>%
  group_by(Pathway, pathway_FDR, pathway_SD_vs_null,
           genus_pair, higher_genus) %>%
  summarise(
    n_compensatory_groups    = n(),
    n_groups_total           = length(unique(pair_id)),
    pct_groups_compensatory  = round(n_compensatory_groups /
                                       length(valid_pairs) * 100, 1),
    mean_abs_delta           = round(mean(abs_delta, na.rm = TRUE), 3),
    sd_abs_delta             = round(sd(abs_delta,   na.rm = TRUE), 3),
    mean_dev_higher          = round(mean(pmax(CLR_dev_A, CLR_dev_B), na.rm = TRUE), 3),
    mean_dev_lower           = round(mean(pmin(CLR_dev_A, CLR_dev_B), na.rm = TRUE), 3),
    aquifers_represented     = paste(sort(unique(Aquifer)), collapse = " | "),
    seasons_represented      = paste(sort(unique(Season)),  collapse = " | "),
    .groups = "drop"
  ) %>%
  arrange(pathway_FDR, desc(n_compensatory_groups))

write.csv(genus_pair_pw,
          "complementarity_genus_pairs_by_pathway.csv",
          row.names = FALSE)
cat("Saved complementarity_genus_pairs_by_pathway.csv\n")
cat("Rows:", nrow(genus_pair_pw), "(pathway × genus pair × dominant genus)\n")

# ══════════════════════════════════════════════════════════════════════════════
# CSV 3 — OVERALL GENUS COMPLEMENTARITY PROFILE
# Across ALL significant pathways combined:
#   - Which genus pairs show compensatory patterns most frequently?
#   - In which direction (which genus dominates)?
#   - Over which specific pathways?
#   - Is the direction consistent across pathways (consistent dominance)?
# This is the most interpretable output for biological narrative.
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding CSV 3: overall genus complementarity profile...\n")

overall_profile <- pairwise_df %>%
  filter(grepl("^compensatory", compensation_type)) %>%
  mutate(
    genus_pair = paste(
      pmin(as.character(Genus_A), as.character(Genus_B)),
      pmax(as.character(Genus_A), as.character(Genus_B)),
      sep = " vs "
    )
  ) %>%
  group_by(genus_pair, higher_genus) %>%
  summarise(
    n_pathway_compensations  = n(),
    n_distinct_pathways      = n_distinct(Pathway),
    n_distinct_groups        = n_distinct(pair_id),
    mean_abs_delta           = round(mean(abs_delta, na.rm = TRUE), 3),
    pathways_list            = paste(
      sort(unique(Pathway)), collapse = " | "
    ),
    top3_pathways            = paste(
      names(sort(table(Pathway), decreasing = TRUE))[1:min(3, n_distinct(Pathway))],
      collapse = " | "
    ),
    .groups = "drop"
  ) %>%
  arrange(desc(n_pathway_compensations))

# Add consistency score: proportion of compensatory instances where the
# same genus is dominant (high = consistent direction across pathways)
consistency_df <- pairwise_df %>%
  filter(grepl("^compensatory", compensation_type)) %>%
  mutate(genus_pair = paste(
    pmin(as.character(Genus_A), as.character(Genus_B)),
    pmax(as.character(Genus_A), as.character(Genus_B)),
    sep = " vs "
  )) %>%
  group_by(genus_pair) %>%
  summarise(
    total_comp      = n(),
    dominant_genus  = names(sort(table(higher_genus), decreasing = TRUE))[1],
    dominant_count  = max(table(higher_genus)),
    consistency_pct = round(max(table(higher_genus)) / n() * 100, 1),
    .groups = "drop"
  ) %>%
  select(genus_pair, dominant_genus, consistency_pct)

overall_profile <- overall_profile %>%
  # Rename dominant_genus to higher_genus so the join key matches
  left_join(
    consistency_df %>% rename(higher_genus = dominant_genus),
    by = c("genus_pair", "higher_genus")
  ) %>%
  # Keep only the dominant direction per genus pair
  group_by(genus_pair) %>%
  slice_max(n_pathway_compensations, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(n_pathway_compensations))

# Derive lower_genus from genus_pair and higher_genus
overall_profile <- overall_profile %>%
  rowwise() %>%
  mutate(
    lower_genus = setdiff(strsplit(genus_pair, " vs ")[[1]],
                          higher_genus)[1]
  ) %>%
  ungroup()

write.csv(overall_profile,
          "complementarity_overall_genus_profile.csv",
          row.names = FALSE)
cat("Saved complementarity_overall_genus_profile.csv\n")

cat("\n── Top 20 genus pairs (overall compensatory interactions) ──\n")
print(
  overall_profile %>%
    select(genus_pair, higher_genus, n_pathway_compensations,
           n_distinct_pathways, n_distinct_groups,
           mean_abs_delta, consistency_pct, top3_pathways) %>%
    head(20),
  n = 20
)

# ══════════════════════════════════════════════════════════════════════════════
# CONSOLE SUMMARY — most informative output for biological interpretation
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══════════════════════════════════════════════════════════\n")
cat("BIOLOGICAL INTERPRETATION SUMMARY\n")
cat("──────────────────────────────────────────────────────────\n")

cat("\n Top genus pairs with consistent functional complementarity:\n")
top_consistent <- overall_profile %>%
  filter(!is.na(consistency_pct) & consistency_pct >= 60,
         n_distinct_pathways >= 3) %>%
  arrange(desc(n_pathway_compensations)) %>%
  head(10)

for (i in seq_len(nrow(top_consistent))) {
  r <- top_consistent[i, ]
  cat(sprintf(
    "  %s > %s | %d pathways | %d groups | %.0f%% consistent | mean delta = %.2f\n",
    r$higher_genus, r$lower_genus,
    r$n_distinct_pathways, r$n_distinct_groups,
    r$consistency_pct, r$mean_abs_delta
  ))
}

cat("\n Per-pathway breakdown for the 5 most differentiated pathways:\n")
top5_pw <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  arrange(desc(SD_vs_null)) %>%
  slice_head(n = 5) %>%
  pull(Pathway)

for (pw in top5_pw) {
  cat("\n  ", pw, "\n")
  pw_pairs <- genus_pair_pw %>%
    filter(Pathway == pw) %>%
    arrange(desc(n_compensatory_groups)) %>%
    head(5)
  for (j in seq_len(nrow(pw_pairs))) {
    r <- pw_pairs[j, ]
    cat(sprintf(
      "    %s > %s | %d groups | mean delta = %.2f\n",
      r$higher_genus, r$genus_pair,
      r$n_compensatory_groups, r$mean_abs_delta
    ))
  }
}

cat("\n══════════════════════════════════════════════════════════\n")
cat("=== Section 15d complete ===\n")
cat("  complementarity_pairwise_by_pathway.csv\n")
cat("    → one row per genome pair × significant pathway\n")
cat("  complementarity_genus_pairs_by_pathway.csv\n")
cat("    → direction and magnitude per genus pair × pathway\n")
cat("  complementarity_overall_genus_profile.csv\n")
cat("    → dominant complementarity direction per genus pair (all pathways)\n")

# ══════════════════════════════════════════════════════════════════════════════
#
#  SECTION 15e — GENUS × PATHWAY FUNCTIONAL FINGERPRINT HEATMAP
#
#  Pour chaque genre présent dans les groupes co-occurrents et chaque voie
#  significative, calcule la déviation CLR moyenne par rapport à la moyenne
#  du groupe, sur l'ensemble des groupes contenant ce genre.
#
#  Valeur positive (jaune) = le genre est en moyenne AU-DESSUS de la moyenne
#                             du groupe → "fournisseur" potentiel pour cette voie
#  Valeur négative (violet) = le genre est en moyenne EN DESSOUS de la moyenne
#                             du groupe → "dépendant" potentiel pour cette voie
#
#  Lignes  = top N voies significatives, classées par SD_vs_null décroissant
#  Colonnes = genres, groupés par clustering hiérarchique
#
#  Objets requis (Section 15 / 15d) :
#    pairwise_df, pw_df, meta_comp, meta_ko, cat_to_major,
#    PAL_MAJOR, PAL_GENUS, safe_colors
#
# ══════════════════════════════════════════════════════════════════════════════
cat("\n=== Section 15e: Genus × pathway functional fingerprint heatmap ===\n")

# ── Paramètre : nombre de voies à afficher ────────────────────────────────────
N_PATHWAYS_FP <- 25   # top N voies par SD_vs_null, FDR < 0.05

# ── Sélection des voies significatives ───────────────────────────────────────
top_pw_fp <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  arrange(desc(SD_vs_null)) %>%
  slice_head(n = N_PATHWAYS_FP) %>%
  pull(Pathway)

cat("Voies sélectionnées:", length(top_pw_fp), "\n")
cat(paste(" -", top_pw_fp), sep = "\n")

# ══════════════════════════════════════════════════════════════════════════════
# CALCUL DE LA DÉVIATION CLR MOYENNE PAR GENRE × VOIE
#
# Chaque ligne de pairwise_df contient CLR_dev_A et CLR_dev_B (déviation
# individuelle par rapport à la moyenne du groupe co-occurrent).
# Pour éviter de compter plusieurs fois les génomes membres de groupes de
# taille 3+, on déduplique par (sample, Pathway) avant de moyenner.
# ══════════════════════════════════════════════════════════════════════════════

# Extraire les déviations individuelles des deux côtés de la paire
fp_A <- pairwise_df %>%
  filter(Pathway %in% top_pw_fp) %>%
  transmute(sample  = Sample_A,
            Genus   = Genus_A,
            Pathway = Pathway,
            CLR_dev = CLR_dev_A)

fp_B <- pairwise_df %>%
  filter(Pathway %in% top_pw_fp) %>%
  transmute(sample  = Sample_B,
            Genus   = Genus_B,
            Pathway = Pathway,
            CLR_dev = CLR_dev_B)

# Une seule ligne par génome × voie (évite le double-comptage)
fp_long <- bind_rows(fp_A, fp_B) %>%
  distinct(sample, Pathway, .keep_all = TRUE)

cat("\nObservations uniques génome × voie:", nrow(fp_long), "\n")
cat("Genres représentés:", n_distinct(fp_long$Genus), "\n")
cat(paste(" -", sort(unique(fp_long$Genus))), sep = "\n")

# Moyenne par genre × voie
fp_summary <- fp_long %>%
  group_by(Genus, Pathway) %>%
  summarise(
    mean_dev = mean(CLR_dev, na.rm = TRUE),
    n_obs    = n(),
    .groups  = "drop"
  )

# Matrice large : lignes = voies, colonnes = genres
fp_wide <- fp_summary %>%
  select(Genus, Pathway, mean_dev) %>%
  pivot_wider(names_from  = Genus,
              values_from = mean_dev,
              values_fill = 0)

# Imposer l'ordre des lignes (SD_vs_null décroissant)
pw_in_mat <- top_pw_fp[top_pw_fp %in% fp_wide$Pathway]
fp_wide   <- fp_wide %>%
  filter(Pathway %in% pw_in_mat) %>%
  arrange(match(Pathway, pw_in_mat))

fp_mat           <- as.matrix(fp_wide[, -1])
rownames(fp_mat) <- fp_wide$Pathway

cat("\nMatrice finale:", nrow(fp_mat), "voies ×",
    ncol(fp_mat), "genres\n")

# ══════════════════════════════════════════════════════════════════════════════
# LABELS DES LIGNES : nom raccourci + étoiles FDR
# ══════════════════════════════════════════════════════════════════════════════
fp_row_labels <- sapply(rownames(fp_mat), function(pw) {
  p    <- pw_df$p_adj_BH[pw_df$Pathway == pw]
  star <- if (!length(p) || is.na(p)) "" else
    if (p < 0.01) " **" else " *"
  short <- ifelse(nchar(pw) > 42,
                  paste0(substr(pw, 1, 39), "..."), pw)
  paste0(short, star)
})

# ══════════════════════════════════════════════════════════════════════════════
# DÉCOUPAGE DES LIGNES PAR GROUPE FONCTIONNEL (PAL_MAJOR)
# ══════════════════════════════════════════════════════════════════════════════
fp_row_cats <- sapply(rownames(fp_mat), function(p) {
  cx <- meta_ko$Category[!is.na(meta_ko$Pathway) &
                           trimws(meta_ko$Pathway) == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
fp_row_cats[is.na(fp_row_cats) | fp_row_cats == ""] <- "OTHERS"
fp_row_major <- cat_to_major[fp_row_cats]
fp_row_major[is.na(fp_row_major)] <- "Stress Response"
fp_row_split <- factor(fp_row_major, levels = names(PAL_MAJOR))

# ══════════════════════════════════════════════════════════════════════════════
# ANNOTATION DU HAUT : couleur genre + barplot n génomes
# ══════════════════════════════════════════════════════════════════════════════
# Nombre de génomes uniques par genre dans les groupes co-occurrents
n_genomes_vec <- fp_long %>%
  distinct(sample, Genus) %>%
  count(Genus, name = "n") %>%
  { setNames(.$n, .$Genus) }

# Réordonner pour correspondre aux colonnes de la matrice
n_genomes_vec <- n_genomes_vec[colnames(fp_mat)]
n_genomes_vec[is.na(n_genomes_vec)] <- 0

top_ann_fp <- HeatmapAnnotation(
  Genus = colnames(fp_mat),
  `N génomes` = anno_barplot(
    n_genomes_vec,
    bar_width  = 0.8,
    gp         = gpar(fill = "grey40", col = NA),
    height     = unit(1.5, "cm"),
    axis_param = list(side        = "right",
                      labels_rot  = 0,
                      gp          = gpar(fontsize = 7))
  ),
  col = list(
    Genus = safe_colors(colnames(fp_mat), PAL_GENUS)
  ),
  show_annotation_name     = TRUE,
  annotation_name_side     = "left",
  annotation_name_gp       = gpar(fontsize = 8, fontface = "bold"),
  show_legend              = FALSE,
  annotation_legend_param  = list()
)

# ══════════════════════════════════════════════════════════════════════════════
# ANNOTATION DE GAUCHE : groupe fonctionnel (PAL_MAJOR)
# ══════════════════════════════════════════════════════════════════════════════
left_ann_fp <- rowAnnotation(
  Group = fp_row_split,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

# ══════════════════════════════════════════════════════════════════════════════
# ÉCHELLE DE COULEURS : viridis divergeant centré sur 0
# Plafonnée au 95e percentile des valeurs absolues non nulles
# (même logique que la Section 15b)
# ══════════════════════════════════════════════════════════════════════════════
fp_cap <- quantile(abs(fp_mat[fp_mat != 0]), 0.95, na.rm = TRUE)
fp_col <- colorRamp2(
  seq(-fp_cap, fp_cap, length.out = 11),
  viridis(11, option = "viridis")
)
cat("Plafond échelle de couleurs (95e pct):", round(fp_cap, 2), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# DIMENSIONNEMENT DYNAMIQUE DES CELLULES
# ══════════════════════════════════════════════════════════════════════════════
n_r_fp <- nrow(fp_mat)
n_c_fp <- ncol(fp_mat)
c_h_fp <- max(6,  min(12, 200 / n_r_fp))
c_w_fp <- max(10, min(20, 250 / n_c_fp))

# ══════════════════════════════════════════════════════════════════════════════
# CONSTRUCTION DU HEATMAP
# ══════════════════════════════════════════════════════════════════════════════
ht_fp <- Heatmap(
  fp_mat,
  name              = "CLR deviation\nfrom group mean",
  col               = fp_col,
  
  # Annotations
  top_annotation    = top_ann_fp,
  left_annotation   = left_ann_fp,
  
  # Découpage des lignes par groupe fonctionnel
  row_split         = fp_row_split,
  row_labels        = fp_row_labels,
  
  # Clustering : lignes fixes (ordre SD_vs_null), colonnes groupées
  cluster_rows          = FALSE,
  cluster_columns       = TRUE,
  cluster_row_slices    = FALSE,
  show_row_dend         = FALSE,
  show_column_dend      = TRUE,
  
  # Noms
  show_column_names = TRUE,
  show_row_names    = TRUE,
  column_names_rot  = 45,
  column_names_gp   = gpar(fontsize = 9,  fontface = "bold.italic"),
  row_names_gp      = gpar(fontsize = max(6, min(9, c_h_fp * 0.85)),
                           fontface = "bold"),
  row_title_gp      = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp   = gpar(fontsize = 10, fontface = "bold"),
  
  # Dimensions
  width  = unit(n_c_fp * c_w_fp, "mm"),
  height = unit(n_r_fp * c_h_fp, "mm"),
  
  border    = TRUE,
  row_gap   = unit(2, "mm"),
  column_gap = unit(1, "mm"),
  
  # Légende
  heatmap_legend_param = list(
    title         = "CLR deviation\n(genome - group mean)",
    legend_height = unit(5, "cm"),
    at            = c(-fp_cap, -fp_cap / 2, 0, fp_cap / 2, fp_cap),
    labels        = c(
      paste0("-", round(fp_cap, 1), "\n(below group avg)"),
      paste0("-", round(fp_cap / 2, 1)),
      "0",
      paste0("+", round(fp_cap / 2, 1)),
      paste0("+", round(fp_cap, 1), "\n(above group avg)")
    )
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# SAUVEGARDE
# ══════════════════════════════════════════════════════════════════════════════
pdf_w_fp <- (n_c_fp * c_w_fp) / 25.4 + 7.0
pdf_h_fp <- (n_r_fp * c_h_fp) / 25.4 + 5.0

pdf("heatmap_genus_pathway_fingerprint.pdf",
    width = pdf_w_fp, height = pdf_h_fp)

draw(ht_fp,
     merge_legend           = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     padding                = unit(c(2, 2, 2, 2), "mm"))

grid.text(
  paste0("Metabolic functional fingerprint of co-occurring genera\n",
         "Top ", N_PATHWAYS_FP,
         " pathways ranked by within-group SD above null (FDR < 0.05)"),
  x  = 0.5, y = 0.99,
  just = c("centre", "top"),
  gp = gpar(fontsize = 10, fontface = "bold")
)

grid.text(
  paste0(
    "Values = mean CLR deviation from co-occurring group mean ",
    "(positive = above group average; negative = below group average).\n",
    "Columns clustered by Euclidean distance on mean deviation profiles. ",
    "Rows fixed in descending SD-above-null order.\n",
    "** FDR < 0.01   * FDR < 0.05   (within-group SD permutation test, n = 999, BH correction)"
  ),
  x    = 0.01, y = 0.005,
  just = c("left", "bottom"),
  gp   = gpar(fontsize = 6.5, col = "grey40")
)

dev.off()
cat("Saved heatmap_genus_pathway_fingerprint.pdf (",
    round(pdf_w_fp, 1), "x", round(pdf_h_fp, 1), "inches)\n")

# ── Résumé console ────────────────────────────────────────────────────────────
cat("\n── Résumé : déviation moyenne par genre (toutes voies confondues) ──\n")
genus_summary <- fp_long %>%
  filter(Pathway %in% top_pw_fp) %>%
  group_by(Genus) %>%
  summarise(
    mean_dev_all_pw  = round(mean(CLR_dev, na.rm = TRUE), 3),
    pct_above_avg    = round(mean(CLR_dev > 0, na.rm = TRUE) * 100, 1),
    n_genomes        = n_distinct(sample),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_dev_all_pw))

print(genus_summary, n = Inf)
write.csv(genus_summary, "fingerprint_genus_summary.csv", row.names = FALSE)
cat("Saved fingerprint_genus_summary.csv\n")

cat("\n=== Section 15e complete ===\n")
cat("  heatmap_genus_pathway_fingerprint.pdf\n")
cat("  fingerprint_genus_summary.csv\n")



# ══════════════════════════════════════════════════════════════════════════════
# FINAL SECTION — CONVERT ALL PDF OUTPUTS TO PNG
# Scans the working directory for every PDF produced by this script and saves
# a 300 DPI PNG copy into a PNG/ subfolder.
# ══════════════════════════════════════════════════════════════════════════════
library(pdftools)
library(png)

DPI        <- 300
PNG_FOLDER <- "PNG"
WD         <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Final bioinfo 2026/Final results"

out_dir <- file.path(path.expand(WD), PNG_FOLDER)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pdf_files <- list.files(path.expand(WD), pattern = "\\.pdf$",
                        full.names = TRUE, ignore.case = TRUE)

if (length(pdf_files) == 0) {
  cat("No PDF files found in", WD, "\n")
} else {
  cat("\nConverting", length(pdf_files), "PDF(s) to PNG (300 DPI)...\n")
  for (pdf_path in pdf_files) {
    stem    <- tools::file_path_sans_ext(basename(pdf_path))
    n_pages <- pdf_info(pdf_path)$pages
    tryCatch({
      for (i in seq_len(n_pages)) {
        img      <- pdf_render_page(pdf_path, page = i, dpi = DPI, numeric = FALSE)
        suffix   <- if (n_pages == 1) ".png" else paste0("_page_", i, ".png")
        out_path <- file.path(out_dir, paste0(stem, suffix))
        writePNG(img, target = out_path)
      }
      cat("  v", basename(pdf_path), "\n")
    }, error = function(e) {
      cat("  x", basename(pdf_path), "-", e$message, "\n")
    })
  }
  cat("Done. PNGs saved to:", out_dir, "\n")
}


