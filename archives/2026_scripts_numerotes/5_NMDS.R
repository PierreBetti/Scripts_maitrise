library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(ggplot2)
library(RColorBrewer)
library(gridExtra)
library(cowplot)

# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════
mat <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
all_sample_cols <- setdiff(names(mat), meta_cols)

sample_cols <- all_sample_cols[grepl("^[A-Z]", all_sample_cols)]
cat("Samples with taxonomy:", length(sample_cols), "\n")
cat("Samples dropped (no taxonomy):", length(all_sample_cols) - length(sample_cols), "\n")

# ── Parse metadata from sample names ─────────────────────────────────────────
# Format: Genus_Aquifer_Season_barcodeX_VX
parse_sample_meta <- function(s) {
  parts   <- str_split(s, "_")[[1]]
  barcode <- parts[4]
  version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  source  <- ifelse(is_co, "co", "pure")
  data.frame(sample = s, Genus = parts[1], Aquifer = parts[2],
             Season = parts[3], Source = source, stringsAsFactors = FALSE)
}

meta_df <- bind_rows(lapply(sample_cols, parse_sample_meta))
rownames(meta_df) <- meta_df$sample

cat("\nSeason:  ");   print(table(meta_df$Season))
cat("Aquifer: ");    print(table(meta_df$Aquifer))
cat("Source:  ");    print(table(meta_df$Source))
cat("Top genera:\n"); print(sort(table(meta_df$Genus), decreasing = TRUE)[1:10])

# ── Build count matrix (samples x KOs) ───────────────────────────────────────
count_mat <- t(as.matrix(mat[, sample_cols]))
rownames(count_mat) <- sample_cols
meta_ko   <- mat[, meta_cols]

# ── Clean Pathway column ──────────────────────────────────────────────────────
meta_ko$Pathway <- sub("\\s*-->.*$", "", meta_ko$Pathway)
meta_ko$Pathway <- sub("\\s*=>.*$",  "", meta_ko$Pathway)
meta_ko$Pathway <- trimws(meta_ko$Pathway)
cat("Pathway column cleaned.\n")

# ══════════════════════════════════════════════════════════════════════════════
# COLOR PALETTES
# ══════════════════════════════════════════════════════════════════════════════
seasons  <- unique(meta_df$Season)
aquifers <- unique(meta_df$Aquifer)
genera   <- unique(meta_df$Genus)

pal_season  <- setNames(brewer.pal(max(3, length(seasons)),  "Set1")[1:length(seasons)],  seasons)
pal_aquifer <- setNames(brewer.pal(max(3, length(aquifers)), "Set2")[1:length(aquifers)], aquifers)
pal_source  <- c("pure" = "#E74C3C", "co" = "#3498DB")
pal_genus   <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(length(genera)), genera)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════

aggregate_by <- function(mat_samples_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_samples_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}

run_nmds <- function(data_mat, level_name) {
  cat("\nRunning NMDS at", level_name, "level...\n")
  set.seed(42)
  nmds <- metaMDS(data_mat, distance = "euclidean", k = 2,
                  trymax = 100, autotransform = FALSE, trace = FALSE)
  cat("  Stress:", round(nmds$stress, 4),
      ifelse(nmds$stress < 0.1, "(excellent)",
             ifelse(nmds$stress < 0.2, "(good)", "(acceptable)")), "\n")
  return(nmds)
}

# Color only
plot_nmds <- function(nmds, meta_df, color_by, level_name, palette) {
  scores_df <- as.data.frame(scores(nmds, display = "sites"))
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = color_by)) +
    geom_point(size = 3, alpha = 0.8) +
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    labs(title    = paste("NMDS -", level_name),
         subtitle = paste("Colored by", color_by, "| Stress:", round(nmds$stress, 3)),
         color    = color_by) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right", legend.text = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"))
}

# Color + shape (shape = Source)
plot_nmds_shape <- function(nmds, meta_df, color_by, level_name, palette) {
  scores_df <- as.data.frame(scores(nmds, display = "sites"))
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  scores_df$Source   <- meta_df[scores_df$sample, "Source"]
  ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = color_by, shape = Source)) +
    geom_point(size = 3.5, alpha = 0.85) +
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = c("pure" = 16, "co" = 17)) +
    labs(title    = paste("NMDS -", level_name),
         subtitle = paste("Color:", color_by, "| Shape: Source | Stress:", round(nmds$stress, 3)),
         color    = color_by, shape = "Source") +
    theme_bw(base_size = 11) +
    theme(legend.position = "right", legend.text = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"))
}

# Single shared legend using cowplot
arrange_shared_legend <- function(p1, p2, p3) {
  legend <- get_legend(p1 + theme(legend.position = "right"))
  p1 <- p1 + theme(legend.position = "none")
  p2 <- p2 + theme(legend.position = "none")
  p3 <- p3 + theme(legend.position = "none")
  plot_row <- plot_grid(p1, p2, p3, ncol = 3, align = "hv")
  plot_grid(plot_row, legend, ncol = 2, rel_widths = c(0.85, 0.15))
}

# ══════════════════════════════════════════════════════════════════════════════
# COMPUTE NMDS — ALL SAMPLES
# ══════════════════════════════════════════════════════════════════════════════
cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

nmds_cat  <- run_nmds(cat_mat,   "Category")
nmds_path <- run_nmds(path_mat,  "Pathway")
nmds_ko   <- run_nmds(count_mat, "KO")

# ══════════════════════════════════════════════════════════════════════════════
# ALL GENERA — shape = Source, split by variable
# ══════════════════════════════════════════════════════════════════════════════
pdf("NMDS_allgenera_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat,  meta_df, "Season", "Category", pal_season),
  plot_nmds_shape(nmds_path, meta_df, "Season", "Pathway",  pal_season),
  plot_nmds_shape(nmds_ko,   meta_df, "Season", "KO",       pal_season)
)
dev.off()
cat("Saved NMDS_allgenera_Season.pdf\n")

pdf("NMDS_allgenera_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat,  meta_df, "Aquifer", "Category", pal_aquifer),
  plot_nmds_shape(nmds_path, meta_df, "Aquifer", "Pathway",  pal_aquifer),
  plot_nmds_shape(nmds_ko,   meta_df, "Aquifer", "KO",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_allgenera_Aquifer.pdf\n")

pdf("NMDS_allgenera_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat,  meta_df, "Genus", "Category", pal_genus),
  plot_nmds_shape(nmds_path, meta_df, "Genus", "Pathway",  pal_genus),
  plot_nmds_shape(nmds_ko,   meta_df, "Genus", "KO",       pal_genus)
)
dev.off()
cat("Saved NMDS_allgenera_Genus.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# PURE-ONLY — split by variable
# ══════════════════════════════════════════════════════════════════════════════
pure_samples <- rownames(meta_df)[meta_df$Source == "pure"]
meta_pure    <- meta_df[pure_samples, ]
count_pure   <- count_mat[pure_samples, ]
cat("\nPure samples:", nrow(meta_pure), "\n")

cat_pure  <- aggregate_by(count_pure, "Category", meta_ko)
path_pure <- aggregate_by(count_pure, "Pathway",  meta_ko)

nmds_cat_pure  <- run_nmds(cat_pure,   "Category (pure)")
nmds_path_pure <- run_nmds(path_pure,  "Pathway (pure)")
nmds_ko_pure   <- run_nmds(count_pure, "KO (pure)")

pdf("NMDS_pure_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_pure,  meta_pure, "Season", "Category (pure)", pal_season),
  plot_nmds(nmds_path_pure, meta_pure, "Season", "Pathway (pure)",  pal_season),
  plot_nmds(nmds_ko_pure,   meta_pure, "Season", "KO (pure)",       pal_season)
)
dev.off()
cat("Saved NMDS_pure_Season.pdf\n")

pdf("NMDS_pure_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_pure,  meta_pure, "Aquifer", "Category (pure)", pal_aquifer),
  plot_nmds(nmds_path_pure, meta_pure, "Aquifer", "Pathway (pure)",  pal_aquifer),
  plot_nmds(nmds_ko_pure,   meta_pure, "Aquifer", "KO (pure)",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_pure_Aquifer.pdf\n")

pdf("NMDS_pure_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_pure,  meta_pure, "Genus", "Category (pure)", pal_genus),
  plot_nmds(nmds_path_pure, meta_pure, "Genus", "Pathway (pure)",  pal_genus),
  plot_nmds(nmds_ko_pure,   meta_pure, "Genus", "KO (pure)",       pal_genus)
)
dev.off()
cat("Saved NMDS_pure_Genus.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# CO-ONLY — split by variable
# ══════════════════════════════════════════════════════════════════════════════
co_samples <- rownames(meta_df)[meta_df$Source == "co"]
meta_co    <- meta_df[co_samples, ]
count_co   <- count_mat[co_samples, ]
cat("\nCo samples:", nrow(meta_co), "\n")

cat_co  <- aggregate_by(count_co, "Category", meta_ko)
path_co <- aggregate_by(count_co, "Pathway",  meta_ko)

nmds_cat_co  <- run_nmds(cat_co,   "Category (co)")
nmds_path_co <- run_nmds(path_co,  "Pathway (co)")
nmds_ko_co   <- run_nmds(count_co, "KO (co)")

pdf("NMDS_co_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_co,  meta_co, "Season", "Category (co)", pal_season),
  plot_nmds(nmds_path_co, meta_co, "Season", "Pathway (co)",  pal_season),
  plot_nmds(nmds_ko_co,   meta_co, "Season", "KO (co)",       pal_season)
)
dev.off()
cat("Saved NMDS_co_Season.pdf\n")

pdf("NMDS_co_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_co,  meta_co, "Aquifer", "Category (co)", pal_aquifer),
  plot_nmds(nmds_path_co, meta_co, "Aquifer", "Pathway (co)",  pal_aquifer),
  plot_nmds(nmds_ko_co,   meta_co, "Aquifer", "KO (co)",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_co_Aquifer.pdf\n")

pdf("NMDS_co_Genus.pdf", width = 24, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_co,  meta_co, "Genus", "Category (co)", pal_genus),
  plot_nmds(nmds_path_co, meta_co, "Genus", "Pathway (co)",  pal_genus),
  plot_nmds(nmds_ko_co,   meta_co, "Genus", "KO (co)",       pal_genus)
)
dev.off()
cat("Saved NMDS_co_Genus.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# PSEUDOMONAS PURE — Season + Aquifer only (Source = all pure, uninformative)
# ══════════════════════════════════════════════════════════════════════════════
ps_pure_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas" & meta_df$Source == "pure"]
meta_ps_pure    <- meta_df[ps_pure_samples, ]
count_ps_pure   <- count_mat[ps_pure_samples, ]
cat("\nPseudomonas pure samples:", nrow(meta_ps_pure), "\n")

cat_ps_pure  <- aggregate_by(count_ps_pure, "Category", meta_ko)
path_ps_pure <- aggregate_by(count_ps_pure, "Pathway",  meta_ko)

nmds_cat_ps_pure  <- run_nmds(cat_ps_pure,   "Category (Ps. pure)")
nmds_path_ps_pure <- run_nmds(path_ps_pure,  "Pathway (Ps. pure)")
nmds_ko_ps_pure   <- run_nmds(count_ps_pure, "KO (Ps. pure)")

pdf("NMDS_Pseudomonas_pure_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_ps_pure,  meta_ps_pure, "Season", "Category (Ps. pure)", pal_season),
  plot_nmds(nmds_path_ps_pure, meta_ps_pure, "Season", "Pathway (Ps. pure)",  pal_season),
  plot_nmds(nmds_ko_ps_pure,   meta_ps_pure, "Season", "KO (Ps. pure)",       pal_season)
)
dev.off()
cat("Saved NMDS_Pseudomonas_pure_Season.pdf\n")

pdf("NMDS_Pseudomonas_pure_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_ps_pure,  meta_ps_pure, "Aquifer", "Category (Ps. pure)", pal_aquifer),
  plot_nmds(nmds_path_ps_pure, meta_ps_pure, "Aquifer", "Pathway (Ps. pure)",  pal_aquifer),
  plot_nmds(nmds_ko_ps_pure,   meta_ps_pure, "Aquifer", "KO (Ps. pure)",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_Pseudomonas_pure_Aquifer.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# PSEUDOMONAS CO — Season + Aquifer only (Source = all co, uninformative)
# ══════════════════════════════════════════════════════════════════════════════
ps_co_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas" & meta_df$Source == "co"]
meta_ps_co    <- meta_df[ps_co_samples, ]
count_ps_co   <- count_mat[ps_co_samples, ]
cat("Pseudomonas co samples:", nrow(meta_ps_co), "\n")

cat_ps_co  <- aggregate_by(count_ps_co, "Category", meta_ko)
path_ps_co <- aggregate_by(count_ps_co, "Pathway",  meta_ko)

nmds_cat_ps_co  <- run_nmds(cat_ps_co,   "Category (Ps. co)")
nmds_path_ps_co <- run_nmds(path_ps_co,  "Pathway (Ps. co)")
nmds_ko_ps_co   <- run_nmds(count_ps_co, "KO (Ps. co)")

pdf("NMDS_Pseudomonas_co_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_ps_co,  meta_ps_co, "Season", "Category (Ps. co)", pal_season),
  plot_nmds(nmds_path_ps_co, meta_ps_co, "Season", "Pathway (Ps. co)",  pal_season),
  plot_nmds(nmds_ko_ps_co,   meta_ps_co, "Season", "KO (Ps. co)",       pal_season)
)
dev.off()
cat("Saved NMDS_Pseudomonas_co_Season.pdf\n")

pdf("NMDS_Pseudomonas_co_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds(nmds_cat_ps_co,  meta_ps_co, "Aquifer", "Category (Ps. co)", pal_aquifer),
  plot_nmds(nmds_path_ps_co, meta_ps_co, "Aquifer", "Pathway (Ps. co)",  pal_aquifer),
  plot_nmds(nmds_ko_ps_co,   meta_ps_co, "Aquifer", "KO (Ps. co)",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_Pseudomonas_co_Aquifer.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# PSEUDOMONAS COMBINED (pure + co) — shape = Source, split by variable
# Genus omitted (all Pseudomonas), Source shown via shape + color
# ══════════════════════════════════════════════════════════════════════════════
ps_all_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]
meta_ps_all    <- meta_df[ps_all_samples, ]
count_ps_all   <- count_mat[ps_all_samples, ]
cat("\nPseudomonas combined:", nrow(meta_ps_all), "samples",
    "(pure:", sum(meta_ps_all$Source == "pure"),
    "| co:", sum(meta_ps_all$Source == "co"), ")\n")

cat_ps_all  <- aggregate_by(count_ps_all, "Category", meta_ko)
path_ps_all <- aggregate_by(count_ps_all, "Pathway",  meta_ko)

nmds_cat_ps_all  <- run_nmds(cat_ps_all,   "Category (Ps. all)")
nmds_path_ps_all <- run_nmds(path_ps_all,  "Pathway (Ps. all)")
nmds_ko_ps_all   <- run_nmds(count_ps_all, "KO (Ps. all)")

pdf("NMDS_Pseudomonas_combined_Season.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat_ps_all,  meta_ps_all, "Season", "Category (Ps. all)", pal_season),
  plot_nmds_shape(nmds_path_ps_all, meta_ps_all, "Season", "Pathway (Ps. all)",  pal_season),
  plot_nmds_shape(nmds_ko_ps_all,   meta_ps_all, "Season", "KO (Ps. all)",       pal_season)
)
dev.off()
cat("Saved NMDS_Pseudomonas_combined_Season.pdf\n")

pdf("NMDS_Pseudomonas_combined_Aquifer.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat_ps_all,  meta_ps_all, "Aquifer", "Category (Ps. all)", pal_aquifer),
  plot_nmds_shape(nmds_path_ps_all, meta_ps_all, "Aquifer", "Pathway (Ps. all)",  pal_aquifer),
  plot_nmds_shape(nmds_ko_ps_all,   meta_ps_all, "Aquifer", "KO (Ps. all)",       pal_aquifer)
)
dev.off()
cat("Saved NMDS_Pseudomonas_combined_Aquifer.pdf\n")

pdf("NMDS_Pseudomonas_combined_Source.pdf", width = 22, height = 6)
arrange_shared_legend(
  plot_nmds_shape(nmds_cat_ps_all,  meta_ps_all, "Source", "Category (Ps. all)", pal_source),
  plot_nmds_shape(nmds_path_ps_all, meta_ps_all, "Source", "Pathway (Ps. all)",  pal_source),
  plot_nmds_shape(nmds_ko_ps_all,   meta_ps_all, "Source", "KO (Ps. all)",       pal_source)
)
dev.off()
cat("Saved NMDS_Pseudomonas_combined_Source.pdf\n")

cat("\n=== All NMDS plots saved ===\n")
cat("All genera:           NMDS_allgenera_Season/Aquifer/Genus.pdf\n")
cat("Pure only:            NMDS_pure_Season/Aquifer/Genus.pdf\n")
cat("Co only:              NMDS_co_Season/Aquifer/Genus.pdf\n")
cat("Pseudomonas pure:     NMDS_Pseudomonas_pure_Season/Aquifer.pdf\n")
cat("Pseudomonas co:       NMDS_Pseudomonas_co_Season/Aquifer.pdf\n")
cat("Pseudomonas combined: NMDS_Pseudomonas_combined_Season/Aquifer/Source.pdf\n")