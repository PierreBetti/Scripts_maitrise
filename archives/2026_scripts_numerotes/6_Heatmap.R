library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(viridis)
library(grid)
library(omu)

# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════
mat <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
all_sample_cols <- setdiff(names(mat), meta_cols)
sample_cols     <- all_sample_cols[grepl("^[A-Z]", all_sample_cols)]

cat("Samples with taxonomy:", length(sample_cols), "\n")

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

count_mat <- t(as.matrix(mat[, sample_cols]))
rownames(count_mat) <- sample_cols
colnames(count_mat) <- mat$ko
meta_ko <- mat[, meta_cols]

meta_ko$Pathway <- sub("\\s*-->.*$", "", meta_ko$Pathway)
meta_ko$Pathway <- sub("\\s*=>.*$",  "", meta_ko$Pathway)
meta_ko$Pathway <- trimws(meta_ko$Pathway)
cat("Pathway column cleaned.\n")

# ══════════════════════════════════════════════════════════════════════════════
# MAJOR CATEGORY GROUPS
# ══════════════════════════════════════════════════════════════════════════════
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

# Map each Category to its major group
cat_to_major <- setNames(
  rep(names(major_groups), sapply(major_groups, length)),
  unlist(major_groups)
)

# ══════════════════════════════════════════════════════════════════════════════
# COLOR PALETTES
# ══════════════════════════════════════════════════════════════════════════════
seasons  <- sort(unique(meta_df$Season))
aquifers <- sort(unique(meta_df$Aquifer))
genera   <- sort(unique(meta_df$Genus))

pal_season  <- setNames(brewer.pal(max(3, length(seasons)),  "Set1")[seq_along(seasons)],  seasons)
pal_aquifer <- setNames(brewer.pal(max(3, length(aquifers)), "Set2")[seq_along(aquifers)], aquifers)
pal_genus   <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(length(genera)), genera)
pal_major   <- c(
  "Resource Gathering"     = "#2E86AB",
  "Community Interactions" = "#A23B72",
  "Stress Response"        = "#F18F01"
)

# Viridis CLR color scale
body_col <- colorRamp2(
  seq(-3, 3, length.out = 9),
  viridis(9, option = "viridis")
)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
aggregate_by <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}

safe_colors <- function(values, palette) {
  present <- sort(unique(as.character(values)))
  present <- present[present %in% names(palette)]
  palette[present]
}

# Get major group for a vector of categories
get_major_group <- function(cats) {
  mg <- cat_to_major[as.character(cats)]
  mg[is.na(mg)] <- "Stress Response"   # fallback for unknowns
  as.character(mg)
}

plot_complex_heatmap <- function(data_mat, meta_sub, top_n, feat_label,
                                 title = NULL, filename, meta_ko = NULL) {
  
  # ── Select top N most variable features ────────────────────────────────────
  feature_var <- apply(data_mat, 2, var)
  top_ids     <- names(sort(feature_var, decreasing = TRUE))[seq_len(min(top_n, ncol(data_mat)))]
  plot_mat    <- t(data_mat[, top_ids])   # features x samples
  
  # ── Row labels and category mapping ────────────────────────────────────────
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
  
  row_cats <- ifelse(is.na(row_cats) | trimws(row_cats) == "", "OTHERS", as.character(row_cats))
  
  # ── Row split by major group ────────────────────────────────────────────────
  row_major <- get_major_group(row_cats)
  row_split <- factor(row_major, levels = names(pal_major))
  
  # ── Remove zero-variance samples ───────────────────────────────────────────
  sample_var   <- apply(plot_mat, 2, var)
  keep_samples <- intersect(colnames(plot_mat)[sample_var > 0], rownames(meta_sub))
  plot_mat     <- plot_mat[, keep_samples, drop = FALSE]
  meta_sub     <- meta_sub[keep_samples, , drop = FALSE]
  cat("  Samples after variance filter:", ncol(plot_mat), "\n")
  
  if (ncol(plot_mat) < 2) {
    cat("  Skipping - not enough samples\n"); return(invisible(NULL))
  }
  
  # ── Column split: Aquifer x Season ─────────────────────────────────────────
  col_split <- factor(
    paste(meta_sub$Aquifer, meta_sub$Season, sep = "\n"),
    levels = c(
      paste(aquifers[1], seasons[1], sep = "\n"),
      paste(aquifers[1], seasons[2], sep = "\n"),
      paste(aquifers[2], seasons[1], sep = "\n"),
      paste(aquifers[2], seasons[2], sep = "\n")
    )
  )
  
  # ── Top annotation: Aquifer + Season only — no annotation name labels ────────
  top_ann <- HeatmapAnnotation(
    Aquifer = meta_sub$Aquifer,
    Season  = meta_sub$Season,
    col     = list(
      Aquifer = safe_colors(meta_sub$Aquifer, pal_aquifer),
      Season  = safe_colors(meta_sub$Season,  pal_season)
    ),
    show_annotation_name = FALSE,   # remove "Aquifer" / "Season" labels
    show_legend          = TRUE,
    annotation_legend_param = list(
      Aquifer = list(title = "Aquifer"),
      Season  = list(title = "Season")
    )
  )
  
  # ── Bottom annotation: Genus as plain text only, no color bar ──────────────
  bot_ann <- HeatmapAnnotation(
    Genus = anno_text(
      meta_sub$Genus,
      rot            = 90,
      just           = "right",
      gp             = gpar(fontsize = 7, fontface = "bold")
    ),
    show_annotation_name = FALSE    # remove "Genus" label
  )
  
  # ── Left annotation: major group color bar — no label ──────────────────────
  left_ann <- rowAnnotation(
    Group = row_split,
    col   = list(Group = pal_major),
    show_annotation_name = FALSE,
    show_legend          = TRUE,
    width                = unit(3, "mm")
  )
  
  # ── Dynamic cell dimensions ───────────────────────────────────────────────
  # Scale cell size: wider/taller when few samples/features, tighter when many
  n_cols   <- ncol(plot_mat)
  n_rows   <- nrow(plot_mat)
  cell_w   <- max(3, min(8,  120 / n_cols))   # 3-8mm, shrinks with more cols
  cell_h   <- max(4, min(10, 150 / n_rows))   # 4-10mm, shrinks with more rows
  
  # Row name font scales with cell height so they always fit
  row_fs   <- max(5, min(9, cell_h * 1.1))
  
  # ── Build heatmap ─────────────────────────────────────────────────────────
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
    row_title_gp            = gpar(fontsize = 9,  fontface = "bold"),
    column_title_gp         = gpar(fontsize = 10, fontface = "bold"),
    border                  = TRUE,
    row_gap                 = unit(2, "mm"),
    column_gap              = unit(2, "mm"),
    heatmap_legend_param = list(
      title          = "CLR value",
      legend_height  = unit(3, "cm")
    )
  )
  
  # ── Save — tight margins, size driven by heatmap content ─────────────────
  # Convert mm to inches for PDF, add fixed margins for annotations + legend
  margin_w <- 5    # inches: row names + legend + left annotation
  margin_h <- 3.5  # inches: top + bottom annotations
  pdf_w    <- (n_cols * cell_w) / 25.4 + margin_w
  pdf_h    <- (n_rows * cell_h) / 25.4 + margin_h
  pdf(filename, width = pdf_w, height = pdf_h)
  draw(ht, merge_legend = TRUE,
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       padding = unit(c(2, 2, 2, 2), "mm"))   # tight uniform padding
  dev.off()
  cat("  Saved", filename, "(", round(pdf_w, 1), "x", round(pdf_h, 1), "inches )\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# DEFINE SUBSETS
# ══════════════════════════════════════════════════════════════════════════════
subsets <- list(
  all         = list(samples = rownames(meta_df),
                     label   = "All samples"),
  pure        = list(samples = rownames(meta_df)[meta_df$Source == "pure"],
                     label   = "Pure"),
  co          = list(samples = rownames(meta_df)[meta_df$Source == "co"],
                     label   = "Co"),
  ps_pure     = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas" & meta_df$Source == "pure"],
                     label   = "Pseudomonas pure"),
  ps_co       = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas" & meta_df$Source == "co"],
                     label   = "Pseudomonas co"),
  ps_combined = list(samples = rownames(meta_df)[meta_df$Genus == "Pseudomonas"],
                     label   = "Pseudomonas combined")
)

# ══════════════════════════════════════════════════════════════════════════════
# RUN HEATMAPS
# ══════════════════════════════════════════════════════════════════════════════
for (subset_name in names(subsets)) {
  s         <- subsets[[subset_name]]
  samples   <- s$samples
  label     <- s$label
  meta_sub  <- meta_df[samples, ]
  count_sub <- count_mat[samples, ]
  
  cat("\n== Subset:", label, "(", length(samples), "samples ) ==\n")
  
  # Category
  cat("\n  Level: Category\n")
  cat_sub <- aggregate_by(count_sub, "Category", meta_ko)
  plot_complex_heatmap(
    data_mat   = cat_sub,
    meta_sub   = meta_sub,
    top_n      = ncol(cat_sub),
    feat_label = "Category",
    filename   = paste0("heatmap_", subset_name, "_category.pdf")
  )
  
  # Pathway
  cat("\n  Level: Pathway\n")
  path_sub <- aggregate_by(count_sub, "Pathway", meta_ko)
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
cat("PDFs: heatmap_{subset}_{level}.pdf\n")
