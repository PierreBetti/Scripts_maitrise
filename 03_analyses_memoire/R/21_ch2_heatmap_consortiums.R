# ============================================================================
#  21_ch2_heatmap_consortiums.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 21_ch2_heatmap_consortiums.R\n------------------------------------------------------------------\n")

exiger("21_ch2_heatmap_consortiums.R", "01_data.R", c("meta_df", "count_mat", "meta_ko"))

# ==============================================================================
# CONSORTIUM HEATMAP
# ==============================================================================
cat("\n=== Co heatmap with nested pair grouping ===\n")

co_samp     <- rownames(meta_df)[meta_df$Source == "co"]
meta_co_ht  <- meta_df[co_samp, ]
count_co_ht <- count_mat[co_samp, ]

# -- Groups with >= 2 genomes --------------------------------------------------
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

# -- Top 30 pathways -----------------------------------------------------------
path_co_ht  <- aggregate_heatmap(count_co_ht, "Pathway", meta_ko)
feat_var_co <- apply(path_co_ht, 2, var)
top30_co    <- names(sort(feat_var_co, decreasing = TRUE))[1:min(30, ncol(path_co_ht))]
plot_mat_co <- t(path_co_ht[, top30_co])

# -- Remove zero-variance samples ----------------------------------------------
sv_co       <- apply(plot_mat_co, 2, var)
keep_co     <- intersect(names(sv_co[sv_co > 0]), rownames(meta_co_ht))
plot_mat_co <- plot_mat_co[, keep_co, drop = FALSE]
meta_co_ht  <- meta_co_ht[keep_co, ]
cat("Co samples after variance filter:", ncol(plot_mat_co), "\n")

# -- Row functional group ------------------------------------------------------
path_cats_co <- sapply(top30_co, function(p) {
  cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_co[is.na(path_cats_co) | path_cats_co == ""] <- "OTHERS"
row_major_co <- cat_to_major[path_cats_co]
row_major_co[is.na(row_major_co)] <- "Stress Response"
row_split_co <- factor(row_major_co, levels = names(PAL_MAJOR))

# -- Column split --------------------------------------------------------------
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

slice_order <- col_split_nested %>%
  mutate(col_idx = seq_len(nrow(.))) %>%
  arrange(Community, Group) %>%
  select(Community, Group) %>%
  distinct()

n_slices <- nrow(slice_order)
cat("Unique column slices:", n_slices, "\n")
print(slice_order)

gap_mm <- sapply(2:n_slices, function(i) {
  if (as.character(slice_order$Community[i]) !=
      as.character(slice_order$Community[i - 1])) 5 else 1
})
col_gap_units <- unit(gap_mm, "mm")
cat("Gap vector (mm):", gap_mm, "\n")

# -- Annotations ---------------------------------------------------------------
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

# -- Dynamic cell sizing -------------------------------------------------------
n_c_co <- ncol(plot_mat_co); n_r_co <- nrow(plot_mat_co)
c_w_co <- max(4, min(10, 120 / n_c_co))
c_h_co <- max(4, min(10, 150 / n_r_co))

# -- Build heatmap -------------------------------------------------------------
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

# -- Save ----------------------------------------------------------------------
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

