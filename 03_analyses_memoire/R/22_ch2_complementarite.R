# ============================================================================
#  22_ch2_complementarite.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 22_ch2_complementarite.R\n------------------------------------------------------------------\n")

exiger("22_ch2_complementarite.R", "01_data.R", c("meta_df", "count_mat", "meta_ko"))

# ==============================================================================
# FUNCTIONAL COMPLEMENTARITY TEST
# ==============================================================================
cat("\n=== Functional complementarity ===\n")

# -- Subset --------------------------------------------------------------------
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

# -- Aggregate to pathway level ------------------------------------------------
path_comp <- round(aggregate_by(count_comp, "Pathway", meta_ko), 10)

# -- Pathway names -------------------------------------------------------------
colnames(path_comp) <- trimws(colnames(path_comp))
pathway_names       <- colnames(path_comp)

dup_pathways <- pathway_names[duplicated(pathway_names)]
if (length(dup_pathways) > 0) {
  cat("WARNING: duplicate pathway names after trimming - deduplicating:\n")
  print(dup_pathways)
  pathway_names <- pathway_names[!duplicated(pathway_names)]
  path_comp     <- path_comp[, pathway_names, drop = FALSE]
  cat("Pathways after deduplication:", length(pathway_names), "\n")
} else {
  cat("No duplicate pathway names found.\n")
}

cat("Pathways:", length(pathway_names), "| Samples:", nrow(path_comp), "\n\n")

community <- paste(meta_comp$Aquifer, meta_comp$Season)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
# -- Mean pairwise Spearman rho ------------------------------------------------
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

# -- Mean within-group SD for one pathway --------------------------------------
compute_within_group_sd <- function(path_mat, meta, pairs, pw) {
  sapply(pairs, function(p) {
    idx <- which(meta$pair_id == p)
    if (length(idx) < 2) return(NA_real_)
    sd(path_mat[idx, pw], na.rm = TRUE)
  })
}

# ==============================================================================
# TEST (A) - GLOBAL SPEARMAN RHO
# ==============================================================================
pair_rho_df  <- compute_pair_rho(path_comp, meta_comp, valid_pairs)
obs_mean_rho <- mean(pair_rho_df$rho, na.rm = TRUE)

cat("-- Per-group Spearman rho --\n")
print(pair_rho_df[, c("pair_id", "n_genomes", "genera",
                      "aquifer", "season", "rho")])
cat("\nObserved mean within-group rho:", round(obs_mean_rho, 4), "\n")
cat("Groups with rho < 0 (complementary):",
    sum(pair_rho_df$rho < 0, na.rm = TRUE), "/", nrow(pair_rho_df), "\n\n")

# -- Permutation null ----------------------------------------------------------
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

cat("-- Permutation test (n =", length(perm_rhos), "permutations) --\n")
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

# -- Save ----------------------------------------------------------------------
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

# ==============================================================================
# TEST (B) - PER-PATHWAY WITHIN-GROUP SD
# ==============================================================================
cat("\n-- Per-pathway within-group SD permutation test --\n")

obs_sd_per_pathway <- sapply(pathway_names, function(pw) {
  sds <- compute_within_group_sd(path_comp, meta_comp, valid_pairs, pw)
  mean(sds, na.rm = TRUE)
})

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

# ==============================================================================
# RÉPARTITION FONCTIONNELLE DES VOIES DIFFÉRENCIÉES
# ==============================================================================
cat("\n-- Repartition fonctionnelle des voies differenciees --\n")

categorie_de_voie <- function(voies) {
  vapply(voies, function(p) {
    cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
    if (!length(cx)) return("OTHERS")
    names(sort(table(cx), decreasing = TRUE))[1]
  }, character(1))
}

pw_df$Category <- categorie_de_voie(pw_df$Pathway)
pw_df$Groupe   <- cat_to_major[pw_df$Category]
pw_df$Groupe[is.na(pw_df$Groupe)] <- "Stress Response"

est_sig <- !is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05

# -- Par groupe fonctionnel---------------------------------------------------
niv_g   <- names(PAL_MAJOR)
repart  <- data.frame(
  Groupe  = niv_g,
  testees = as.vector(table(factor(pw_df$Groupe,          levels = niv_g))),
  sig     = as.vector(table(factor(pw_df$Groupe[est_sig], levels = niv_g))),
  stringsAsFactors = FALSE
)
repart$part_du_groupe <- round(repart$sig / repart$testees, 3)
repart$part_des_sig   <- round(repart$sig / sum(repart$sig), 3)

cat("\nVoies testees :", nrow(pw_df),
    "| significatives (FDR < 0,05) :", sum(est_sig), "\n\n")
print(repart, row.names = FALSE)

tab_g <- rbind(sig = repart$sig, non_sig = repart$testees - repart$sig)
colnames(tab_g) <- repart$Groupe
ft_g <- fisher.test(tab_g, simulate.p.value = TRUE, B = 20000)
cat("\nFisher (concentration par groupe fonctionnel) : p =",
    signif(ft_g$p.value, 3),
    ifelse(ft_g$p.value < 0.05,
           "-> repartition inegale entre groupes",
           "-> repartition compatible avec le hasard"), "\n")
note_effectif("ch2_voies_sig", sum(est_sig),
              paste("sur", nrow(pw_df), "voies testees"))
note_effectif("ch2_repartition_groupes", signif(ft_g$p.value, 3),
              "Fisher, 3 groupes fonctionnels")

# -- Par catégorie KEGG --------------------------------------------------------
niv_c  <- sort(unique(pw_df$Category))
repc   <- data.frame(
  Categorie = niv_c,
  testees   = as.vector(table(factor(pw_df$Category,          levels = niv_c))),
  sig       = as.vector(table(factor(pw_df$Category[est_sig], levels = niv_c))),
  stringsAsFactors = FALSE
)
repc$part <- round(repc$sig / repc$testees, 3)
repc      <- repc[order(-repc$sig, -repc$part), ]

cat("\nPar categorie KEGG :\n")
print(repc[repc$testees > 0, ], row.names = FALSE)

ft_c <- fisher.test(rbind(repc$sig, repc$testees - repc$sig),
                    simulate.p.value = TRUE, B = 20000)
cat("\nFisher (concentration par categorie) : p =", signif(ft_c$p.value, 3), "\n")

# -- Top 20 voies --------------------------------------------------------------
cat("\nVingt voies au plus fort exces d'ecart-type intra-groupe :\n")
print(head(pw_df[est_sig, c("Pathway", "Groupe", "SD_vs_null", "p_adj_BH")], 20),
      row.names = FALSE)

write.csv(repart, "ch2_repartition_groupes_fonctionnels.csv", row.names = FALSE)
write.csv(repc,   "ch2_repartition_categories.csv",           row.names = FALSE)
cat("\nSaved ch2_repartition_groupes_fonctionnels.csv\n")
cat("Saved ch2_repartition_categories.csv\n")

# ==============================================================================
# COMPLEMENTARITY HEATMAP
# ==============================================================================
cat("\nBuilding complementarity heatmap...\n")

# -- Top 30 pathways -----------------------------------------------------------
top30_comp <- names(sort(apply(path_comp, 2, var),
                         decreasing = TRUE))[1:min(30, ncol(path_comp))]

# -- Deviation from group mean -------------------------------------------------
dev_mat <- sapply(rownames(meta_comp), function(s) {
  p        <- meta_comp[s, "pair_id"]
  idx      <- which(meta_comp$pair_id == p)
  grp_mean <- colMeans(path_comp[idx, top30_comp, drop = FALSE])
  path_comp[s, top30_comp] - grp_mean
})
rownames(dev_mat) <- top30_comp

# -- Row labels ----------------------------------------------------------------
row_labels_comp <- sapply(top30_comp, function(pw) {
  p <- pw_df$p_adj_BH[pw_df$Pathway == pw]
  if (length(p) == 0 || is.na(p)) return(pw)
  if (p < 0.01) return(paste0(pw, " **"))
  if (p < 0.05) return(paste0(pw, " *"))
  return(pw)
})
rownames(dev_mat) <- row_labels_comp

# -- Row functional group ------------------------------------------------------
path_cats_comp <- sapply(top30_comp, function(p) {
  cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
  if (!length(cx)) return("OTHERS")
  names(sort(table(cx), decreasing = TRUE))[1]
})
path_cats_comp[is.na(path_cats_comp) | path_cats_comp == ""] <- "OTHERS"
row_major_comp <- cat_to_major[path_cats_comp]
row_major_comp[is.na(row_major_comp)] <- "Stress Response"
row_split_comp <- factor(row_major_comp, levels = names(PAL_MAJOR))

# -- Column split --------------------------------------------------------------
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

# -- Colour scale --------------------------------------------------------------

dev_max <- max(abs(dev_mat), na.rm = TRUE)

dev_cap <- quantile(abs(dev_mat), 0.95, na.rm = TRUE)
dev_col <- colorRamp2(
  seq(-dev_cap, dev_cap, length.out = 11),
  viridis(11, option = "viridis")
)
cat("Colour scale capped at 95th percentile:",
    round(dev_cap, 2), "(max:", round(dev_max, 2), ")\n")

# -- Annotations ---------------------------------------------------------------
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

# -- Dynamic cell sizing -------------------------------------------------------
n_c_comp <- ncol(dev_mat); n_r_comp <- nrow(dev_mat)
c_w_comp <- max(4, min(10, 120 / n_c_comp))
c_h_comp <- max(4, min(10, 150 / n_r_comp))

# -- Build heatmap -------------------------------------------------------------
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


# -- Save ----------------------------------------------------------------------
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

