# ============================================================================
#  23_ch2_figures.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 23_ch2_figures.R\n------------------------------------------------------------------\n")

exiger("23_ch2_figures.R", "22_ch2_complementarite.R", c("meta_df", "meta_ko"))

cat("\n=== Complementarity visualization panel ===\n")

if (!requireNamespace("ggrepel", quietly = TRUE))
  install.packages("ggrepel")
library(ggrepel)

# -- Shared theme --------------------------------------------------------------
theme_comp <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text       = element_text(face = "bold", size = 9),
    legend.position  = "right"
  )

PAL_SIG <- c(
  "FDR < 0.01"  = "#B2182B",   
  "FDR < 0.05"  = "#F4A582",   
  "not significant" = "grey70"
)

sanitize_label <- function(x) {
  x <- gsub("\u03B2", "beta",  x)
  x <- gsub("\u03B1", "alpha", x)
  x <- gsub("\u03B3", "gamma", x)
  x <- gsub("\u2013",  "-",    x)
  x <- gsub("\u2014",  "-",    x)
  x <- gsub("\u2212",  "-",    x)
  x <- gsub("\u2019",  "'",    x)
  x
}

# ==============================================================================
# FIGURE : PATHWAY DIFFERENTIATION BAR CHART
# ==============================================================================
cat("Building Figure 1: bar chart...\n")

bar_df <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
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

# ==============================================================================
# FIGURE : SLOPE / DOT PLOT
# ==============================================================================
cat("Building Figure 2: slope/dot plot...\n")

top_sig <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  arrange(desc(SD_vs_null)) %>%
  slice_head(n = 8)

if (nrow(top_sig) == 0) {
  cat("No significant pathways - skipping slope plot.\n")
} else {
  cat("Pathways used in slope plot:\n")
  print(top_sig[, c("Pathway", "obs_mean_SD", "null_mean_SD",
                    "SD_vs_null", "p_adj_BH")])
  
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
  
  genus_order <- slope_data %>%
    group_by(Genus) %>%
    summarise(med = median(deviation, na.rm = TRUE), .groups = "drop") %>%
    arrange(med) %>%
    pull(Genus)
  slope_data$Genus <- factor(slope_data$Genus, levels = genus_order)
  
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
  
  facet_levels <- slope_data %>%
    distinct(Pathway, facet_label, SD_vs_null) %>%
    arrange(desc(SD_vs_null)) %>%
    pull(facet_label)
  slope_data$facet_label <- factor(slope_data$facet_label,
                                   levels = facet_levels)
  
  n_cols_slope <- 2
  n_rows_slope <- ceiling(nrow(top_sig) / n_cols_slope)
  
  LEGEND_NROW <- 3
  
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
               ncol   = 4) +
    labs(
      title    = "Within-group functional compensation - top differentiated pathways",
      subtitle = paste0(nrow(top_sig), " pathways with significantly higher within-group",
                        " variation than random (FDR < 0.05)"),
      x        = NULL,                 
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
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank(),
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

# ==============================================================================
# FIGURE : OBSERVED vs NULL SD SCATTERPLOT
# ==============================================================================
scatter_df <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  mutate(
    sig_tier = dplyr::case_when(
      p_adj_BH < 0.01 ~ "FDR < 0.01",
      p_adj_BH < 0.05 ~ "FDR < 0.05"
    ),
    sig_tier = factor(sig_tier, levels = c("FDR < 0.01", "FDR < 0.05")),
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
    point_label = ifelse(nchar(Pathway) > 35,
                         paste0(substr(Pathway, 1, 32), "..."),
                         Pathway)
  )

scatter_df <- scatter_df %>%
  mutate(point_label = sanitize_label(point_label),
         Pathway     = sanitize_label(Pathway))

cat("Significant pathways in scatter:", nrow(scatter_df), "\n")

axis_min <- min(c(scatter_df$obs_mean_SD, scatter_df$null_mean_SD),
                na.rm = TRUE) * 0.97
axis_max <- max(c(scatter_df$obs_mean_SD, scatter_df$null_mean_SD),
                na.rm = TRUE) * 1.03

p3 <- ggplot(scatter_df,
             aes(x    = null_mean_SD,
                 y    = obs_mean_SD,
                 color = MajorGroup,
                 shape = sig_tier)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey40", linewidth = 0.6) +
  annotate("text",
           x = axis_min + (axis_max - axis_min) * 0.55,
           y = axis_min + (axis_max - axis_min) * 0.48,
           label = "No difference\nfrom random",
           color = "grey40", size = 3, hjust = 0, angle = 42) +
  geom_point(size = 3.2, alpha = 0.9) +
  scale_color_manual(values = PAL_MAJOR, name = "Functional group") +
  scale_shape_manual(values = c("FDR < 0.01" = 17,
                                "FDR < 0.05" = 16),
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

# ==============================================================================
#  CSV : GENOME PAIR x PATHWAY
# ==============================================================================

cat("\n=== Pairwise complementarity CSV ===\n")

# -- Significant pathways ------------------------------------------------------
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

# -- Pairwise comparisons ------------------------------------------------------
pairwise_rows <- list()

for (p in valid_pairs) {
  
  idx <- which(meta_comp$pair_id == p)
  if (length(idx) < 2) next
  
  group_aquifer <- meta_comp$Aquifer[idx[1]]
  group_season  <- meta_comp$Season[idx[1]]
  group_size    <- length(idx)
  
  group_means <- colMeans(
    path_comp[idx, sig_pathways$Pathway, drop = FALSE],
    na.rm = TRUE
  )
  
  combos <- combn(idx, 2, simplify = FALSE)
  
  for (combo in combos) {
    i <- combo[1]; j <- combo[2]
    sample_A <- rownames(meta_comp)[i]
    sample_B <- rownames(meta_comp)[j]
    genus_A  <- meta_comp$Genus[i]
    genus_B  <- meta_comp$Genus[j]
    
    for (pw in sig_pathways$Pathway) {
      
      dev_A <- path_comp[sample_A, pw] - group_means[[pw]]
      dev_B <- path_comp[sample_B, pw] - group_means[[pw]]
      delta <- dev_A - dev_B
      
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

pairwise_df <- pairwise_df %>%
  arrange(pathway_FDR, desc(abs_delta))

cat("\nTotal pairwise comparisons written:", nrow(pairwise_df), "\n")
cat("Breakdown by compensation type:\n")
print(table(pairwise_df$compensation_type))

write.csv(pairwise_df,
          "complementarity_pairwise_by_pathway.csv",
          row.names = FALSE)
cat("Saved complementarity_pairwise_by_pathway.csv\n")

# ==============================================================================
# CSV : GENUS PAIR x PATHWAY SUMMARY
# ==============================================================================
cat("\nBuilding CSV 2: genus pair x pathway summary...\n")

genus_pair_pw <- pairwise_df %>%
  filter(grepl("^compensatory", compensation_type)) %>%
  mutate(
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
cat("Rows:", nrow(genus_pair_pw), "(pathway x genus pair x dominant genus)\n")

# ==============================================================================
# CSV : OVERALL GENUS COMPLEMENTARITY PROFILE
# ==============================================================================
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
  left_join(
    consistency_df %>% rename(higher_genus = dominant_genus),
    by = c("genus_pair", "higher_genus")
  ) %>%
  group_by(genus_pair) %>%
  slice_max(n_pathway_compensations, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(n_pathway_compensations))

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

cat("\n-- Top 20 genus pairs (overall compensatory interactions) --\n")
print(
  overall_profile %>%
    select(genus_pair, higher_genus, n_pathway_compensations,
           n_distinct_pathways, n_distinct_groups,
           mean_abs_delta, consistency_pct, top3_pathways) %>%
    head(20),
  n = 20
)


# ==============================================================================
#  GENUS x PATHWAY FINGERPRINT HEATMAP 
# ==============================================================================
cat("\n=== Genus x pathway functional fingerprint heatmap ===\n")

# -- Paramètres ----------------------------------------------------------------
N_PATHWAYS_FP <- 25

# -- Voies significatives ------------------------------------------------------
top_pw_fp <- pw_df %>%
  filter(!is.na(p_adj_BH) & p_adj_BH < 0.05) %>%
  arrange(desc(SD_vs_null)) %>%
  slice_head(n = N_PATHWAYS_FP) %>%
  pull(Pathway)

cat("Voies selectionnees:", length(top_pw_fp), "\n")
cat(paste(" -", top_pw_fp), sep = "\n")

# ==============================================================================
# DÉVIATION CLR MOYENNE PAR GENRE x VOIE
# ==============================================================================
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

fp_long <- bind_rows(fp_A, fp_B) %>%
  distinct(sample, Pathway, .keep_all = TRUE)

cat("\nObservations uniques genome x voie:", nrow(fp_long), "\n")
cat("Genres representes:", n_distinct(fp_long$Genus), "\n")
cat(paste(" -", sort(unique(fp_long$Genus))), sep = "\n")

fp_summary <- fp_long %>%
  group_by(Genus, Pathway) %>%
  summarise(
    mean_dev = mean(CLR_dev, na.rm = TRUE),
    n_obs    = n(),
    .groups  = "drop"
  )

fp_wide <- fp_summary %>%
  select(Genus, Pathway, mean_dev) %>%
  pivot_wider(names_from  = Genus,
              values_from = mean_dev,
              values_fill = 0)

pw_in_mat <- top_pw_fp[top_pw_fp %in% fp_wide$Pathway]
fp_wide   <- fp_wide %>%
  filter(Pathway %in% pw_in_mat) %>%
  arrange(match(Pathway, pw_in_mat))

fp_mat           <- as.matrix(fp_wide[, -1])
rownames(fp_mat) <- fp_wide$Pathway

cat("\nMatrice finale:", nrow(fp_mat), "voies x",
    ncol(fp_mat), "genres\n")

# ==============================================================================
# LABELS DES LIGNES
# ==============================================================================
fp_row_labels <- sapply(rownames(fp_mat), function(pw) {
  p    <- pw_df$p_adj_BH[pw_df$Pathway == pw]
  star <- if (!length(p) || is.na(p)) "" else
    if (p < 0.01) " **" else " *"
  short <- ifelse(nchar(pw) > 42,
                  paste0(substr(pw, 1, 39), "..."), pw)
  paste0(short, star)
})

# ==============================================================================
# DÉCOUPAGE DES LIGNES
# ==============================================================================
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

# ==============================================================================
# ANNOTATION DU HAUT
# ==============================================================================
n_genomes_vec <- fp_long %>%
  distinct(sample, Genus) %>%
  count(Genus, name = "n") %>%
  { setNames(.$n, .$Genus) }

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

# ==============================================================================
# ANNOTATION DE GAUCHE
# ==============================================================================
left_ann_fp <- rowAnnotation(
  Group = fp_row_split,
  col   = list(Group = PAL_MAJOR),
  show_annotation_name = FALSE,
  show_legend          = TRUE,
  width                = unit(3, "mm")
)

# ==============================================================================
# ÉCHELLE DE COULEURS
# ==============================================================================
fp_cap <- quantile(abs(fp_mat[fp_mat != 0]), 0.95, na.rm = TRUE)
fp_col <- colorRamp2(
  seq(-fp_cap, fp_cap, length.out = 11),
  viridis(11, option = "viridis")
)
cat("Plafond echelle de couleurs (95e pct):", round(fp_cap, 2), "\n")

# ==============================================================================
# DIMENSIONS DES CELLULES
# ==============================================================================
n_r_fp <- nrow(fp_mat)
n_c_fp <- ncol(fp_mat)
c_h_fp <- max(6,  min(12, 200 / n_r_fp))
c_w_fp <- max(10, min(20, 250 / n_c_fp))

# ==============================================================================
# CONSTRUCTION HEATMAP
# ==============================================================================
ht_fp <- Heatmap(
  fp_mat,
  name              = "CLR deviation\nfrom group mean",
  col               = fp_col,
  
  top_annotation    = top_ann_fp,
  left_annotation   = left_ann_fp,
  
  row_split         = fp_row_split,
  row_labels        = fp_row_labels,
  
  cluster_rows          = FALSE,
  cluster_columns       = TRUE,
  cluster_row_slices    = FALSE,
  show_row_dend         = FALSE,
  show_column_dend      = TRUE,
  
  show_column_names = TRUE,
  show_row_names    = TRUE,
  column_names_rot  = 45,
  column_names_gp   = gpar(fontsize = 9,  fontface = "bold.italic"),
  row_names_gp      = gpar(fontsize = max(6, min(9, c_h_fp * 0.85)),
                           fontface = "bold"),
  row_title_gp      = gpar(fontsize = 9,  fontface = "bold"),
  column_title_gp   = gpar(fontsize = 10, fontface = "bold"),
  
  width  = unit(n_c_fp * c_w_fp, "mm"),
  height = unit(n_r_fp * c_h_fp, "mm"),
  
  border    = TRUE,
  row_gap   = unit(2, "mm"),
  column_gap = unit(1, "mm"),
  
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

# ==============================================================================
# SAUVEGARDE
# ==============================================================================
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

# -- Déviation moyenne par genre -----------------------------------------------
cat("\n-- Resume : deviation moyenne par genre (toutes voies confondues) --\n")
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

