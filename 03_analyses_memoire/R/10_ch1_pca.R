# ============================================================================
#  10_ch1_pca.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 10_ch1_pca.R\n------------------------------------------------------------------\n")

exiger("10_ch1_pca.R", "01_data.R", c("meta_df", "count_mat", "cat_mat", "path_mat", "PAL_GENUS"))

# ==============================================================================
# PCA
# ==============================================================================
cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

pca_cat  <- run_pca(cat_mat,   "Category")
pca_path <- run_pca(path_mat,  "Pathway")
pca_ko   <- run_pca(count_mat, "KO")

# -- All genera ----------------------------------------------------------------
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

# -- Pure-only -----------------------------------------------------------------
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

# -- Co-only -------------------------------------------------------------------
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

# -- Pseudomonas pure ----------------------------------------------------------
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

# -- Pseudomonas co ------------------------------------------------------------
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

# -- Pseudomonas pure + co -----------------------------------------------------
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

