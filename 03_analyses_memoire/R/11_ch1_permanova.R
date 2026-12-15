# ============================================================================
#  11_ch1_permanova.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 11_ch1_permanova.R\n------------------------------------------------------------------\n")

exiger("11_ch1_permanova.R", "01_data.R", c("meta_df", "cat_mat", "path_mat", "count_mat"))

# ==============================================================================
# PERMANOVA
# ==============================================================================

for (level in c("Category", "Pathway", "KO")) {
  
  mat_level <- switch(level,
                      "Category" = cat_mat,
                      "Pathway"  = path_mat,
                      "KO"       = count_mat
  )
  
  d_level <- dist(mat_level, method = "euclidean")
  meta_level <- meta_df[rownames(mat_level), ]
  
  cat("\n== PERMANOVA -", level, "level ==\n")
  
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
    noter_betadisper("PERMANOVA principale (Genus+Aquifer+Season)",
                     level, fac, pv, length(unique(grp[valid])))
  }
  
  res <- adonis2(d_level ~ Genus + Aquifer + Season,
                 data         = meta_level,
                 permutations = 999,
                 by           = "margin",
                 na.action    = na.omit)
  print(res)
  write.csv(as.data.frame(res),
            paste0("permanova_ch1_", tolower(level), ".csv"))
  cat("Saved permanova_ch1_", tolower(level), ".csv\n")
}


# ==============================================================================
# HOTELLING T2
# ==============================================================================

MIN_N_HT2 <- 5

# -- Helper : PCoA + Hotelling T2 ----------------------------------------------

run_hotelling_ch2 <- function(mat, meta, factor_col, level_name,
                              min_n = MIN_N_HT2, n_perm = 999) {
  
  d       <- dist(mat, method = "euclidean")
  groups  <- meta[[factor_col]]
  valid   <- !is.na(groups) & groups != ""
  d_sub   <- as.dist(as.matrix(d)[valid, valid])
  g_sub   <- groups[valid]
  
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
    cat("  Less than 2 groups with n >=", min_n, "- test ignored.\n")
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

# -- Betadisper significatif ---------------------------------------------------
.mats <- list(Category = cat_mat, Pathway = path_mat, KO = count_mat)

.bd <- .BETADISPER$tbl
.bd <- .bd[.bd$analyse == "PERMANOVA principale (Genus+Aquifer+Season)" &
           .bd$homogeneite == "VIOLEE", ]

violated_cases <- lapply(seq_len(nrow(.bd)), function(i)
  list(mat    = .mats[[.bd$niveau[i]]],
       factor = .bd$facteur[i],
       level  = .bd$niveau[i]))

cat("\nCas avec dispersions heterogenes, testes par T2 de Hotelling :",
    length(violated_cases), "\n")
if (length(violated_cases) > 0)
  print(.bd[, c("niveau", "facteur", "p")], row.names = FALSE)

all_ht2_results <- list()

for (case in violated_cases) {
  tag  <- paste(case$level, case$factor, sep = "_")
  meta_case <- meta_df[rownames(case$mat), ]
  cat("\n== Hotelling T2 |", case$level, "x", case$factor, "==\n")
  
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

# -- Save ----------------------------------------------------------------
if (length(all_ht2_results) > 0) {
  hotelling_ch2_df <- do.call(rbind, all_ht2_results)
  write.csv(hotelling_ch2_df,
            "hotelling_ch1_betadisper_violated.csv",
            row.names = FALSE)
  cat("\nSaved hotelling_ch1_betadisper_violated.csv\n")
}

