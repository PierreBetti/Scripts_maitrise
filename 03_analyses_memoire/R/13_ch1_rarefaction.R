# ============================================================================
#  13_ch1_rarefaction.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 13_ch1_rarefaction.R\n------------------------------------------------------------------\n")

exiger("13_ch1_rarefaction.R", "01_data.R", c("meta_df", "LEVELS_MAT"))


# -- Cache ---------------------------------------------------------------------
.f_p1 <- file.path(DIR_TAB, "rarefaction_robustness.csv")
.f_p4 <- file.path(DIR_TAB, "rarefaction_pseudomonas.csv")
.f_p5 <- file.path(DIR_TAB, "progressive_constraints_rarefaction.csv")
.f_p6 <- file.path(DIR_TAB, "progressive_constraints_rarefaction_min5.csv")

.deja <- function(f) {
  if (isTRUE(USE_CACHE) && file.exists(f)) {
    cat("  deja calcule, saute :", basename(f), "\n"); return(TRUE)
  }
  FALSE
}

if (!.deja(.f_p1)) {
  set.seed(SEED)

  # ==============================================================================
  # PART 1 - RAREFACTION, ALL SAMPLES
  # ==============================================================================

  n_iter <- N_PERM_RAREF

  cat("Current group sizes (Season x Aquifer):\n")
  print(table(meta_df$Season, meta_df$Aquifer))
  min_n <- min(table(meta_df$Season, meta_df$Aquifer))
  cat("Subsampling to n =", min_n, "per group\n\n")

  rarefaction_results <- list()

  for (lvl in names(LEVELS_MAT)) {
    cat("Level:", lvl, "\n")
    season_p  <- rep(NA_real_, n_iter)
    aquifer_p <- rep(NA_real_, n_iter)

    for (i in seq_len(n_iter)) {
      sub_idx <- meta_df %>%
        mutate(idx = row_number()) %>%
        group_by(Season, Aquifer) %>%
        slice_sample(n = min_n) %>%
        pull(idx)

      sub_meta <- meta_df[sub_idx, ]
      sub_mat  <- LEVELS_MAT[[lvl]][sub_idx, ]

      if (length(unique(sub_meta$Season))  < 2 ||
          length(unique(sub_meta$Aquifer)) < 2) next

      d   <- dist(sub_mat, method = "euclidean")
      res <- tryCatch(adonis2(d ~ Season + Aquifer, data = sub_meta,
                              permutations = N_PERM_INNER, by = "margin"),
                      error = function(e) NULL)
      if (is.null(res)) next
      season_p[i]  <- res$`Pr(>F)`[1]
      aquifer_p[i] <- res$`Pr(>F)`[2]
    }

    n_valide    <- sum(!is.na(season_p))
    if (n_valide < n_iter)
      cat("  ATTENTION :", n_iter - n_valide, "iteration(s) invalide(s).\n")
    cat("  Iterations valides :", n_valide, "/", n_iter, "\n")
    season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
    aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)

    cat("  Season significant in",  season_sig,  "% of iterations\n")
    cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")

    rarefaction_results[[lvl]] <- data.frame(
      level              = lvl,
      factor             = c("Season", "Aquifer"),
      pct_significant    = c(season_sig, aquifer_sig),
      robust             = c(season_sig  > 95, aquifer_sig > 95),
      n_iter             = n_iter,
      valid_iterations   = n_valide,
      subsample_per_group = min_n
    )
  }

  rarefaction_df <- bind_rows(rarefaction_results)
  print(rarefaction_df)
  write.csv(rarefaction_df, "rarefaction_robustness.csv", row.names = FALSE)
  cat("\nSaved rarefaction_robustness.csv\n")
  cat("Interpretation: >95% = signal robust to unequal sampling\n")

}


if (!.deja(.f_p4)) {
  set.seed(SEED)

  # ==============================================================================
  # PART 4 - RAREFACTION, PSEUDOMONAS
  # ==============================================================================

  ps_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]
  meta_ps    <- meta_df[ps_samples, ]

  cat("Pseudomonas group sizes (Season x Aquifer):\n")
  ps_table <- table(meta_ps$Season, meta_ps$Aquifer)
  print(ps_table)
  ps_min_n <- min(ps_table)
  cat("Subsampling to n =", ps_min_n, "per group\n")

  if (ps_min_n < 3) {
    cat("WARNING: minimum group size is", ps_min_n,
        "- rarefaction may be unreliable. Interpret with caution.\n")
  }

  ps_rarefaction <- list()

  for (lvl in names(LEVELS_MAT)) {
    cat("\nLevel:", lvl, "\n")
    season_p  <- rep(NA_real_, n_iter)
    aquifer_p <- rep(NA_real_, n_iter)

    for (i in seq_len(n_iter)) {
      sub_idx <- meta_ps %>%
        mutate(idx = match(rownames(meta_ps), rownames(meta_df))) %>%
        group_by(Season, Aquifer) %>%
        slice_sample(n = ps_min_n) %>%
        pull(sample)

      sub_meta <- meta_ps[sub_idx, ]
      sub_mat  <- LEVELS_MAT[[lvl]][sub_idx, ]

      if (length(unique(sub_meta$Season))  < 2 ||
          length(unique(sub_meta$Aquifer)) < 2) next

      d   <- dist(sub_mat, method = "euclidean")
      res <- tryCatch(suppressMessages(
               adonis2(d ~ Season + Aquifer, data = sub_meta,
                       permutations = N_PERM_INNER, by = "margin")),
               error = function(e) NULL)
      if (is.null(res)) next
      season_p[i]  <- res$`Pr(>F)`[1]
      aquifer_p[i] <- res$`Pr(>F)`[2]
    }

    n_valide    <- sum(!is.na(season_p))
    if (n_valide < n_iter)
      cat("  ATTENTION :", n_iter - n_valide, "iteration(s) invalide(s).\n")
    cat("  Iterations valides :", n_valide, "/", n_iter, "\n")
    season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
    aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)

    cat("  Season significant in",  season_sig,  "% of iterations\n")
    cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")

    ps_rarefaction[[lvl]] <- data.frame(
      level               = lvl,
      genus               = "Pseudomonas",
      factor              = c("Season", "Aquifer"),
      pct_significant     = c(season_sig, aquifer_sig),
      robust              = c(season_sig  > 95, aquifer_sig > 95),
      n_iter              = n_iter,
      valid_iterations    = n_valide,
      subsample_per_group = ps_min_n,
      total_ps_samples    = nrow(meta_ps)
    )
  }

  ps_rarefaction_df <- bind_rows(ps_rarefaction)
  print(ps_rarefaction_df)
  write.csv(ps_rarefaction_df, "rarefaction_pseudomonas.csv", row.names = FALSE)
  cat("\nSaved rarefaction_pseudomonas.csv\n")

}


if (!(.deja(.f_p5) && .deja(.f_p6))) {
  set.seed(SEED)

  # ==============================================================================
  # PART 5 - GENUS-STRATIFIED RAREFACTION
  # ==============================================================================
  cat("Controls for unequal genus representation across Season x Aquifer\n")

  genus_aquifer <- meta_df %>%
    group_by(Genus, Aquifer) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(Genus) %>%
    summarise(n_aquifers = n_distinct(Aquifer),
              min_n      = min(n),
              .groups = "drop") %>%
    filter(n_aquifers == 2)

  genus_season <- meta_df %>%
    group_by(Genus, Season) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(Genus) %>%
    summarise(n_seasons = n_distinct(Season),
              min_n     = min(n),
              .groups = "drop") %>%
    filter(n_seasons == 2)

  genus_full <- meta_df %>%
    group_by(Genus, Season, Aquifer) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(Genus) %>%
    summarise(n_conditions = n_distinct(paste(Season, Aquifer)),
              min_n        = min(n),
              .groups = "drop") %>%
    filter(n_conditions == 4)


  run_rarefaction_strict <- function(meta_df, LEVELS_MAT, genera_df, label,
                                     n_iter = N_PERM_RAREF,
                                     min_n_threshold = 3) {

    if (nrow(genera_df) == 0) {
      cat("\nNo genera for:", label, "\n")
      return(NULL)
    }

    genera_to_use <- genera_df$Genus

    cat("\n==============================\n")
    cat("Constraint:", label, "\n")

    meta_sub <- meta_df %>%
      filter(Genus %in% genera_to_use)

    cell_counts <- meta_sub %>%
      group_by(Genus, Season, Aquifer) %>%
      summarise(n = n(), .groups = "drop")

    valid_cells <- cell_counts %>%
      filter(n >= min_n_threshold)

    valid_genera <- valid_cells %>%
      group_by(Genus) %>%
      summarise(
        n_cells = n_distinct(paste(Season, Aquifer)),
        min_n   = min(n),
        .groups = "drop"
      )

    if (label == "Both aquifers") {
      valid_genera <- valid_genera %>% filter(n_cells >= 2)
    } else if (label == "Both seasons") {
      valid_genera <- valid_genera %>% filter(n_cells >= 2)
    } else if (label == "Both aquifers + seasons") {
      valid_genera <- valid_genera %>% filter(n_cells == 4)
    }

    if (nrow(valid_genera) == 0) {
      cat("No valid genera after filtering (threshold =", min_n_threshold, ").\n")
      return(NULL)
    }

    n_per_cell <- min(valid_genera$min_n)

    cat("Genera used:", paste(valid_genera$Genus, collapse = ", "), "\n")
    cat("Subsampling per cell:", n_per_cell, "\n")

    meta_final <- meta_sub %>%
      filter(Genus %in% valid_genera$Genus)

    results <- list()

    for (lvl in names(LEVELS_MAT)) {

      season_p  <- rep(NA, n_iter)
      aquifer_p <- rep(NA, n_iter)

      for (i in seq_len(n_iter)) {

        sub_samples <- meta_final %>%
          group_by(Genus, Season, Aquifer) %>%
          filter(n() >= n_per_cell) %>%
          slice_sample(n = n_per_cell) %>%
          pull(sample)

        if (length(unique(sub_samples)) < 6) next

        sub_meta <- meta_df[sub_samples, ]
        sub_mat  <- LEVELS_MAT[[lvl]][sub_samples, ]

        d <- dist(sub_mat, method = "euclidean")

        res <- tryCatch(
          adonis2(d ~ Season + Aquifer,
                  data = sub_meta,
                  permutations = N_PERM_INNER,
                  by = "margin"),
          error = function(e) NULL
        )

        if (is.null(res)) next

        season_p[i]  <- res$`Pr(>F)`[1]
        aquifer_p[i] <- res$`Pr(>F)`[2]
      }

      valid_iter <- sum(!is.na(season_p) & !is.na(aquifer_p))

      season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
      aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)

      cat("  Valid iterations:", valid_iter, "/", n_iter, "\n")
      cat("  Season significant in",  season_sig,  "% of iterations\n")
      cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")

      results[[lvl]] <- data.frame(
        constraint         = label,
        level              = lvl,
        factor             = c("Season", "Aquifer"),
        pct_significant    = c(season_sig, aquifer_sig),
        robust             = c(season_sig > 95, aquifer_sig > 95),
        valid_iterations   = valid_iter,
        subsample_per_cell = n_per_cell,
        genera_used        = paste(valid_genera$Genus, collapse = ", ")
      )
    }

    bind_rows(results)
  }


  res_aquifer <- run_rarefaction_strict(meta_df, LEVELS_MAT, genus_aquifer,
                                 "Both aquifers")

  res_season  <- run_rarefaction_strict(meta_df, LEVELS_MAT, genus_season,
                                 "Both seasons")

  res_full    <- run_rarefaction_strict(meta_df, LEVELS_MAT, genus_full,
                                 "Both aquifers + seasons")


  final_df <- bind_rows(res_aquifer, res_season, res_full)

  print(final_df)
  write.csv(final_df, "progressive_constraints_rarefaction.csv",
            row.names = FALSE)
  write.csv(final_df, "progressive_constraints_rarefaction_min3.csv",
            row.names = FALSE)

  # -- Seuil de 5 genomes par cellule ------------------------------------------
  final_df5 <- bind_rows(
    run_rarefaction_strict(meta_df, LEVELS_MAT, genus_aquifer,
                           "Both aquifers", min_n_threshold = 5),
    run_rarefaction_strict(meta_df, LEVELS_MAT, genus_season,
                           "Both seasons", min_n_threshold = 5),
    run_rarefaction_strict(meta_df, LEVELS_MAT, genus_full,
                           "Both aquifers + seasons", min_n_threshold = 5)
  )

  print(final_df5)
  write.csv(final_df5, "progressive_constraints_rarefaction_min5.csv",
            row.names = FALSE)


}

