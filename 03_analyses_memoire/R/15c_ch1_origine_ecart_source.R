# ==============================================================================
#  15c_ch1_origine_ecart_source.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 15c_ch1_origine_ecart_source.R\n------------------------------------------------------------------\n")

exiger("15c_ch1_origine_ecart_source.R", "14_ch1_kegg.R",
       c("meta_df", "pa_mat", "meta_combined", "combined_clr"))
set.seed(SEED)

meta_df$Version <- vapply(meta_df$sample,
                          function(s) str_split(s, "_")[[1]][5], character(1))


# ==============================================================================
#  (A) EFFET DE LOT
# ==============================================================================

cat("\n-- (A) Source et ronde de sequencage --\n")

cat("\nTous genres :\n");  print(table(meta_df$Source, meta_df$Version))
ps_mask <- meta_df$Genus == "Pseudomonas"
cat("\nPseudomonas :\n");  print(table(meta_df$Source[ps_mask],
                                      meta_df$Version[ps_mask]))
ft_v <- fisher.test(table(meta_df$Source[ps_mask], meta_df$Version[ps_mask]))
cat("Fisher exact (Pseudomonas) : p =", signif(ft_v$p.value, 4), "\n")
note_effectif("source_x_version_pseudomonas", signif(ft_v$p.value, 4), "")

local({
  mine <- meta_combined[meta_combined$Dataset == "Mine", ]
  mine$Version <- meta_df[mine$sample, "Version"]
  d_m <- dist(combined_clr[mine$sample, , drop = FALSE], method = "euclidean")

  cat("\nPERMANOVA : Species + Version + Source (n =", nrow(mine), ")\n")
  r <- adonis2(d_m ~ Species + Version + Source, data = mine,
               permutations = N_PERM, by = "margin")
  print(r)
  write.csv(as.data.frame(r), "ch1_permanova_version_source.csv")

  rs <- as.data.frame(r)["Source",  "R2"]
  ps <- as.data.frame(r)["Source",  "Pr(>F)"]
  rv <- as.data.frame(r)["Version", "R2"]
  note_effectif("R2_Source_apres_version",  round(rs, 4), "sans : 0,1045")
  note_effectif("R2_Version",               round(rv, 4), "effet de lot")

  cat("\n>>> Source apres controle de la ronde : R2 =", round(rs, 4),
      ", p =", ps, "\n")
})


# ==============================================================================
#  (B) KO EN EXCÈS ET PARTENAIRE
# ==============================================================================

cat("\n-- (B) Origine des KO en exces des bins de Pseudomonas --\n")

resultat_B <- local({

  ps_pur <- intersect(meta_df$sample[ps_mask & meta_df$Source == "pure"],
                      rownames(pa_mat))
  ps_co  <- meta_df$sample[ps_mask & meta_df$Source == "co"]
  ps_co  <- intersect(ps_co, rownames(pa_mat))

  if (length(ps_pur) < 3 || length(ps_co) < 5) {
    cat("Effectifs insuffisants.\n"); return(NULL)
  }

  repertoire_pur <- colnames(pa_mat)[colSums(pa_mat[ps_pur, , drop = FALSE]) > 0]
  cat("KO vus chez au moins un des", length(ps_pur), "Pseudomonas purs :",
      length(repertoire_pur), "\n")

  lignes <- list()
  for (g in ps_co) {
    pid <- meta_df[g, "pair_id"]
    partenaires <- setdiff(meta_df$sample[meta_df$pair_id == pid], g)
    partenaires <- intersect(partenaires, rownames(pa_mat))
    if (length(partenaires) == 0) next

    ko_g   <- colnames(pa_mat)[pa_mat[g, ] > 0]
    exces  <- setdiff(ko_g, repertoire_pur)
    if (length(exces) < 5) next

    part_ko <- colnames(pa_mat)[colSums(pa_mat[partenaires, , drop = FALSE]) > 0]
    obs <- mean(exces %in% part_ko)

    genres_part <- unique(meta_df[partenaires, "Genus"])
    candidats <- meta_df$sample[meta_df$Genus %in% genres_part &
                                meta_df$pair_id != pid]
    candidats <- intersect(candidats, rownames(pa_mat))
    if (length(candidats) < 2) next

    nul <- replicate(200, {
      tirage <- sample(candidats, min(length(partenaires), length(candidats)))
      ko_n <- colnames(pa_mat)[colSums(pa_mat[tirage, , drop = FALSE]) > 0]
      mean(exces %in% ko_n)
    })

    lignes[[g]] <- data.frame(
      genome        = g,
      consortium    = pid,
      genres_part   = paste(genres_part, collapse = "+"),
      n_exces       = length(exces),
      part_partenaire = round(obs, 3),
      part_nulle      = round(mean(nul), 3),
      ecart           = round(obs - mean(nul), 3),
      p_unilateral    = round(mean(nul >= obs), 3),
      stringsAsFactors = FALSE)
  }

  if (length(lignes) == 0) { cat("Aucun bin exploitable.\n"); return(NULL) }

  df <- bind_rows(lignes)
  print(df, row.names = FALSE)
  write.csv(df, "ch1_origine_KO_exces.csv", row.names = FALSE)

  w <- wilcox.test(df$part_partenaire, df$part_nulle, paired = TRUE)
  cat("\nBins testes :", nrow(df),
      "| KO en exces (mediane) :", median(df$n_exces), "\n")
  cat("Part partagee avec le partenaire :", round(mean(df$part_partenaire), 3),
      "| attendue au hasard :", round(mean(df$part_nulle), 3), "\n")
  cat("Wilcoxon apparie : p =", signif(w$p.value, 4), "\n")

  note_effectif("part_KO_exces_partenaire", round(mean(df$part_partenaire), 3), "")
  note_effectif("part_KO_exces_nulle",      round(mean(df$part_nulle), 3), "")
  note_effectif("p_KO_exces_partenaire",    signif(w$p.value, 4), "")

  cat("\n>>> Part partagee avec le partenaire :", round(mean(df$part_partenaire), 3),
      " ; part nulle :", round(mean(df$part_nulle), 3), " ; p =", signif(w$p.value, 4), "\n")
  df
})

cat("\n15c_ch1_origine_ecart_source : termine.\n")
