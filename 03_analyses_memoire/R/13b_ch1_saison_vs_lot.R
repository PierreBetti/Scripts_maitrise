# ==============================================================================
#  13b_ch1_saison_vs_lot.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 13b_ch1_saison_vs_lot.R\n------------------------------------------------------------------\n")

exiger("13b_ch1_saison_vs_lot.R", "01_data.R",
       c("meta_df", "cat_mat", "path_mat", "count_mat", "LEVELS_MAT"))
set.seed(SEED)

meta_df$Version <- vapply(meta_df$sample,
                          function(s) str_split(s, "_")[[1]][5], character(1))

.res13b <- list()

tester <- function(ech, formule, etiquette, terme) {
  out <- list()
  for (nv in names(LEVELS_MAT)) {
    m  <- LEVELS_MAT[[nv]][ech, , drop = FALSE]
    md <- meta_df[ech, ]
    vars <- all.vars(formule)
    if (any(vapply(vars, function(v) length(unique(md[[v]])) < 2, logical(1)))) {
      cat("  ", etiquette, " / ", nv, " : facteur constant, saute\n", sep = ""); next
    }
    d <- dist(m, method = "euclidean")

    bd <- betadisper(d, factor(md[[terme]]))
    p_bd <- permutest(bd, permutations = N_PERM)$tab$`Pr(>F)`[1]
    noter_betadisper(etiquette, nv, terme, p_bd, length(unique(md[[terme]])))

    f <- update(formule, d ~ .)
    environment(f) <- environment()
    r <- adonis2(f, data = md,
                 permutations = N_PERM, by = "margin")
    dr <- as.data.frame(r)
    out[[nv]] <- data.frame(
      analyse = etiquette, niveau = nv, terme = terme,
      n = nrow(md), R2 = round(dr[terme, "R2"], 5),
      p = dr[terme, "Pr(>F)"], betadisper_p = round(p_bd, 4),
      stringsAsFactors = FALSE)
    cat(sprintf("  %-42s %-9s n=%3d  R2=%.4f  p=%.3f  betadisper=%.3f\n",
                etiquette, nv, nrow(md), dr[terme, "R2"],
                dr[terme, "Pr(>F)"], p_bd))
    write.csv(dr, paste0("ch1_", gsub("[^A-Za-z0-9]+", "_", etiquette), "_",
                         tolower(nv), ".csv"))
  }
  bind_rows(out)
}


# ==============================================================================
#  (A) ÉQUILIBRE DU PLAN
# ==============================================================================

cat("\n-- (A) Equilibre du plan --\n")
cat("\nSaison x Ronde (150 genomes) :\n")
print(table(meta_df$Season, meta_df$Version))
ft <- fisher.test(table(meta_df$Season, meta_df$Version))
cat("Fisher : p =", signif(ft$p.value, 3), "\n")
note_effectif("saison_x_ronde", signif(ft$p.value, 3), "confusion du plan")

ech_v1 <- meta_df$sample[meta_df$Version == "V1"]
ech_hi <- meta_df$sample[meta_df$Season  == "winter"]

cat("\nDans V1, genre x saison :\n")
tab_v1 <- table(meta_df$Genus[meta_df$Version == "V1"],
                meta_df$Season[meta_df$Version == "V1"])
print(tab_v1[rowSums(tab_v1) > 0, , drop = FALSE])
cat("Genres presents aux deux saisons dans V1 :",
    sum(rowSums(tab_v1 > 0) == 2), "\n")
p_gs <- fisher.test(tab_v1[rowSums(tab_v1) > 0, , drop = FALSE],
                    simulate.p.value = TRUE, B = 2000)$p.value
cat("Fisher genre x saison dans V1 : p =", signif(p_gs, 3),
    ifelse(p_gs > 0.05, "(compositions comparables)",
           "(compositions differentes)"), "\n")
note_effectif("genre_x_saison_dans_V1", signif(p_gs, 3), "")


# ==============================================================================
#  (B) SAISON À RONDE CONSTANTE, TOUS GENRES
# ==============================================================================

cat("\n-- (B) Saison dans la ronde V1 seulement (n =", length(ech_v1), ") --\n")
.res13b$B <- tester(ech_v1, ~ Genus + Aquifer + Season,
                    "Saison dans V1", "Season")


# ==============================================================================
#  (C) MÊME TEST SOUS RARÉFACTION
# ==============================================================================

cat("\n-- (C) Saison dans V1, sous rarefaction --\n")

.res13b$C <- local({
  md_v1 <- meta_df[ech_v1, ]
  n_min <- min(table(md_v1$Season))
  cat("Sous-echantillonnage a", n_min, "genomes par saison\n")
  acc <- list()
  for (nv in names(LEVELS_MAT)) {
    p_it <- rep(NA_real_, N_PERM_RAREF)
    for (i in seq_len(N_PERM_RAREF)) {
      idx <- unlist(lapply(split(rownames(md_v1), md_v1$Season),
                           function(x) sample(x, n_min)))
      sub <- md_v1[idx, ]
      if (length(unique(sub$Season)) < 2) next
      dd <- dist(LEVELS_MAT[[nv]][idx, , drop = FALSE], method = "euclidean")
      rr <- tryCatch(adonis2(dd ~ Genus + Season, data = sub,
                             permutations = N_PERM_INNER, by = "margin"),
                     error = function(e) NULL)
      if (!is.null(rr)) p_it[i] <- as.data.frame(rr)["Season", "Pr(>F)"]
    }
    n_ok <- sum(!is.na(p_it))
    pct  <- round(mean(p_it < 0.05, na.rm = TRUE) * 100, 1)
    cat(sprintf("  %-9s significatif dans %5.1f %% des %d iterations valides\n",
                nv, pct, n_ok))
    acc[[nv]] <- data.frame(niveau = nv, pct_significatif = pct,
                            robuste = pct > 95, iterations_valides = n_ok,
                            n_par_saison = n_min, stringsAsFactors = FALSE)
  }
  df <- bind_rows(acc)
  write.csv(df, "ch1_rarefaction_saison_dans_V1.csv", row.names = FALSE)
  df
})


# ==============================================================================
#  (D) SAISON À RONDE ET GENRE CONSTANTS
# ==============================================================================

cat("\n-- (D) Saison chez les Pseudomonas de V1 seulement --\n")
ech_d <- meta_df$sample[meta_df$Version == "V1" &
                        meta_df$Genus   == "Pseudomonas"]
cat("n =", length(ech_d), "|",
    paste(names(table(meta_df[ech_d, "Season"])),
          table(meta_df[ech_d, "Season"]), collapse = "  "), "\n")
.res13b$D <- if (length(ech_d) >= 12)
  tester(ech_d, ~ Aquifer + Season, "Saison Pseudomonas V1", "Season") else
  { cat("  effectif insuffisant\n"); NULL }


# ==============================================================================
#  (E) RONDE À SAISON CONSTANTE, TOUS GENRES
# ==============================================================================

cat("\n-- (E) Ronde de sequencage en hiver seulement (n =", length(ech_hi), ") --\n")
.res13b$E <- tester(ech_hi, ~ Genus + Aquifer + Version,
                    "Ronde en hiver", "Version")


# ==============================================================================
#  (F) RONDE À SAISON ET GENRE CONSTANTS
# ==============================================================================

cat("\n-- (F) Ronde chez les Pseudomonas d'hiver seulement --\n")
ech_f <- meta_df$sample[meta_df$Season == "winter" &
                        meta_df$Genus  == "Pseudomonas"]
cat("n =", length(ech_f), "|",
    paste(names(table(meta_df[ech_f, "Version"])),
          table(meta_df[ech_f, "Version"]), collapse = "  "), "\n")
.res13b$F <- if (length(ech_f) >= 12)
  tester(ech_f, ~ Aquifer + Version, "Ronde Pseudomonas hiver", "Version") else
  { cat("  effectif insuffisant\n"); NULL }


# ==============================================================================
#  SYNTHÈSE
# ==============================================================================

synth <- bind_rows(.res13b[c("B", "D", "E", "F")])
if (nrow(synth) > 0) {
  cat("\n-- Synthese --\n")
  print(synth, row.names = FALSE)
  write.csv(synth, "ch1_saison_vs_lot_synthese.csv", row.names = FALSE)
}

sig <- function(bloc, terme) {
  x <- .res13b[[bloc]]
  if (is.null(x) || nrow(x) == 0) return(NA)
  sum(x$p < 0.05, na.rm = TRUE)
}

cat("\n>>> SYNTHESE\n")
cat("  Saison a ronde constante (B) : significative a",
    sig("B"), "niveau(x) sur 3\n")
if (!is.null(.res13b$D))
  cat("  Saison a ronde et genre constants (D) : significative a",
      sig("D"), "niveau(x) sur 3\n")
cat("  Ronde a saison constante (E) : significative a",
    sig("E"), "niveau(x) sur 3\n")
if (!is.null(.res13b$F))
  cat("  Ronde a saison et genre constants (F) : significative a",
      sig("F"), "niveau(x) sur 3\n")
cat("  Rarefaction (C) : robuste a",
    sum(.res13b$C$robuste, na.rm = TRUE), "niveau(x) sur 3\n")

cat("\n13b_ch1_saison_vs_lot : termine.\n")
