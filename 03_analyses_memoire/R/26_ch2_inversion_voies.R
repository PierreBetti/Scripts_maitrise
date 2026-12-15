# ==============================================================================
#  26_ch2_inversion_voies.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 26_ch2_inversion_voies.R\n------------------------------------------------------------------\n")

exiger("26_ch2_inversion_voies.R", "22_ch2_complementarite.R",
       c("pw_df", "path_comp", "meta_comp", "valid_pairs"))
set.seed(SEED)

# -- Couples biosynthèse / dégradation -----------------------------------------
COUPLES <- list(
  c("Arginine biosynthesis",                      "Arginine and proline metabolism"),
  c("Valine, leucine and isoleucine biosynthesis","Valine, leucine and isoleucine degradation"),
  c("Lysine biosynthesis",                        "Lysine degradation"),
  c("Phenylalanine, tyrosine and tryptophan biosynthesis", "Phenylalanine metabolism"),
  c("Cysteine and methionine metabolism",         "Cysteine and methionine metabolism")
)

voies_sig <- pw_df$Pathway[!is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05]
COUPLES <- Filter(function(cp)
  cp[1] != cp[2] && all(cp %in% colnames(path_comp)) && any(cp %in% voies_sig),
  COUPLES)

cat("Couples biosynthese / degradation retenus :", length(COUPLES), "\n")
for (cp in COUPLES) cat("   ", cp[1], "  /  ", cp[2], "\n")
if (length(COUPLES) == 0) stop("Aucun couple exploitable.", call. = FALSE)


# ==============================================================================
#  DIRECTION PAR PAIRE DE GÉNOMES
# ==============================================================================

directions <- local({
  acc <- list()
  for (p in valid_pairs) {
    idx <- which(meta_comp$pair_id == p)
    if (length(idx) < 2) next
    for (k in seq_len(length(idx) - 1)) for (l in (k + 1):length(idx)) {
      ga <- meta_comp$Genus[idx[k]]; gb <- meta_comp$Genus[idx[l]]
      if (identical(ga, gb)) next
      for (cp in COUPLES) {
        va <- path_comp[idx[k], cp[1]] - path_comp[idx[l], cp[1]]
        vb <- path_comp[idx[k], cp[2]] - path_comp[idx[l], cp[2]]
        if (va == 0 || vb == 0) next
        acc[[length(acc) + 1]] <- data.frame(
          pair_id   = p,
          taille_groupe = length(idx),
          genre_a   = ga, genre_b = gb,
          paire_genres = paste(sort(c(ga, gb)), collapse = " + "),
          couple    = paste(cp[1], "/", cp[2]),
          voie_bio  = cp[1], voie_deg = cp[2],
          genre_bio = if (va > 0) ga else gb,
          genre_deg = if (vb > 0) ga else gb,
          inversion = (va > 0) != (vb > 0),
          avec_pseudomonas = "Pseudomonas" %in% c(ga, gb),
          stringsAsFactors = FALSE)
      }
    }
  }
  bind_rows(acc)
})

cat("\nObservations :", nrow(directions), "sur",
    length(unique(directions$pair_id)), "groupes\n")
write.csv(directions, "ch2_inversion_par_paire.csv", row.names = FALSE)


# ==============================================================================
#  AGRÉGATION PAR PAIRE DE GENRES
# ==============================================================================

par_genres <- directions %>%
  group_by(paire_genres, couple, voie_bio, voie_deg, avec_pseudomonas) %>%
  summarise(n_paires  = n(),
            inversion = mean(inversion) > 0.5,
            genre_bio = names(sort(table(genre_bio), decreasing = TRUE))[1],
            genre_deg = names(sort(table(genre_deg), decreasing = TRUE))[1],
            .groups = "drop")

write.csv(par_genres, "ch2_inversion_par_genres.csv", row.names = FALSE)


# ==============================================================================
#  TEST PAR COUPLE DE VOIES
# ==============================================================================

cat("\n-- Frequence des inversions selon la presence de Pseudomonas --\n")

synth <- local({
acc_tests <- list()
for (cp in COUPLES) {
  lab <- paste(cp[1], "/", cp[2])
  d   <- par_genres[par_genres$couple == lab, ]
  a <- d[d$avec_pseudomonas, ]; b <- d[!d$avec_pseudomonas, ]
  if (nrow(a) < 2 || nrow(b) < 2) {
    cat("\n", cp[1], "\n  effectif insuffisant\n", sep = ""); next
  }
  tab <- matrix(c(sum(a$inversion), nrow(a) - sum(a$inversion),
                  sum(b$inversion), nrow(b) - sum(b$inversion)),
                nrow = 2, byrow = TRUE)
  ft <- fisher.test(tab)
  cat("\n", cp[1], "\n", sep = "")
  cat(sprintf("  avec Pseudomonas : %2d / %2d inversions (%.0f %%)\n",
              sum(a$inversion), nrow(a), 100 * mean(a$inversion)))
  cat(sprintf("  sans             : %2d / %2d inversions (%.0f %%)\n",
              sum(b$inversion), nrow(b), 100 * mean(b$inversion)))
  cat(sprintf("  Fisher : p = %.4f\n", ft$p.value))
  acc_tests[[lab]] <- data.frame(
    couple = lab,
    inv_avec_Pseudomonas = sum(a$inversion), n_avec = nrow(a),
    inv_sans_Pseudomonas = sum(b$inversion), n_sans = nrow(b),
    p_Fisher = signif(ft$p.value, 4), stringsAsFactors = FALSE)
}

bind_rows(acc_tests)
})

if (nrow(synth) > 0) {
  cat("\n-- Synthese --\n")
  print(synth, row.names = FALSE)
  write.csv(synth, "ch2_inversion_synthese.csv", row.names = FALSE)
  note_effectif("couples_inversion_significatifs",
                paste0(sum(synth$p_Fisher < 0.05), " / ", nrow(synth)),
                "couples biosynthese / degradation testes")
}

cat("\n-- Paires de genres presentant une inversion --\n")
inv <- par_genres[par_genres$inversion & !par_genres$avec_pseudomonas, ]
if (nrow(inv) > 0) {
  for (i in seq_len(min(nrow(inv), 20)))
    cat(sprintf("  %-34s %-28s biosynthese : %-16s degradation : %s\n",
                inv$paire_genres[i], substr(inv$voie_bio[i], 1, 26),
                inv$genre_bio[i], inv$genre_deg[i]))
}


cat("\n26_ch2_inversion_voies : termine.\n")
