# ==============================================================================
#  25_ch2_distance_partenaires.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 25_ch2_distance_partenaires.R\n------------------------------------------------------------------\n")

exiger("25_ch2_distance_partenaires.R", "22_ch2_complementarite.R",
       c("meta_df", "pw_df", "path_comp", "meta_comp", "valid_pairs",
         "pa_mat"))
set.seed(SEED)


# ==============================================================================
#  ASSIGNATION DES PHYLUMS
# ==============================================================================

PHYLUM <- c(
  Pseudomonas = "Pseudomonadota", Brevundimonas = "Pseudomonadota",
  Variovorax = "Pseudomonadota", Stenotrophomonas = "Pseudomonadota",
  Agrobacterium = "Pseudomonadota", Devosia = "Pseudomonadota",
  Methylobacterium = "Pseudomonadota", Noviherbaspirillum = "Pseudomonadota",
  Novosphingobium = "Pseudomonadota", Pantoea = "Pseudomonadota",
  Roseateles = "Pseudomonadota", Serratia = "Pseudomonadota",
  Arthrobacter = "Actinomycetota", Microbacterium = "Actinomycetota",
  Rhodococcus = "Actinomycetota", Rhodococcoides = "Actinomycetota",
  Kocuria = "Actinomycetota", Micrococcus = "Actinomycetota",
  Gordonia = "Actinomycetota", Herbiconiux = "Actinomycetota",
  Rhodoglobus = "Actinomycetota",
  Bacillus = "Bacillota", Exiguobacterium = "Bacillota",
  Macrococcus = "Bacillota", Planococcus = "Bacillota",
  Staphylococcus = "Bacillota",
  Deinococcus = "Deinococcota"
)

manquants <- setdiff(unique(meta_comp$Genus), names(PHYLUM))
if (length(manquants) > 0) {
  cat("ATTENTION, genres sans phylum assigne :\n")
  cat(paste0("  ", manquants, collapse = "\n"), "\n")
  cat("Completer la table PHYLUM en tete de ce module.\n")
}
meta_comp$Phylum <- unname(PHYLUM[meta_comp$Genus])


# ==============================================================================
#  CONSTRUCTION DES PAIRES
# ==============================================================================

voies_sig <- intersect(
  pw_df$Pathway[!is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05],
  colnames(path_comp))
cat("\nVoies significatives retenues :", length(voies_sig), "\n")

paires <- local({
  acc <- list()
  for (p in valid_pairs) {
    idx <- which(meta_comp$pair_id == p)
    if (length(idx) < 2) next
    bloc <- path_comp[idx, voies_sig, drop = FALSE]
    for (k in seq_len(length(idx) - 1)) for (l in (k + 1):length(idx)) {
      ga <- meta_comp$Genus[idx[k]];  gb <- meta_comp$Genus[idx[l]]
      pa <- meta_comp$Phylum[idx[k]]; pb <- meta_comp$Phylum[idx[l]]
      rang <- if (identical(ga, gb)) "meme genre" else
              if (identical(pa, pb)) "meme phylum" else "phylums differents"
      acc[[length(acc) + 1]] <- data.frame(
        pair_id       = p,
        taille_groupe = length(idx),
        genome_a      = rownames(bloc)[k],
        genome_b      = rownames(bloc)[l],
        genre_a       = ga, genre_b = gb,
        rang_divergence = rang,
        amplitude     = round(mean(abs(bloc[k, ] - bloc[l, ])), 4),
        aquifer       = meta_comp$Aquifer[idx[k]],
        season        = meta_comp$Season[idx[k]],
        stringsAsFactors = FALSE)
    }
  }
  bind_rows(acc)
})

paires$rang_divergence <- factor(
  paires$rang_divergence,
  levels = c("meme genre", "meme phylum", "phylums differents"))
paires$distance <- as.integer(paires$rang_divergence)

cat("Paires construites :", nrow(paires), "dans",
    length(unique(paires$pair_id)), "groupes\n\n")
print(table(paires$rang_divergence, paires$taille_groupe))
write.csv(paires, "ch2_amplitude_par_paire.csv", row.names = FALSE)


# ==============================================================================
#  ANALYSE PRINCIPALE : GROUPES DE DEUX MEMBRES
# ==============================================================================

cat("\n-- Analyse principale : groupes de deux membres --\n")

p2 <- paires[paires$taille_groupe == 2, ]
cat("Paires independantes :", nrow(p2), "\n\n")

resume_rangs <- p2 %>% group_by(rang_divergence) %>%
  summarise(n = n(), moyenne = round(mean(amplitude), 3),
            mediane = round(median(amplitude), 3),
            ecart_type = round(sd(amplitude), 3), .groups = "drop")
print(as.data.frame(resume_rangs), row.names = FALSE)

if (nrow(p2) >= 8 && length(unique(p2$distance)) >= 2) {

  ct <- cor.test(p2$distance, p2$amplitude, method = "spearman", exact = FALSE)
  cat("\nSpearman distance / amplitude : rho =", round(ct$estimate, 3),
      " p =", signif(ct$p.value, 4), "\n")
  note_effectif("rho_distance_amplitude", round(ct$estimate, 3), "paires independantes")
  note_effectif("p_distance_amplitude", signif(ct$p.value, 4), "")

  if (length(unique(p2$distance)) >= 3) {
    kw <- kruskal.test(amplitude ~ rang_divergence, data = p2)
    cat("Kruskal-Wallis : H =", round(kw$statistic, 3),
        " df =", kw$parameter, " p =", signif(kw$p.value, 4), "\n")
  }


} else {
  cat("\nEffectif ou diversite de categories insuffisants.\n")
}


# ==============================================================================
#  SPÉCIFICITÉ DE LA COMPENSATION
# ==============================================================================

cat("\n-- Specificite de la compensation --\n")

specificite <- local({

  toutes <- colnames(path_comp)
  cat("Voies significatives :", length(voies_sig),
      "| ensemble des voies :", length(toutes), "\n")

  acc <- list()
  for (p in valid_pairs) {
    idx <- which(meta_comp$pair_id == p)
    if (length(idx) < 2) next
    b_sig  <- path_comp[idx, voies_sig, drop = FALSE]
    b_tout <- path_comp[idx, toutes,    drop = FALSE]
    for (k in seq_len(length(idx) - 1)) for (l in (k + 1):length(idx)) {
      e_sig  <- mean(abs(b_sig[k, ]  - b_sig[l, ]))
      e_tout <- mean(abs(b_tout[k, ] - b_tout[l, ]))
      acc[[length(acc) + 1]] <- data.frame(
        pair_id = p, taille_groupe = length(idx),
        genome_a = rownames(b_sig)[k], genome_b = rownames(b_sig)[l],
        genre_a = meta_comp$Genus[idx[k]], genre_b = meta_comp$Genus[idx[l]],
        rang_divergence = if (identical(meta_comp$Genus[idx[k]],
                                        meta_comp$Genus[idx[l]])) "meme genre"
                          else if (identical(meta_comp$Phylum[idx[k]],
                                             meta_comp$Phylum[idx[l]])) "meme phylum"
                          else "phylums differents",
        avec_pseudomonas = "Pseudomonas" %in% c(meta_comp$Genus[idx[k]],
                                                meta_comp$Genus[idx[l]]),
        ecart_sig    = round(e_sig, 4),
        ecart_toutes = round(e_tout, 4),
        rapport      = round(e_sig / e_tout, 4),
        stringsAsFactors = FALSE)
    }
  }
  bind_rows(acc)
})

write.csv(specificite, "ch2_specificite_compensation.csv", row.names = FALSE)

s2 <- specificite[specificite$taille_groupe == 2, ]
cat("\nPaires independantes :", nrow(s2), "\n")
cat("Rapport moyen :", round(mean(s2$rapport), 3),
    "| mediane :", round(median(s2$rapport), 3),
    "| etendue :", round(min(s2$rapport), 3), "a",
    round(max(s2$rapport), 3), "\n")

wt <- wilcox.test(s2$rapport, mu = 1, alternative = "greater")
cat("\nWilcoxon (rapport > 1) : p =", signif(wt$p.value, 4), "\n")
note_effectif("rapport_specificite_moyen", round(mean(s2$rapport), 3), "")
note_effectif("p_rapport_specificite", signif(wt$p.value, 4), "seuil de reference : 1")

cat("\nRapport selon la presence de Pseudomonas :\n")
print(s2 %>% group_by(avec_pseudomonas) %>%
      summarise(n = n(), rapport_moyen = round(mean(rapport), 3),
                ecart_brut = round(mean(ecart_sig), 3), .groups = "drop"))

cat("\nRapport selon la distance taxonomique :\n")
print(s2 %>% group_by(rang_divergence) %>%
      summarise(n = n(), rapport_moyen = round(mean(rapport), 3),
                .groups = "drop"))

if (exists("pa_mat")) {
  rich <- rowSums(pa_mat)
  ok <- s2$genome_a %in% names(rich) & s2$genome_b %in% names(rich)
  if (sum(ok) >= 8) {
    rmax <- pmax(rich[s2$genome_a[ok]], rich[s2$genome_b[ok]])
    c1 <- cor.test(as.numeric(rmax), s2$ecart_sig[ok],
                   method = "spearman", exact = FALSE)
    c2 <- cor.test(as.numeric(rmax), s2$rapport[ok],
                   method = "spearman", exact = FALSE)
    cat("\nRichesse du partenaire le mieux pourvu :\n")
    cat("   vs ecart brut  : rho =", round(c1$estimate, 3),
        " p =", signif(c1$p.value, 4), "\n")
    cat("   vs rapport     : rho =", round(c2$estimate, 3),
        " p =", signif(c2$p.value, 4), "\n")
    note_effectif("rho_richesse_rapport", round(c2$estimate, 3), "")
  }
}


# ==============================================================================
#  SENSIBILITÉ : TOUTES LES PAIRES, TEST PAR PERMUTATION
# ==============================================================================

cat("\n-- Sensibilite : toutes les paires --\n")
cat("Paires :", nrow(paires), "\n")

resume_tout <- paires %>% group_by(rang_divergence) %>%
  summarise(n = n(), moyenne = round(mean(amplitude), 3),
            mediane = round(median(amplitude), 3), .groups = "drop")
print(as.data.frame(resume_tout), row.names = FALSE)

if (length(unique(paires$distance)) >= 2) {

  rho_obs <- suppressWarnings(
    cor(paires$distance, paires$amplitude, method = "spearman"))

  bloc <- paste(meta_comp$Aquifer, meta_comp$Season)
  names(bloc) <- rownames(meta_comp)

  rho_nul <- replicate(N_PERM, {
    g <- meta_comp$Genus
    for (b in unique(bloc)) {
      i <- which(bloc == b)
      g[i] <- sample(g[i])
    }
    names(g) <- rownames(meta_comp)
    ph <- unname(PHYLUM[g]); names(ph) <- rownames(meta_comp)
    d <- ifelse(g[paires$genome_a] == g[paires$genome_b], 1L,
         ifelse(ph[paires$genome_a] == ph[paires$genome_b], 2L, 3L))
    suppressWarnings(cor(d, paires$amplitude, method = "spearman"))
  })

  p_perm <- (1 + sum(abs(rho_nul) >= abs(rho_obs), na.rm = TRUE)) / (N_PERM + 1)
  cat("\nrho observe =", round(rho_obs, 3),
      " | p par permutation =", round(p_perm, 4), "\n")
  note_effectif("rho_distance_amplitude_toutes", round(rho_obs, 3), "")
  note_effectif("p_distance_amplitude_perm", round(p_perm, 4), "")
}

cat("\n25_ch2_distance_partenaires : termine.\n")
