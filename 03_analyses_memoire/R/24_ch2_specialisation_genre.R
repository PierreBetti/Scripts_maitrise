# ==============================================================================
#  24_ch2_specialisation_genre.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 24_ch2_specialisation_genre.R\n------------------------------------------------------------------\n")

exiger("24_ch2_specialisation_genre.R", "22_ch2_complementarite.R",
       c("meta_df", "pw_df", "path_comp", "meta_comp", "valid_pairs"))
set.seed(SEED)


# ==============================================================================
#  (1) PROPENSION PAR GENRE
# ==============================================================================

propension <- meta_df %>%
  group_by(Genus) %>%
  summarise(n_total       = n(),
            n_consortium  = sum(Source == "co"),
            propension    = n_consortium / n_total,
            .groups = "drop")

cat("\n-- Propension par genre --\n")
print(as.data.frame(propension[order(-propension$propension), ]), row.names = FALSE)


# ==============================================================================
#  (2) SPÉCIALISATION PAR GÉNOME, PUIS PAR GENRE
# ==============================================================================

voies_sig <- pw_df$Pathway[!is.na(pw_df$p_adj_BH) & pw_df$p_adj_BH < 0.05]
voies_sig <- intersect(voies_sig, colnames(path_comp))
cat("\nVoies significatives retenues :", length(voies_sig), "\n")

dev_par_genome <- local({
  lignes <- list()
  for (p in valid_pairs) {
    idx <- which(meta_comp$pair_id == p)
    if (length(idx) < 2) next
    bloc  <- path_comp[idx, voies_sig, drop = FALSE]
    moy   <- colMeans(bloc)
    ecart <- sweep(bloc, 2, moy, "-")
    lignes[[p]] <- data.frame(
      sample        = rownames(bloc),
      Genus         = meta_comp$Genus[idx],
      pair_id       = p,
      taille_groupe = length(idx),
      specialisation = round(rowMeans(abs(ecart)), 4),
      stringsAsFactors = FALSE)
  }
  bind_rows(lignes)
})

cat("Genomes evalues :", nrow(dev_par_genome), "dans",
    length(unique(dev_par_genome$pair_id)), "groupes\n")
write.csv(dev_par_genome, "ch2_specialisation_par_genome.csv", row.names = FALSE)

spec_genre <- dev_par_genome %>%
  group_by(Genus) %>%
  summarise(n_genomes      = n(),
            specialisation = round(mean(specialisation), 4),
            ecart_type     = round(sd(specialisation), 4),
            .groups = "drop")


# ==============================================================================
#  (3) MISE EN RELATION
# ==============================================================================

tab <- merge(propension, spec_genre, by = "Genus")

MIN_GENOMES <- 2
tab_test <- tab[tab$n_genomes >= MIN_GENOMES, ]

cat("\n-- Propension et specialisation par genre --\n")
print(as.data.frame(tab[order(-tab$propension), ]), row.names = FALSE)
cat("\nGenres retenus pour le test (>=", MIN_GENOMES, "genomes en consortium) :",
    nrow(tab_test), "\n")

write.csv(tab, "ch2_propension_vs_specialisation.csv", row.names = FALSE)

if (nrow(tab_test) >= 5) {

  ct <- cor.test(tab_test$propension, tab_test$specialisation,
                 method = "spearman", exact = FALSE)
  cat("\nCorrelation de Spearman :  rho =", round(ct$estimate, 3),
      " p =", signif(ct$p.value, 4), "\n")
  note_effectif("rho_propension_specialisation", round(ct$estimate, 3), "")
  note_effectif("p_propension_specialisation", signif(ct$p.value, 4), "")

  ct2 <- cor.test(tab_test$n_total, tab_test$specialisation,
                  method = "spearman", exact = FALSE)
  cat("Controle, abondance vs specialisation : rho =", round(ct2$estimate, 3),
      " p =", signif(ct2$p.value, 4), "\n")


  # -- Figure ----------------------------------------------------------------
  fig <- ggplot(tab_test, aes(propension, specialisation)) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey55",
                fill = "grey88", linewidth = 0.5, formula = y ~ x) +
    geom_point(aes(size = n_genomes), colour = "#2F6690", alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = Genus), size = 2.9,
                             fontface = "italic", max.overlaps = 20,
                             seed = SEED) +
    scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_size_continuous(range = c(2, 6), name = "Genomes\nin consortium") +
    labs(x = "Proportion of genomes recovered in consortium",
         y = "Mean absolute CLR deviation from group profile") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggsave("Figure_2-7_propension_specialisation.pdf", fig,
           width = 6.4, height = 4.6)
    cat("\nEcrit Figure_2-7_propension_specialisation.pdf\n")
  } else {
    cat("\nPackage ggrepel absent : figure non produite.\n")
    cat("  install.packages(\"ggrepel\")\n")
  }

} else {
  cat("\nTrop peu de genres pour tester la relation.\n")
}

cat("\n24_ch2_specialisation_genre : termine.\n")
