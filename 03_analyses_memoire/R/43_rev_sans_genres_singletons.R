# ==============================================================================
#  43_rev_sans_genres_singletons.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 43_rev_sans_genres_singletons.R\n------------------------------------------------------------------\n")

exiger("43_rev_sans_genres_singletons.R", "01_data.R",
       c("meta_df", "cat_mat", "path_mat", "count_mat", "LEVELS_MAT"))
set.seed(SEED)

.res43 <- list()


# ==============================================================================
#  GENRES REPRÉSENTÉS PAR UN SEUL GÉNOME
# ==============================================================================

genres_singletons <- names(which(table(meta_df$Genus) == 1))
ech_sans_singletons <- meta_df$sample[!meta_df$Genus %in% genres_singletons]

note_effectif("rev43_genres_singletons", length(genres_singletons), "genres a un seul genome")
note_effectif("rev43_genomes", length(ech_sans_singletons),
              "genomes apres retrait des genres singletons")
cat("Genres singletons :", length(genres_singletons), "sur", length(unique(meta_df$Genus)),
    "| genomes conserves :", length(ech_sans_singletons), "\n")
print(genres_singletons)


# ==============================================================================
#  PERMANOVA PRINCIPALE, AVEC ET SANS LES GENRES SINGLETONS
# ==============================================================================

acc <- list()
for (niv in names(LEVELS_MAT)) {
  m <- LEVELS_MAT[[niv]]
  acc[[paste(niv, "tous")]] <- permanova_revision(dist(m), meta_df,
                                                  "tous les genres", niv)
  acc[[paste(niv, "sans")]] <- permanova_revision(dist(m[ech_sans_singletons, ]), meta_df,
                                                  "sans genres singletons", niv)
}
.res43$permanova <- bind_rows(acc)
print(.res43$permanova, row.names = FALSE)

write.csv(.res43$permanova, "rev_sans_singletons_permanova.csv", row.names = FALSE)
write.csv(data.frame(genre = genres_singletons), "rev_genres_singletons.csv",
          row.names = FALSE)

cat("\n43_rev_sans_genres_singletons : termine.\n")
