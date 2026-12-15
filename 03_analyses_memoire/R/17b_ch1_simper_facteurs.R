# ==============================================================================
#  17b_ch1_simper_facteurs.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 17b_ch1_simper_facteurs.R\n------------------------------------------------------------------\n")

exiger("17b_ch1_simper_facteurs.R", "01_data.R",
       c("meta_df", "cat_mat", "path_mat"))
set.seed(SEED)


# ==============================================================================
#  HELPERS
# ==============================================================================
simper_facteur <- function(mat, meta, facteur, niveau, sous_ens, tag) {

  grp   <- meta[[facteur]]
  valid <- !is.na(grp) & grp != ""
  if (sum(valid) < 6 || length(unique(grp[valid])) < 2) {
    cat("  ", tag, ": effectif insuffisant, saute\n", sep = ""); return(NULL)
  }

  m <- mat[valid, , drop = FALSE]
  g <- grp[valid]

  cat("\n-- ", tag, " (n = ", nrow(m), ") --\n", sep = "")
  print(table(g))

  sim <- simper(m, g, permutations = N_PERM)
  sm  <- summary(sim)

  out <- list()
  for (comp in names(sm)) {
    df <- as.data.frame(sm[[comp]])
    df$trait      <- rownames(df)
    df$comparison <- comp
    df$facteur    <- facteur
    df$niveau     <- niveau
    df$sous_ensemble <- sous_ens
    df$significatif  <- ifelse(!is.na(df$p) & df$p < 0.05, "OUI", "non")

    for (niv in unique(g)) {
      df[[paste0("CLR_", gsub("[^A-Za-z0-9]", "_", niv))]] <-
        round(colMeans(m[g == niv, df$trait, drop = FALSE]), 3)
    }

    df <- df[order(df$average, decreasing = TRUE), ]
    cat("\n  Comparaison :", comp, "| traits significatifs :",
        sum(df$significatif == "OUI"), "/", nrow(df), "\n")
    cols <- c("trait", "average", "ratio", "cumsum", "p", "significatif")
    print(head(df[, cols], 12), row.names = FALSE)

    f <- paste0("simper_", tolower(facteur), "_", tolower(niveau), "_",
                sous_ens, ".csv")
    write.csv(df, f, row.names = FALSE)
    out[[comp]] <- df
  }
  invisible(bind_rows(out))
}

dispersion_groupe <- function(mat, meta, facteur, niveau, sous_ens) {
  grp   <- meta[[facteur]]
  valid <- !is.na(grp) & grp != ""
  if (sum(valid) < 6 || length(unique(grp[valid])) < 2) return(NULL)

  d  <- dist(mat[valid, , drop = FALSE], method = "euclidean")
  bd <- betadisper(d, factor(grp[valid]))
  pt <- permutest(bd, permutations = N_PERM)
  p  <- pt$tab$`Pr(>F)`[1]

  noter_betadisper(paste0("SIMPER ", facteur, " (", sous_ens, ")"),
                   niveau, facteur, p, length(unique(grp[valid])))

  data.frame(
    sous_ensemble = sous_ens,
    niveau        = niveau,
    facteur       = facteur,
    groupe        = names(tapply(bd$distances, bd$group, mean)),
    n             = as.integer(table(bd$group)),
    dist_moyenne  = round(as.numeric(tapply(bd$distances, bd$group, mean)), 2),
    ecart_type    = round(as.numeric(tapply(bd$distances, bd$group, sd)), 2),
    betadisper_p  = p,
    stringsAsFactors = FALSE
  )
}


# ==============================================================================
#  EXÉCUTION
# ==============================================================================

ps_samp  <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]

jeux <- list(
  list(nom = "tous",        lignes = rownames(meta_df)),
  list(nom = "Pseudomonas", lignes = ps_samp)
)
niveaux <- list(Category = cat_mat, Pathway = path_mat)

cat("\nRappel du confondant genre x aquifere :\n")
tab_ga <- table(meta_df$Genus, meta_df$Aquifer)
n_un_site <- sum(rowSums(tab_ga > 0) == 1)
cat("  ", n_un_site, " genres sur ", nrow(tab_ga),
    " ne sont presents que dans un seul aquifere.\n", sep = "")
cat("  Pseudomonas : ", sum(meta_df$Genus == "Pseudomonas" &
                            meta_df$Aquifer == "Rigaud"), " a Rigaud, ",
    sum(meta_df$Genus == "Pseudomonas" &
        meta_df$Aquifer == "Saint-Lazare"), " a Saint-Lazare.\n", sep = "")

dispersions <- local({
  acc <- list()
  for (jeu in jeux) {
    for (niveau in names(niveaux)) {
      mat_sub  <- niveaux[[niveau]][jeu$lignes, , drop = FALSE]
      meta_sub <- meta_df[jeu$lignes, ]

      for (facteur in c("Aquifer", "Season")) {
        simper_facteur(mat_sub, meta_sub, facteur, niveau, jeu$nom,
                       tag = paste(facteur, niveau, jeu$nom, sep = " / "))
        acc[[paste(jeu$nom, niveau, facteur)]] <-
          dispersion_groupe(mat_sub, meta_sub, facteur, niveau, jeu$nom)
      }
    }
  }
  acc
})

disp_df <- bind_rows(dispersions)
cat("\n-- Dispersion : distance moyenne au centroide --\n")
print(disp_df, row.names = FALSE)
write.csv(disp_df, "ch1_dispersion_betadisper.csv", row.names = FALSE)

cat("\n17b_ch1_simper_facteurs : termine.\n")
