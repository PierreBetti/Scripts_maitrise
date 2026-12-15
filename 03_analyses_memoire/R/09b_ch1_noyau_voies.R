# ==============================================================================
#  09b_ch1_noyau_voies.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 09b_ch1_noyau_voies.R\n------------------------------------------------------------------\n")

exiger("09b_ch1_noyau_voies.R", "09_ch1_noyau_catabolique.R",
       c("meta_df", "count_mat", "meta_ko", "NOYAU"))
set.seed(SEED)

# -- Couverture par génome -----------------------------------------------------
tab_voies <- table(meta_ko$Pathway)
voies_ok  <- names(tab_voies)[tab_voies >= 6]
cat("\nVoies retenues (>= 6 orthologues) :", length(voies_ok),
    "sur", length(tab_voies), "\n")

cov_mat <- vapply(voies_ok, function(v) {
  cols <- which(meta_ko$Pathway == v)
  rowMeans(count_mat[, cols, drop = FALSE] > 0)
}, numeric(nrow(count_mat)))
rownames(cov_mat) <- rownames(count_mat)

genre_v <- meta_df$Genus[match(rownames(cov_mat), rownames(meta_df))]
if (any(is.na(genre_v))) stop("Genres non apparies", call. = FALSE)

cov_genre <- t(apply(cov_mat, 2, function(x) tapply(x, genre_v, median)))
cov_genre <- t(cov_genre)
est_noyau <- rownames(cov_genre) %in% NOYAU
n_genomes <- as.vector(table(genre_v)[rownames(cov_genre)])

cat("Genres :", nrow(cov_genre), " dont noyau :", sum(est_noyau), "\n")

# ==============================================================================
#  (A) SOCLE PARTAGÉ
# ==============================================================================
cat("\n-- (A) Socle partage --\n")

SEUIL_SOCLE <- 0.75

socle <- data.frame(
  voie      = colnames(cov_genre),
  n_genres  = colSums(cov_genre >= SEUIL_SOCLE),
  cov_med   = round(apply(cov_genre, 2, median), 3),
  cov_min   = round(apply(cov_genre, 2, min),    3),
  stringsAsFactors = FALSE)
socle <- socle[order(-socle$n_genres, -socle$cov_med), ]

cat("Voies couvertes a >=", SEUIL_SOCLE, "chez les 27 genres :",
    sum(socle$n_genres == nrow(cov_genre)), "\n")
print(head(socle, 30), row.names = FALSE)
write.csv(socle, "ch1_voies_socle.csv", row.names = FALSE)

# ==============================================================================
#  (B) NOYAU CONTRE HORS NOYAU
# ==============================================================================
cat("\n-- (B) Noyau contre hors noyau (Wilcoxon par voie, BH) --\n")

dicho <- data.frame(
  voie      = colnames(cov_genre),
  cov_noyau = round(apply(cov_genre[ est_noyau, , drop = FALSE], 2, median), 3),
  cov_hors  = round(apply(cov_genre[!est_noyau, , drop = FALSE], 2, median), 3),
  p = apply(cov_genre, 2, function(x)
        tryCatch(wilcox.test(x ~ est_noyau, exact = FALSE)$p.value,
                 error = function(e) NA_real_)),
  stringsAsFactors = FALSE)
dicho$ecart <- round(dicho$cov_noyau - dicho$cov_hors, 3)
dicho$fdr   <- p.adjust(dicho$p, method = "BH")
dicho <- dicho[order(dicho$fdr, -abs(dicho$ecart)), ]

cat("Voies significatives apres BH (FDR < 0,05) :",
    sum(dicho$fdr < 0.05, na.rm = TRUE), "sur", nrow(dicho), "\n")
print(head(dicho, 25), row.names = FALSE)
write.csv(dicho, "ch1_voies_noyau_vs_hors.csv", row.names = FALSE)
note_effectif("voies_sig_noyau_vs_hors",
              sum(dicho$fdr < 0.05, na.rm = TRUE),
              paste("sur", nrow(dicho), "voies testees, BH"))

# ==============================================================================
#  (C) VERSION CONTINUE
# ==============================================================================
cat("\n-- (C) Couverture contre abondance dans la collection (Spearman, BH) --\n")

conti <- data.frame(
  voie = colnames(cov_genre),
  rho  = apply(cov_genre, 2, function(x)
           suppressWarnings(cor(x, n_genomes, method = "spearman"))),
  p    = apply(cov_genre, 2, function(x)
           tryCatch(suppressWarnings(
             cor.test(x, n_genomes, method = "spearman",
                      exact = FALSE)$p.value),
             error = function(e) NA_real_)),
  stringsAsFactors = FALSE)
conti$fdr <- p.adjust(conti$p, method = "BH")
conti$rho <- round(conti$rho, 3)
conti <- conti[order(conti$fdr, -abs(conti$rho)), ]

cat("Voies significatives apres BH (FDR < 0,05) :",
    sum(conti$fdr < 0.05, na.rm = TRUE), "sur", nrow(conti), "\n")
print(head(conti, 25), row.names = FALSE)
write.csv(conti, "ch1_voies_vs_abondance.csv", row.names = FALSE)
note_effectif("voies_sig_abondance",
              sum(conti$fdr < 0.05, na.rm = TRUE),
              paste("sur", nrow(conti), "voies testees, BH"))

# -- Catégories fonctionnelles -------------------------------------------------
cat_voie <- meta_ko$Category[match(colnames(cov_genre), meta_ko$Pathway)]
noms_cat <- setNames(cat_voie, colnames(cov_genre))

for (nom in c("dicho", "conti")) {
  r <- get(nom)
  sig <- r$voie[which(r$fdr < 0.05)]
  if (length(sig)) {
    cat("\nCategories des voies significatives (", nom, ") :\n", sep = "")
    print(sort(table(noms_cat[sig]), decreasing = TRUE))
  } else {
    cat("\nAucune voie significative pour ", nom, ".\n", sep = "")
  }
}

.res09b <- list(couverture_genre = cov_genre, socle = socle,
                dichotomique = dicho, continu = conti)

cat("\n=== 09b_ch1_noyau_voies.R termine ===\n")
