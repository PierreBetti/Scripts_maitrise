# ==============================================================================
#  09_ch1_noyau_catabolique.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 09_ch1_noyau_catabolique.R\n------------------------------------------------------------------\n")

exiger("09_ch1_noyau_catabolique.R", "01_data.R",
       c("meta_df", "count_mat", "meta_ko"))
set.seed(SEED)

# -- Définition du noyau -------------------------------------------------------
NOYAU <- c("Pseudomonas", "Brevundimonas", "Arthrobacter", "Variovorax",
           "Microbacterium", "Exiguobacterium", "Bacillus", "Rhodococcus",
           "Stenotrophomonas")

tab_ga <- table(meta_df$Genus, meta_df$Aquifer)
noyau_calcule <- sort(rownames(tab_ga)[rowSums(tab_ga > 0) == 2])
cat("\n-- Verification du noyau --\n")
cat("Genres presents aux deux aquiferes :", length(noyau_calcule), "\n")
if (!setequal(noyau_calcule, NOYAU)) {
  cat("  ATTENTION : le noyau calcule differe de la liste codee en dur.\n")
  cat("  Calcule :", paste(noyau_calcule, collapse = ", "), "\n")
  cat("  Code    :", paste(sort(NOYAU),   collapse = ", "), "\n")
  cat("  On retient le noyau CALCULE.\n")
  NOYAU <- noyau_calcule
} else {
  cat("  Concordance avec la liste codee en dur.\n")
}
note_effectif("noyau_nb_genres", length(NOYAU), "genres aux deux aquiferes")

# -- Repérage des colonnes cataboliques ----------------------------------------
CAT_CATA <- "CARBON CATABOLISM PATHWAYS"

if (!CAT_CATA %in% meta_ko$Category) {
  cat("\n!! Categorie introuvable. Categories disponibles :\n")
  print(sort(unique(meta_ko$Category)))
  stop("Ajuster CAT_CATA dans 09_ch1_noyau_catabolique.R", call. = FALSE)
}

idx_cata   <- which(meta_ko$Category == CAT_CATA)
voies_cata <- meta_ko$Pathway[idx_cata]
voies_tout <- meta_ko$Pathway

cat("\nColonnes cataboliques :", length(idx_cata), "KO sur", ncol(count_mat), "\n")
cat("Voies cataboliques distinctes :", length(unique(na.omit(voies_cata))), "\n")

# -- Comptages par génome ------------------------------------------------------
pres_cata <- count_mat[, idx_cata, drop = FALSE] > 0
pres_tout <- count_mat > 0

n_voies <- function(pres, voies) {
  apply(pres, 1, function(x) length(unique(na.omit(voies[x]))))
}

d <- data.frame(
  genome       = rownames(count_mat),
  genre        = meta_df$Genus[match(rownames(count_mat), rownames(meta_df))],
  ko_cata      = rowSums(pres_cata),
  ko_total     = rowSums(pres_tout),
  voies_cata   = n_voies(pres_cata, voies_cata),
  voies_total  = n_voies(pres_tout, voies_tout),
  stringsAsFactors = FALSE
)
d$part_cata <- d$voies_cata / d$voies_total
d$noyau     <- ifelse(d$genre %in% NOYAU, "noyau", "hors_noyau")

if (any(is.na(d$genre)))
  stop("Genres non apparies entre count_mat et meta_df", call. = FALSE)

# -- Table par genre -----------------------------------------------------------
par_genre <- aggregate(
  cbind(ko_cata, ko_total, voies_cata, voies_total, part_cata) ~ genre + noyau,
  data = d, FUN = median)
par_genre$n_genomes <- as.vector(table(d$genre)[par_genre$genre])
par_genre <- par_genre[order(par_genre$noyau, -par_genre$voies_cata), ]
par_genre$part_cata <- round(par_genre$part_cata, 4)

cat("\n-- Medianes par genre --\n")
print(par_genre, row.names = FALSE)
write.csv(par_genre, "ch1_noyau_catabolique_par_genre.csv", row.names = FALSE)
cat("Ecrit ch1_noyau_catabolique_par_genre.csv\n")

# -- Tests ---------------------------------------------------------------------
tester_noyau <- function(var, donnees, unite) {
  f  <- as.formula(paste(var, "~ noyau"))
  w  <- wilcox.test(f, data = donnees, exact = FALSE)
  m1 <- median(donnees[[var]][donnees$noyau == "noyau"])
  m0 <- median(donnees[[var]][donnees$noyau == "hors_noyau"])
  cat(sprintf("  %-12s %-8s  noyau = %8.3f   hors = %8.3f   W = %6.1f   p = %.4f\n",
              var, unite, m1, m0, unname(w$statistic), w$p.value))
  data.frame(variable = var, unite = unite,
             mediane_noyau = round(m1, 4), mediane_hors = round(m0, 4),
             W = unname(w$statistic), p = signif(w$p.value, 3),
             stringsAsFactors = FALSE)
}

cat("\n-- Test de reference : par GENRE (n =", sum(par_genre$noyau == "noyau"),
    "contre", sum(par_genre$noyau == "hors_noyau"), ") --\n")
res_genre <- do.call(rbind, lapply(
  c("voies_cata", "ko_cata", "part_cata", "voies_total"),
  tester_noyau, donnees = par_genre, unite = "genre"))

cat("\n-- Test indicatif : par GENOME (non independants) --\n")
res_genome <- do.call(rbind, lapply(
  c("voies_cata", "ko_cata", "part_cata", "voies_total"),
  tester_noyau, donnees = d, unite = "genome"))

res <- rbind(res_genre, res_genome)
write.csv(res, "ch1_noyau_catabolique_tests.csv", row.names = FALSE)
cat("Ecrit ch1_noyau_catabolique_tests.csv\n")

for (i in which(res$unite == "genre"))
  note_effectif(paste0("noyau_", res$variable[i]), res$p[i],
                paste0("mediane ", res$mediane_noyau[i], " vs ",
                       res$mediane_hors[i], " (par genre)"))

# -- Contrôle sans Pseudomonas ---------------------------------------------------
cat("\n-- Controle : noyau sans Pseudomonas --\n")
pg_sans <- par_genre[par_genre$genre != "Pseudomonas", ]
res_sans <- do.call(rbind, lapply(
  c("voies_cata", "part_cata"),
  tester_noyau, donnees = pg_sans, unite = "sans_Ps"))
write.csv(res_sans, "ch1_noyau_catabolique_sans_pseudomonas.csv", row.names = FALSE)
cat("Ecrit ch1_noyau_catabolique_sans_pseudomonas.csv\n")


# -- Voies cataboliques par genre ------------------------------------------------

voies_uniques <- sort(unique(na.omit(voies_cata)))

presence_genre <- sapply(voies_uniques, function(v) {
  cols <- idx_cata[which(voies_cata == v)]
  porte <- rowSums(count_mat[, cols, drop = FALSE] > 0) > 0
  tapply(porte, d$genre, function(x) mean(x) >= 0.5)
})

pg <- as.data.frame(t(presence_genre))
pg$n_noyau <- rowSums(pg[, colnames(pg) %in% NOYAU])
pg$n_hors  <- rowSums(pg[, setdiff(colnames(pg), c(NOYAU, "n_noyau"))])
pg$voie    <- rownames(pg)

socle <- pg[pg$n_noyau == length(NOYAU), c("voie", "n_noyau", "n_hors")]
cat("\nVoies cataboliques presentes chez les", length(NOYAU),
    "genres du noyau :", nrow(socle), "\n")
print(socle[order(-socle$n_hors), ], row.names = FALSE)

ecart <- pg[, c("voie", "n_noyau", "n_hors")]
ecart$diff <- ecart$n_noyau / length(NOYAU) - ecart$n_hors / 18
ecart <- ecart[order(-abs(ecart$diff)), ]
cat("\nVoies les plus contrastees entre noyau et hors noyau :\n")
print(head(ecart, 20), row.names = FALSE)

write.csv(pg, "ch1_noyau_voies_par_genre.csv", row.names = FALSE)
cat("Ecrit ch1_noyau_voies_par_genre.csv\n")

.res09 <- list(par_genre = par_genre, par_genome = d,
               tests = res, sans_pseudomonas = res_sans)

cat("\n=== 09_ch1_noyau_catabolique.R termine ===\n")
