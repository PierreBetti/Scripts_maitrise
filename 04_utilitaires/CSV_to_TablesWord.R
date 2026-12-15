# ==============================================================================
#  CSV_to_TablesWord.R
# ==============================================================================

suppressPackageStartupMessages({
  library(officer); library(flextable)
})

DIR_TABLES <- c(file.path("03_analyses_memoire", "out", "tables"),
                file.path("..", "03_analyses_memoire", "out", "tables"),
                file.path("out", "tables"))
DIR_TABLES <- DIR_TABLES[dir.exists(DIR_TABLES)][1]
if (is.na(DIR_TABLES)) stop("Dossier out/tables introuvable : lancer master.R d'abord.")
SORTIE      <- file.path(DIR_TABLES, "Annexe_B_tableaux.docx")

POLICE   <- "Calibri"
TAILLE   <- 8
LARGEUR  <- 6.0
ITALIQUE <- c("Pseudomonas", "Bacillus", "Brevundimonas", "Arthrobacter", "Variovorax",
              "Microbacterium", "Deinococcus", "Rhodococcoides", "P\\. fluorescens",
              "P\\. putida", "B\\. wiedmannii", "Escherichia")


# ==============================================================================
#  FORMATS
# ==============================================================================

fr_num <- function(x, d = 3) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.na(x), "-", formatC(x, digits = d, format = "f", decimal.mark = ","))
}

fr_ent <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.na(x), "-", formatC(x, format = "d", big.mark = " "))
}

fr_p <- function(p) {
  p <- suppressWarnings(as.numeric(p))
  ifelse(is.na(p), "-",
         ifelse(p < 0.001, "< 0,001",
                ifelse(p < 0.01, formatC(p, digits = 3, format = "f", decimal.mark = ","),
                       formatC(p, digits = 3, format = "f", decimal.mark = ","))))
}

fr_dec <- function(x) gsub("(\\d)\\.(\\d)", "\\1,\\2", x)

ACCENTS <- c(
  "\\bEspece\\b" = "Espèce", "\\bCompletude\\b" = "Complétude",
  "sequencage" = "séquençage", "\\bQualite\\b" = "Qualité",
  "\\bgenomes\\b" = "génomes", "\\bgenome\\b" = "génome",
  "\\bdetectes\\b" = "détectés", "excedentaires" = "excédentaires",
  "\\bpartagee\\b" = "partagée", "\\bR2\\b" = "R²",
  "\\baquifere\\b" = "aquifère", "\\bAquifere\\b" = "Aquifère",
  "\\bmeme\\b" = "même", "\\bdifferents\\b" = "différents",
  "\\bSource\\b" = "Mode d’obtention",
  "\\bcontre attendu nul\\b" = "contre attendu sous le modèle nul")

fr_txt <- function(x) {
  x <- as.character(x)
  for (k in names(ACCENTS)) x <- gsub(k, ACCENTS[[k]], x, perl = TRUE)
  x
}

saison_fr  <- function(x) c(winter = "Hiver", summer = "Été")[as.character(x)]
facteur_fr <- function(x) {
  d <- c(Genus = "Genre", Aquifer = "Aquifère", Season = "Saison", Species = "Espèce",
         Habitat = "Habitat", Dataset = "Origine", KM_cluster = "Groupe k-means",
         Version = "Ronde", Source = "Mode d’obtention")
  x <- sub("\\.\\.\\.[0-9]+$", "", as.character(x))
  ifelse(x %in% names(d), d[x], x)
}
niveau_fr <- function(x) {
  d <- c(Category = "Catégorie", category = "Catégorie", Pathway = "Voie",
         pathway = "Voie", KO = "Orthologue", ko = "Orthologue")
  ifelse(as.character(x) %in% names(d), d[as.character(x)], as.character(x))
}
groupe_fr <- function(x) ifelse(x %in% c("winter", "summer"), saison_fr(x), x)
oui_non <- function(x) ifelse(as.logical(x), "Oui", "Non")

norm_id <- function(x) {
  x <- sub("\\.assembly", "", as.character(x))
  sub("^barcode([0-9])([._])", "barcode0\\1\\2", x)
}

lire <- function(f) {
  p <- file.path(DIR_TABLES, f)
  if (!file.exists(p)) { message("  [ABSENT] ", f); return(NULL) }
  read.csv(p, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
}

termes <- function(df) {
  if (is.null(df)) return(NULL)
  t <- sub("\\.\\.\\.[0-9]+$", "", df[[1]])
  df$n <- sum(df$Df[!t %in% c("Total")], na.rm = TRUE) + 1
  df$terme <- t
  df[!t %in% c("Residual", "Total"), ]
}


# ==============================================================================
#  CONSTRUCTION DES TABLEAUX
# ==============================================================================

nettoyer <- function(x) {
  x <- gsub("'", "’", x)
  x <- gsub("[‒–—―−]", "-", x)
  x <- gsub("[\u00a0\u202f\u2009]", " ", x)
  x <- gsub("≥", ">=", x)
  x <- gsub("≤", "<=", x)
  gsub("[«»“”]\\s?", "", x)
}

TAB <- list()
ajouter <- function(cle, titre, df, note = NULL, ital = NULL, entete2 = NULL) {
  if (is.null(df) || !nrow(df)) { message("  [VIDE] ", cle); return(invisible()) }
  df[] <- lapply(df, function(x) if (is.character(x)) nettoyer(x) else x)
  names(df) <- nettoyer(names(df))
  titre <- nettoyer(titre)
  if (!is.null(note)) note <- nettoyer(note)
  TAB[[cle]] <<- list(titre = titre, df = df, note = note, ital = ital, entete2 = entete2)
}

ORDRE <- c("taxonomie", "genomes", "souches", "pur_consortium", "pseudo_permanova",
           "permanova150", "robustesse", "rarefaction", "hotelling_paires", "betadisper",
           "saison_ronde", "hotelling_kegg", "voies_simper", "especes_aquifere",
           "composition", "genre_milieu", "affinites", "compl_global", "rho_groupes",
           "top30", "controles_paires", "inversions", "stats_cultures", "coculture_attendue")
lettre <- function(cle) LETTERS[match(cle, ORDRE)]

cat("Construction des tableaux\n")

# -- Taxonomie -----------------------------------------------------------------
J <- lire("ch1_annexe_taxonomie.csv")
if (!is.null(J)) {
  ITALIQUE <- unique(c(ITALIQUE, J$Genre))
  J$Bin <- norm_id(J$Bin)
  J <- J[order(sub(".*_", "", J$Bin), J$Bin), ]
  ajouter("taxonomie",
    "Identification taxonomique des 150 génomes retenus, avec leur aquifère et leur saison d’origine, leur mode d’obtention et le milieu de culture ayant permis l’isolement de la souche.",
    data.frame(`Génome` = J$Bin, Genre = J$Genre, `Aquifère` = J$Aquifere,
               Saison = saison_fr(J$Saison), Milieu = J$Milieu,
               Obtention = ifelse(J$Obtention == "Isolat pur", "Isolat pur", "Consortium"),
               check.names = FALSE),
    note = "Les consortiums ne comptant qu’un seul génome correspondent aux assemblages dont les autres génomes n’ont pas satisfait les seuils de qualité.",
    ital = "Genre")
}

# -- Statistiques des genomes ---------------------------------------------------
G <- lire("annexe_genomes.csv")
if (!is.null(G)) {
  G$id <- norm_id(G$id)
  G <- G[order(G$ronde, G$id), ]
  ajouter("genomes",
    "Statistiques d’assemblage, profondeur de séquençage, qualité, souche et espèce des 150 génomes.",
    data.frame(`Génome` = G$id, `Taille (Mpb)` = fr_num(G$taille_pb / 1e6, 2),
               Contigs = fr_ent(G$contigs), `N50 (Mpb)` = fr_num(G$n50_pb / 1e6, 2),
               `GC (%)` = fr_num(100 * G$gc, 0), `Profondeur (x)` = fr_num(G$profondeur_x, 0),
               `Complétude (%)` = fr_num(G$completude, 2),
               `Contamination (%)` = fr_num(G$contamination, 2),
               Souche = G$souche, `Espèce` = G$espece, check.names = FALSE),
    note = "Souche : génomes partageant une ANI d’au moins 99,9 % sur au moins la moitié de leur longueur ; espèce : ANI d’au moins 95 % (skani). Les codes de souche et d’espèce sont des identifiants arbitraires. Complétude et contamination estimées par CheckM2.")
}

# -- Souches obtenues plus d'une fois ----------------------------------------------
P <- lire("annexe_paires_ANI.csv")
if (!is.null(G) && !is.null(J) && !is.null(P)) {
  P$genome_A <- norm_id(P$genome_A); P$genome_B <- norm_id(P$genome_B)
  M <- merge(G[, c("id", "souche", "espece", "ronde")], J, by.x = "id", by.y = "Bin")
  rep <- names(which(table(M$souche) > 1))
  rep <- rep[order(-table(M$souche)[rep], rep)]
  S <- do.call(rbind, lapply(rep, function(s) {
    m <- M[M$souche == s, ]
    a <- P$ANI[P$genome_A %in% m$id & P$genome_B %in% m$id]
    data.frame(Souche = s, `Espèce` = m$espece[1],
               Genre = paste(sort(unique(m$Genre)), collapse = ", "),
               `Génomes` = nrow(m),
               Rondes = paste(sort(unique(m$ronde)), collapse = ", "),
               `Aquifères` = paste(sort(unique(m$Aquifere)), collapse = ", "),
               `Isolats purs` = sum(m$Obtention == "Isolat pur"),
               Consortiums = sum(m$Obtention != "Isolat pur"),
               `ANI minimale (%)` = if (length(a)) fr_num(min(a), 2) else "-",
               check.names = FALSE)
  }))
  ajouter("souches",
    "Souches obtenues plus d’une fois, avec leur nombre de génomes, leur origine et l’identité nucléotidique moyenne (ANI) minimale entre leurs génomes.",
    S, ital = "Genre",
    note = "Aucune paire de génomes ne présente d’ANI comprise entre 99,13 et 99,90 %. La liste complète des paires comparées figure dans le fichier annexe_paires_ANI.csv fourni avec les scripts.")
}

# -- Isolats purs contre consortium chez Pseudomonas ------------------------------------
O <- lire("ch1_annexe_purs_consortium.csv")
if (!is.null(O)) {
  ajouter("pur_consortium",
    "Comparaison des isolats purs et des génomes de consortium chez les 46 Pseudomonas. Contribution du mode d’obtention avant et après introduction de covariables, qualité et contenu des génomes, et origine des orthologues excédentaires.",
    data.frame(Analyse = fr_txt(O$Analyse), `Modèle` = fr_txt(O$Modele),
               Statistique = fr_txt(O$Statistique), Valeur = fr_dec(fr_txt(O$Valeur)),
               p = ifelse(O$p == "" | is.na(O$p), "-", fr_p(O$p)), check.names = FALSE),
    ital = c("Analyse", "Modèle"))
}

# -- PERMANOVA Pseudomonas ---------------------------------------------------------
perm_lignes <- function(df, jeu, modele) {
  df <- termes(df); if (is.null(df) || !nrow(df)) return(NULL)
  data.frame(`Jeu de génomes` = paste0(jeu, " (n = ", df$n, ")"), `Modèle` = modele,
             Terme = facteur_fr(df$terme), `R²` = fr_num(df$R2, 4), F = fr_num(df$F, 2),
             p = fr_p(df$`Pr(>F)`), check.names = FALSE)
}
HS <- lire("rev_habitat_une_souche_permanova.csv")
hs_lignes <- if (!is.null(HS)) {
  h <- HS[HS$jeu == "un isolat par souche" & !is.na(HS$R2), ]
  data.frame(`Jeu de génomes` = ifelse(grepl("Habitat", h$modele),
                                          paste0("Aquifère et sol, un isolat par souche (n = ", h$n, ")"),
                                          paste0("Aquifère seul, un isolat par souche (n = ", h$n, ")")),
             `Modèle` = ifelse(grepl("Habitat", h$modele), "Espèce + Habitat", "Espèce + Origine"),
             Terme = ifelse(grepl("Habitat", h$modele), "Habitat", "Origine"),
             `R²` = fr_num(h$R2, 4), F = "-", p = fr_p(h$p), check.names = FALSE)
}
WS <- lire("permanova_within_species.csv")
ws_lignes <- if (!is.null(WS)) do.call(rbind, lapply(split(WS, WS$Species), function(w)
  perm_lignes(w[, names(w) != "Species"], paste0(w$Species[1], ", aquifère seul"), "Origine")))
PA <- rbind(
  perm_lignes(lire("permanova_kegg_comparison.csv"), "Tous habitats", "Espèce + Habitat"),
  perm_lignes(lire("permanova_aquifer_vs_soil.csv"), "Aquifère et sol", "Espèce + Habitat"),
  hs_lignes[grepl("et sol", hs_lignes[[1]]), ],
  perm_lignes(lire("permanova_aquifer_mine_vs_kegg.csv"), "Aquifère seul", "Espèce + Origine"),
  hs_lignes[grepl("seul", hs_lignes[[1]]), ],
  perm_lignes(lire("permanova_aquifer_dataset_only.csv"), "Aquifère seul", "Origine"),
  ws_lignes,
  perm_lignes(lire("permanova_kmeans_clusters.csv"), "Aquifère et sol", "Groupe k-means"),
  perm_lignes(lire("permanova_kmeans_habitat_controlled.csv"), "Aquifère et sol", "Habitat + Groupe k-means"))
ajouter("pseudo_permanova",
  "Résultats des PERMANOVA sur les facteurs structurant les profils métaboliques des Pseudomonas, avec tous les isolats puis avec un seul isolat par souche.",
  PA, ital = "Jeu de génomes",
  note = "Effets marginaux, 999 permutations. Habitat : aquifère contre sol et rhizosphère ; Origine : génomes de cette étude contre références KEGG. Les analyses à un seul isolat par souche ne rapportent que le terme d’intérêt.")

# -- PERMANOVA 150 genomes ------------------------------------------------------
P150 <- do.call(rbind, lapply(c("category", "pathway", "ko"), function(l) {
  d <- termes(lire(paste0("permanova_ch1_", l, ".csv"))); if (is.null(d)) return(NULL)
  data.frame(Niveau = niveau_fr(l), Facteur = facteur_fr(d$terme), ddl = d$Df,
             `R²` = fr_num(d$R2, 4), F = fr_num(d$F, 2), p = fr_p(d$`Pr(>F)`),
             check.names = FALSE)
}))
ajouter("permanova150",
  "Résultats des PERMANOVA marginales sur les facteurs genre, aquifère et saison, à trois niveaux de résolution fonctionnelle (150 génomes).",
  P150, note = "Distance d’Aitchison, effets marginaux, 999 permutations.")

# -- Robustesse du modele principal ----------------------------------------------
rob <- function(df, garder, libelle) {
  if (is.null(df)) return(NULL)
  d <- df[df$analyse == garder, ]
  data.frame(Analyse = paste0(libelle, " (", d$n_genomes, " génomes, ", d$n_genres, " genres)"),
             Niveau = niveau_fr(d$niveau), Facteur = facteur_fr(d$facteur), ddl = d$Df,
             `R²` = fr_num(d$R2, 4), F = fr_num(d$F, 2), p = fr_p(d$p), check.names = FALSE)
}
MT <- lire("rev_jaccard_mantel.csv")
ajouter("robustesse",
  "Modèle principal réajusté avec un seul génome par souche, sans les genres représentés par un seul génome et avec la distance de Jaccard.",
  rbind(rob(lire("rev_une_souche_permanova.csv"), "un genome par souche", "Un génome par souche"),
        rob(lire("rev_sans_singletons_permanova.csv"), "sans genres singletons", "Sans genres singletons"),
        rob(lire("rev_jaccard_permanova.csv"), "Jaccard (presence/absence)", "Jaccard, présence et absence")),
  note = paste0("Effets marginaux, 999 permutations. Le modèle de référence figure au Tableau ",
                lettre("permanova150"), ".",
                if (!is.null(MT)) paste0(" Les distances de Jaccard et d’Aitchison concordent (r de Mantel, Spearman = ",
                                         fr_num(MT$r[1], 2), " ; p = ", fr_p(MT$p[1]), " ; ",
                                         MT$n_genomes[1], " génomes).")))

# -- Rarefaction ---------------------------------------------------------------
CONTR <- c("Both aquifers" = "Genres présents dans les deux aquifères",
           "Both seasons" = "Genres présents dans les deux saisons",
           "Both aquifers + seasons" = "Genres présents dans les deux aquifères et les deux saisons")
rar <- function(df, contrainte, seuil, n_col, it_col = "valid_iterations") {
  if (is.null(df)) return(NULL)
  data.frame(Contrainte = contrainte, `Minimum par cellule` = seuil, Niveau = niveau_fr(df$level),
             Facteur = facteur_fr(df$factor), `Itérations significatives (%)` = fr_num(df$pct_significant, 1),
             Robuste = oui_non(df$robust), `Itérations` = df[[it_col]], `n par cellule` = df[[n_col]],
             check.names = FALSE)
}
R3 <- lire("progressive_constraints_rarefaction_min3.csv")
R5 <- lire("progressive_constraints_rarefaction_min5.csv")
RV <- lire("ch1_rarefaction_saison_dans_V1.csv")
ajouter("rarefaction",
  "Contrôle de robustesse des effets de la saison et de l’aquifère par raréfaction permutée.",
  rbind(rar(lire("rarefaction_robustness.csv"), "Aucune (tous les génomes)", "-", "subsample_per_group"),
        rar(lire("rarefaction_pseudomonas.csv"), "Pseudomonas seulement", "-", "subsample_per_group"),
        if (!is.null(R3)) rar(transform(R3, constraint = NULL), CONTR[R3$constraint], "3", "subsample_per_cell"),
        if (!is.null(R5)) rar(transform(R5, constraint = NULL), CONTR[R5$constraint], "5", "subsample_per_cell"),
        if (!is.null(RV)) data.frame(Contrainte = "Saison à l’intérieur de la ronde V1", `Minimum par cellule` = "-",
                                     Niveau = niveau_fr(RV$niveau), Facteur = "Saison",
                                     `Itérations significatives (%)` = fr_num(RV$pct_significatif, 1),
                                     Robuste = oui_non(RV$robuste), `Itérations` = RV$iterations_valides,
                                     `n par cellule` = RV$n_par_saison, check.names = FALSE)),
  ital = "Contrainte",
  note = "Un effet est considéré robuste lorsqu’il demeure significatif (p < 0,05) dans plus de 95 % des itérations. Minimum par cellule : nombre minimal de génomes requis dans chaque combinaison genre, saison et aquifère.")

# -- Hotelling par paires ------------------------------------------------------
H2 <- lire("hotelling_ch1_betadisper_violated.csv")
if (!is.null(H2)) {
  H2 <- H2[order(match(H2$level, c("Category", "Pathway", "KO")), H2$factor, H2$group1, H2$group2), ]
  ajouter("hotelling_paires",
    "Tests T² de Hotelling par paires pour les combinaisons de niveau et de facteur où l’homogénéité des dispersions n’est pas respectée.",
    data.frame(Niveau = niveau_fr(H2$level), Facteur = facteur_fr(H2$factor),
               `Groupe 1` = paste0(groupe_fr(H2$group1), " (n = ", H2$n1, ")"),
               `Groupe 2` = paste0(groupe_fr(H2$group2), " (n = ", H2$n2, ")"),
               Axes = H2$axes_used, `T²` = fr_num(H2$T2, 2), p = fr_p(H2$p_value),
               `p ajustée` = fr_p(H2$p_adj_BH), check.names = FALSE),
    ital = c("Groupe 1", "Groupe 2"),
    note = "999 permutations ; p ajustée selon Benjamini et Hochberg sur l’ensemble des paires de chaque niveau.")
}

# -- Betadisper ----------------------------------------------------------------
ANALYSES <- c("PERMANOVA principale (Genus+Aquifer+Season)" = "Modèle principal (genre + aquifère + saison)",
              "Aquifere vs sol/rhizosphere" = "Pseudomonas, aquifère contre sol",
              "Sous-ensemble aquifere (Mine vs KEGG)" = "Pseudomonas d’aquifère, cette étude contre KEGG",
              "Purs vs consortium (46 genomes)" = "Pseudomonas, isolats purs contre consortium",
              "SIMPER Aquifer (tous)" = "SIMPER aquifère, tous les génomes",
              "SIMPER Aquifer (Pseudomonas)" = "SIMPER aquifère, Pseudomonas",
              "SIMPER Season (tous)" = "SIMPER saison, tous les génomes",
              "SIMPER Season (Pseudomonas)" = "SIMPER saison, Pseudomonas",
              "Saison dans V1" = "Saison à l’intérieur de la ronde V1",
              "Saison Pseudomonas V1" = "Saison, Pseudomonas de la ronde V1",
              "Ronde en hiver" = "Ronde à l’intérieur de la campagne hivernale",
              "Ronde Pseudomonas hiver" = "Ronde, Pseudomonas de la campagne hivernale")
analyse_fr <- function(x) ifelse(x %in% names(ANALYSES), ANALYSES[x], x)
BD <- lire("00_betadisper.csv")
if (!is.null(BD)) ajouter("betadisper",
  "Tests d’homogénéité des dispersions intragroupes (betadisper) pour l’ensemble des analyses multivariées, par niveau de résolution fonctionnelle et par facteur.",
  data.frame(Analyse = analyse_fr(BD$analyse), Niveau = niveau_fr(BD$niveau),
             Facteur = facteur_fr(BD$facteur), Groupes = BD$n_groupes, p = fr_p(BD$p),
             `Homogénéité` = ifelse(toupper(BD$homogeneite) == "VIOLEE", "Non respectée", "Respectée"),
             check.names = FALSE),
  note = "999 permutations (permutest). Homogénéité non respectée : p < 0,05.")

# -- Saison contre ronde ------------------------------------------------------
SL <- lire("ch1_saison_vs_lot_synthese.csv")
if (!is.null(SL)) ajouter("saison_ronde",
  "Effet de la saison à l’intérieur de la ronde V1 et effet de la ronde de séquençage à l’intérieur de la campagne hivernale, pour l’ensemble des génomes puis pour les seuls Pseudomonas.",
  data.frame(Analyse = analyse_fr(SL$analyse), Niveau = niveau_fr(SL$niveau),
             Terme = facteur_fr(SL$terme), n = SL$n, `R²` = fr_num(SL$R2, 4), p = fr_p(SL$p),
             `p (betadisper)` = fr_p(SL$betadisper_p), check.names = FALSE),
  note = "PERMANOVA marginales avec le genre en covariable, 999 permutations.")

# -- Hotelling Pseudomonas contre KEGG ------------------------------------------------
HK <- lire("hotelling_aquifer_mine_vs_kegg.csv")
if (!is.null(HK)) ajouter("hotelling_kegg",
  "Test T² de Hotelling par permutation comparant les centroïdes des génomes de Pseudomonas d’aquifère de cette étude à ceux des génomes de référence KEGG d’aquifère.",
  data.frame(Comparaison = ifelse(HK$Species == "Overall", "Ensemble des Pseudomonas d’aquifère", HK$Species),
             `Cette étude (n)` = HK$n_Mine, `Références (n)` = HK$n_KEGG,
             `Axes retenus` = HK$axes_used, `T²` = fr_num(HK$T2, 2), p = fr_p(HK$p_value),
             check.names = FALSE),
  ital = "Comparaison",
  note = "999 permutations. Axes retenus : axes principaux cumulant au moins 80 % de la variance, plafonnés au tiers de l’effectif total.")

# -- Modeles par voie --------------------------------------------------------------
MV <- lire("rev_modeles_par_voie_habitat.csv")
if (!is.null(MV)) {
  MV <- MV[MV$retenue_SIMPER %in% c(TRUE, "TRUE"), ]
  MV$col <- paste(MV$espece_controlee, MV$jeu)
  voies <- unique(MV$voie[order(MV$p_adj_BH[MV$col == "FALSE tous les isolats"][match(MV$voie, MV$voie[MV$col == "FALSE tous les isolats"])])])
  pc <- function(c) fr_p(MV$p_adj_BH[MV$col == c][match(voies, MV$voie[MV$col == c])])
  ajouter("voies_simper",
    paste0("Modèles linéaires conduits voie par voie sur les ", length(voies),
           " voies retenues par l’analyse SIMPER entre les Pseudomonas d’aquifère de cette étude et les références KEGG d’aquifère."),
    data.frame(Voie = trimws(voies), `Tous les isolats` = pc("FALSE tous les isolats"),
               `Un isolat par souche` = pc("FALSE un isolat par souche"),
               `Espèce contrôlée` = pc("TRUE tous les isolats"),
               `Espèce contrôlée, un isolat par souche` = pc("TRUE un isolat par souche"),
               check.names = FALSE),
    note = "Valeurs p ajustées selon Benjamini et Hochberg sur l’ensemble des voies testées. Les colonnes Espèce contrôlée ajoutent l’espèce comme covariable.")
}

# -- Especes par aquifere -------------------------------------------------------------
EA <- lire("ch1_especes_par_aquifere.csv")
if (!is.null(EA)) ajouter("especes_aquifere",
  "Répartition spécifique des Pseudomonas par aquifère.",
  setNames(EA, c("Espèce", names(EA)[-1])), ital = "Espèce")

# -- Composition des consortiums -----------------------------------------------------
TEST_FR <- function(x) sub("Fisher exact \\(Monte-Carlo\\)", "Test exact de Fisher (Monte-Carlo)", x)
CT <- lire("ch2_composition_tests.csv")
if (!is.null(CT)) ajouter("composition",
  "Tests de composition des consortiums. Effet de la saison, de l’aquifère et du genre sur la propension à l’association, et effet du site et de la saison sur la taille des groupes.",
  data.frame(Question = CT$question, Test = TEST_FR(CT$test), Lignes = CT$n_lignes,
             Colonnes = ifelse(is.na(CT$n_colonnes), "-", CT$n_colonnes), p = fr_p(CT$p),
             check.names = FALSE))

# -- Genre et milieu de culture ---------------------------------------------------
GM <- lire("ch2_genre_milieu.csv")
GT <- lire("ch2_genre_milieu_tests.csv")
if (!is.null(GM)) {
  milieux <- unique(sub("_(consortium|pur)$", "", grep("_(consortium|pur)$", names(GM), value = TRUE)))
  cols <- as.vector(rbind(paste0(milieux, "_consortium"), paste0(milieux, "_pur")))
  D <- GM[, c("Genus", cols, "total")]
  names(D) <- c("Genre", paste0(rep(milieux, each = 2), " ", c("C", "P")), "Total")
  ajouter("genre_milieu",
    "Nombre de génomes de chaque genre par milieu de culture d’origine et mode d’obtention, et tests exacts de Fisher correspondants.",
    D, ital = "Genre",
    entete2 = list(haut = c("Genre", rep(milieux, each = 2), "Total"),
                   bas = c("Genre", rep(c("Consortium", "Isolat pur"), length(milieux)), "Total")),
    note = if (!is.null(GT)) paste0("Test exact de Fisher, valeur p estimée par simulation de Monte-Carlo : ",
                                    paste0(c("tous les génomes", "isolats purs", "génomes de consortium"),
                                           " p = ", fr_p(GT$p), collapse = " ; "), "."))
}

# -- Affinites entre genres ---------------------------------------------------------
AF <- lire("ch2_affinites_genres.csv")
if (!is.null(AF)) {
  AF <- AF[order(-AF$obs, AF$p), ]
  ajouter("affinites",
    "Nombre de consortiums réunissant chaque paire de genres, comparé au modèle nul par permutation, avec l’enrichissement correspondant.",
    data.frame(Paire = AF$paire, `Observé` = AF$obs, Attendu = fr_num(AF$attendu, 2),
               Enrichissement = fr_num(AF$enrichissement, 2), p = fr_p(AF$p),
               `p ajustée` = fr_p(AF$p_adj_BH), check.names = FALSE),
    ital = "Paire",
    note = "2 000 permutations, test unilatéral ; p ajustée selon Benjamini et Hochberg sur l’ensemble des paires observées.")
}

# -- Complementarite globale ---------------------------------------------------------
CG <- lire("complementarity_global_summary.csv")
if (!is.null(CG)) ajouter("compl_global",
  "Synthèse du test global de complémentarité fonctionnelle : comparaison du ρ de Spearman moyen intragroupe observé à la distribution nulle.",
  data.frame(Statistique = c("Nombre de groupes", "ρ moyen intragroupe observé",
                             "ρ moyen attendu (modèle nul)", "Groupes avec ρ < 0",
                             "p unilatéral (observé < attendu)", "p unilatéral (observé > attendu)",
                             "p bilatéral"),
             Valeur = c(CG$n_groups, fr_num(CG$obs_mean_rho, 3), fr_num(CG$null_mean_rho, 3),
                        paste0(CG$n_groups_rho_negative, " sur ", CG$n_groups), fr_p(CG$p_lower),
                        fr_p(CG$p_higher), fr_p(CG$p_two_sided))),
  note = "999 permutations des identifiants de groupe à l’intérieur de chaque bloc d’aquifère et de saison.")

# -- rho par groupe ------------------------------------------------------------------
RG <- lire("complementarity_pergroup_rho.csv")
if (!is.null(RG)) {
  RG <- RG[order(RG$rho), ]
  ajouter("rho_groupes",
    paste0("Coefficient de corrélation de rang de Spearman moyen intragroupe pour chacun des ", nrow(RG), " consortiums."),
    data.frame(Groupe = RG$pair_id, `Aquifère` = RG$aquifer, Saison = saison_fr(RG$season),
               Genres = gsub(" / ", ", ", RG$genera), `Génomes` = RG$n_genomes,
               `ρ` = fr_num(RG$rho, 3),
               `Par rapport au modèle nul` = ifelse(grepl("^lower", RG$vs_null), "Inférieur", "Supérieur"),
               check.names = FALSE),
    ital = "Genres",
    note = "Inférieur : membres moins semblables qu’un assemblage aléatoire ; supérieur : plus semblables.")
}

# -- Top 30 des voies ------------------------------------------------------------------
PW <- lire("complementarity_per_pathway.csv")
if (!is.null(PW)) {
  s <- PW[PW$p_adj_BH < 0.05, ]
  s <- head(s[order(-s$SD_vs_null), ], 30)
  ajouter("top30",
    "Trente voies métaboliques présentant l’excès de variation intragroupe le plus marqué chez les génomes de consortium.",
    data.frame(Voie = trimws(s$Pathway), Groupes = s$n_groups, `Écart-type observé` = fr_num(s$obs_mean_SD, 3),
               `Écart-type attendu` = fr_num(s$null_mean_SD, 3), `Excès` = fr_num(s$SD_vs_null, 3),
               p = fr_p(s$p_value), `p ajustée` = fr_p(s$p_adj_BH), check.names = FALSE),
    note = paste0("999 permutations ; p ajustée selon Benjamini et Hochberg sur les ", nrow(PW),
                  " voies testées. Excès : écart-type observé moins écart-type attendu."))
}

# -- Controles au niveau des paires --------------------------------------------------
SC <- lire("ch2_specificite_compensation.csv")
AM <- lire("ch2_amplitude_par_paire.csv")
if (!is.null(SC) && !is.null(AM)) {
  Q <- merge(SC, AM[, c("pair_id", "genome_a", "genome_b", "amplitude")], by = c("pair_id", "genome_a", "genome_b"))
  Q <- Q[Q$taille_groupe == 2, ]
  Q <- Q[order(Q$pair_id), ]
  ajouter("controles_paires",
    paste0("Contrôles au niveau des paires de partenaires des ", nrow(Q), " consortiums de deux membres. Amplitude de compensation, rang taxonomique de divergence, écart mesuré sur les voies significatives et sur l’ensemble des voies, et rapport de spécificité."),
    data.frame(Groupe = Q$pair_id, `Genre A` = Q$genre_a, `Genre B` = Q$genre_b,
               Divergence = sub("^(.)", "\\U\\1", fr_txt(Q$rang_divergence), perl = TRUE),
               Pseudomonas = oui_non(Q$avec_pseudomonas), Amplitude = fr_num(Q$amplitude, 3),
               `Écart (voies significatives)` = fr_num(Q$ecart_sig, 3),
               `Écart (toutes les voies)` = fr_num(Q$ecart_toutes, 3),
               Rapport = fr_num(Q$rapport, 3), check.names = FALSE),
    ital = c("Genre A", "Genre B"),
    note = "Pseudomonas : paire comprenant un Pseudomonas. Rapport : écart sur les voies significatives divisé par l’écart sur l’ensemble des voies.")
}

# -- Inversions ----------------------------------------------------------------------
IV <- lire("ch2_inversion_synthese.csv")
if (!is.null(IV)) ajouter("inversions",
  "Répartition des branches de biosynthèse et de dégradation d’un même acide aminé entre partenaires, selon la présence de Pseudomonas dans la paire.",
  data.frame(`Couple de voies` = IV$couple,
             `Inversions avec Pseudomonas` = paste0(IV$inv_avec_Pseudomonas, " sur ", IV$n_avec),
             `Inversions sans Pseudomonas` = paste0(IV$inv_sans_Pseudomonas, " sur ", IV$n_sans),
             p = fr_p(IV$p_Fisher), check.names = FALSE),
  note = "Test exact de Fisher. Une égalité entre partenaires est classée sans inversion.")

# -- Statistiques des cultures --------------------------------------------------------
COND <- c("Bacillus_surnPseudomonas" = "Bacillus (surnageant de Pseudomonas)",
          "Pseudomonas_surnBacillus" = "Pseudomonas (surnageant de Bacillus)",
          "toutes conditions" = "Toutes les conditions")
cond_fr <- function(x) ifelse(x %in% names(COND), COND[x], x)
CS <- lire("ch3_annexe_statistiques.csv")
if (!is.null(CS)) ajouter("stats_cultures",
  "Sorties statistiques complètes des expériences de mise en culture.",
  data.frame(`Expérience` = ifelse(CS$Experience == "directe", "Directe", "Indirecte"),
             `Paramètre` = CS$Parametre,
             Type = c("Valeurs par réplicat" = "Réplicats", "Kruskal-Wallis" = "Kruskal-Wallis",
                      "Permutation, deux à deux" = "Permutation")[CS$Type],
             `Condition 1` = cond_fr(CS$Condition_1), `Condition 2` = ifelse(CS$Condition_2 == "", "-", cond_fr(CS$Condition_2)),
             Valeurs = ifelse(CS$Valeurs == "", "-", fr_dec(CS$Valeurs)),
             Statistique = fr_num(CS$Statistique, 3), p = fr_p(CS$p),
             `Séparation` = ifelse(CS$Separation == "", "-", CS$Separation), check.names = FALSE),
  ital = c("Condition 1", "Condition 2"),
  note = "Pour chaque expérience, chaque paramètre de croissance et chaque condition : valeurs individuelles des trois réplicats biologiques, statistique et valeur de p du test de Kruskal-Wallis, et valeur de p de chaque comparaison deux à deux obtenue par test de permutation (Permutation). Une séparation complète indique que les valeurs des deux conditions comparées ne se chevauchent pas ; pour trois réplicats par condition, une telle séparation correspond à la plus petite valeur de p atteignable, soit 0,1.")

# -- Coculture attendue ---------------------------------------------------------------
CA <- lire("rev_coculture_attendu_sans_interaction.csv")
if (!is.null(CA)) {
  PAR <- c(AUC = "Aire sous la courbe", DO_max = "Densité optique maximale", latence = "Temps de latence (h)")
  dd <- ifelse(CA$parametre == "latence", 1, ifelse(CA$parametre == "DO_max", 4, 3))
  ajouter("coculture_attendue",
    "Paramètres de croissance de la coculture directe comparés à l’attendu d’un mélange sans interaction de P. fluorescens et de B. wiedmannii.",
    data.frame(`Paramètre` = PAR[CA$parametre], `Observé` = mapply(fr_num, CA$observe, dd),
               Attendu = mapply(fr_num, CA$attendu, dd),
               `Intervalle attendu` = paste0(mapply(fr_num, CA$attendu_min, dd), " à ", mapply(fr_num, CA$attendu_max, dd)),
               `p (Welch)` = fr_p(CA$p_Welch), check.names = FALSE),
    note = "Attendu : moyenne, à chaque temps, des densités optiques d’un réplicat de chaque monoculture, pondérées de moitié ; neuf combinaisons de réplicats. Le test de Welch compare l’aire sous la courbe observée aux trois combinaisons appariées.")
}


# ==============================================================================
#  DOCUMENT WORD
# ==============================================================================

cat("Ecriture du document Word\n")

fp_leg  <- fp_text(font.family = POLICE, font.size = 10)
fp_legb <- update(fp_leg, bold = TRUE)
fp_legi <- update(fp_leg, italic = TRUE)

seq_lettre <- function(l, premier = FALSE) {
  structure(list(l = l, premier = premier, pr = fp_legb), class = c("seq_lettre", "run"))
}
registerS3method("to_wml", "seq_lettre", function(x, add_ns = FALSE, ...) {
  pr <- officer:::rpr_wml(x$pr)
  r  <- function(inner) paste0("<w:r>", pr, inner, "</w:r>")
  paste0(r("<w:fldChar w:fldCharType=\"begin\"/>"),
         r(sprintf("<w:instrText xml:space=\"preserve\"> SEQ Tableau \\* ALPHABETIC%s </w:instrText>",
                   if (x$premier) " \\r 1" else "")),
         r("<w:fldChar w:fldCharType=\"separate\"/>"), r(paste0("<w:t>", x$l, "</w:t>")),
         r("<w:fldChar w:fldCharType=\"end\"/>"))
}, envir = asNamespace("officer"))

MOTIF_ITAL <- paste0("(", paste(ITALIQUE[grepl("\\\\.", ITALIQUE)], collapse = "|"), "|(",
                     paste(setdiff(ITALIQUE, ITALIQUE[grepl("\\\\.", ITALIQUE)]), collapse = "|"),
                     ")( (?!(de|du|des|d|et|en|la|le|les|par|dans|sp|seulement|seuls|seul|contre|avec|sans|ou)\\b)[a-z]{3,}(?=$|[\\s,;)]))?)")

morceaux <- function(txt, fp, fpi) {
  pos <- gregexpr(MOTIF_ITAL, txt, perl = TRUE)[[1]]
  if (pos[1] == -1) return(list(ftext(txt, fp)))
  out <- list(); d <- 1
  for (i in seq_along(pos)) {
    if (pos[i] > d) out[[length(out) + 1]] <- ftext(substr(txt, d, pos[i] - 1), fp)
    f <- pos[i] + attr(pos, "match.length")[i] - 1
    out[[length(out) + 1]] <- ftext(substr(txt, pos[i], f), fpi)
    d <- f + 1
  }
  if (d <= nchar(txt)) out[[length(out) + 1]] <- ftext(substr(txt, d, nchar(txt)), fp)
  out
}

ital_cellules <- function(ft, df, cols) {
  fp  <- fp_text(font.family = POLICE, font.size = TAILLE)
  fpi <- update(fp, italic = TRUE)
  for (j in intersect(cols, names(df))) {
    v <- as.character(df[[j]])
    for (i in seq_along(v)) {
      ch <- lapply(morceaux(v[i], fp, fpi), function(z) as_chunk(z$value, props = z$pr))
      ft <- compose(ft, i = i, j = j, part = "body", value = do.call(as_paragraph, ch))
    }
  }
  ft
}

faire_ft <- function(t) {
  df <- t$df
  ft <- flextable(df)
  if (!is.null(t$entete2)) {
    ft <- set_header_labels(ft, values = setNames(as.list(t$entete2$bas), names(df)))
    ft <- add_header_row(ft, values = t$entete2$haut, top = TRUE)
    ft <- merge_h(ft, part = "header")
    ft <- merge_v(ft, part = "header")
  }
  texte <- names(df)[sapply(df, is.character)]
  ft <- ital_cellules(ft, df, unique(c(t$ital, texte)))
  ft <- font(ft, fontname = POLICE, part = "all")
  ft <- fontsize(ft, size = TAILLE, part = "all")
  ft <- bold(ft, part = "header")
  ft <- border_remove(ft)
  ft <- hline_top(ft, border = fp_border(width = 1), part = "header")
  ft <- hline_bottom(ft, border = fp_border(width = 0.75), part = "header")
  ft <- hline_bottom(ft, border = fp_border(width = 1), part = "body")
  ft <- align(ft, align = "center", part = "header")
  ft <- align(ft, align = "left", j = 1, part = "all")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, padding.left = 3,
                padding.right = 3, part = "all")
  ft <- autofit(ft)
  if (!is.null(t$entete2)) ft <- hline(ft, i = 1, j = 2:(ncol(df) - 1), border = fp_border(width = 0.5), part = "header")
  w <- pmax(dim_pretty(ft, part = "body")$widths, 0.45)
  if (sum(w) > LARGEUR) {
    cible <- LARGEUR / ncol(df)
    petit <- w <= cible
    w[!petit] <- w[!petit] * (LARGEUR - sum(w[petit])) / sum(w[!petit])
  }
  mots <- function(v) max(nchar(unlist(strsplit(as.character(v), "[ /]+"))), 1, na.rm = TRUE)
  wmin <- 0.065 * sapply(seq_along(df), function(j) max(mots(names(df)[j]), mots(df[[j]]),
                                                       if (!is.null(t$entete2)) mots(t$entete2$bas[j]) else 1)) + 0.1
  w <- pmax(w, wmin)
  if (sum(w) > LARGEUR) {
    marge <- w - wmin
    w <- wmin + marge * max(0, LARGEUR - sum(wmin)) / sum(marge)
  }
  ft <- width(ft, width = w)
  set_table_properties(ft, layout = "fixed", align = "center")
}

doc <- read_docx()
doc <- docx_set_paragraph_style(doc, style_id = "Lgende", style_name = "caption",
                                fp_p = fp_par(padding.top = 12, padding.bottom = 4, keep_with_next = TRUE),
                                fp_t = fp_leg)
doc <- body_add_fpar(doc, fpar(ftext("ANNEXE B", update(fp_legb, font.size = 12)),
                                fp_p = fp_par(text.align = "center")))
doc <- body_add_fpar(doc, fpar(ftext("TABLEAUX SUPPLÉMENTAIRES", update(fp_legb, font.size = 12)),
                                fp_p = fp_par(text.align = "center", padding.bottom = 12)))

presents <- ORDRE[ORDRE %in% names(TAB)]
if (length(presents) < length(ORDRE)) message("  [MANQUANTS] ", paste(setdiff(ORDRE, presents), collapse = ", "))
for (k in seq_along(presents)) {
  cle <- presents[k]; t <- TAB[[cle]]; l <- LETTERS[k]
  leg <- do.call(fpar, c(list(ftext("Tableau ", fp_legb), seq_lettre(l, k == 1), ftext(" ", fp_leg)),
                         morceaux(t$titre, fp_leg, fp_legi),
                         list(fp_p = fp_par(keep_with_next = TRUE))))
  doc <- body_add_fpar(doc, leg, style = "caption")
  doc <- body_add_flextable(doc, faire_ft(t), keepnext = FALSE)
  if (!is.null(t$note)) doc <- body_add_fpar(doc, do.call(fpar, c(morceaux(t$note,
                            fp_text(font.family = POLICE, font.size = TAILLE),
                            fp_text(font.family = POLICE, font.size = TAILLE, italic = TRUE)),
                            list(fp_p = fp_par(padding.top = 3, padding.bottom = 6)))))
  cat(sprintf("  Tableau %s  %-20s %4d lignes\n", l, cle, nrow(t$df)))
}

print(doc, target = SORTIE)
cat("\nAnnexe B ->", SORTIE, "\n")
