# ==============================================================================
#   session.R
# ==============================================================================

DIR_PROJET <- getwd()
if (!file.exists(file.path(DIR_PROJET, "R", "00_setup.R"))) {
  for (d in c(file.path(getwd(), "03_analyses_memoire"),
             file.path(getwd(), "memoire_pipeline"))) {
    if (file.exists(file.path(d, "R", "00_setup.R"))) { DIR_PROJET <- d; break }
  }
}
if (!file.exists(file.path(DIR_PROJET, "R", "00_setup.R")))
  stop("Lancer depuis le dossier contenant master.R.", call. = FALSE)
setwd(DIR_PROJET)

source(file.path(DIR_PROJET, "R", "00_setup.R"))
charger_session()

# -- Moteur --------------------------------------------------------------------
.JOURNAL <- new.env(parent = emptyenv())
.JOURNAL$tbl <- data.frame(module = character(), statut = character(),
                           secondes = numeric(), message = character(),
                           stringsAsFactors = FALSE)

lancer <- function(modules, stop_si_erreur = TRUE) {
  for (m in modules) {
    chemin <- file.path(DIR_PROJET, "R", m)
    if (!file.exists(chemin)) { cat("\n!! introuvable :", m, "\n"); next }
    cat("\n", strrep("=", 74), "\n>>> ", m, "\n", strrep("=", 74), "\n", sep = "")
    t0 <- Sys.time(); err <- NULL
    tryCatch(if (grepl("\\.Rmd$", m))
               rmarkdown::render(chemin, output_dir = DIR_OUT, knit_root_dir = DIR_PROJET,
                                 envir = new.env(parent = globalenv()), quiet = TRUE)
             else
               source(chemin, echo = FALSE, local = FALSE, print.eval = TRUE),
             error = function(e) err <<- conditionMessage(e))
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    if (is.null(err)) cat("\n--- ", m, " : ok (", secs, " s)\n", sep = "")
    else {
      cat("\n!!! ", m, " : ERREUR apres ", secs, " s\n    ", err, "\n", sep = "")
      if (stop_si_erreur) stop("Arret sur erreur dans ", m, call. = FALSE)
    }
  }
}

cat("\n")
cat(strrep("=", 74), "\n")
cat(" SESSION PRETE\n")
cat(strrep("=", 74), "\n")
cat(" Objets principaux :\n")
for (o in c("meta_df", "count_mat", "path_mat", "cat_mat",
            "meta_combined", "combined_clr", "pa_mat")) {
  if (exists(o)) {
    x <- get(o)
    d <- if (is.null(dim(x))) paste(length(x), "elements") else
         paste(nrow(x), "x", ncol(x))
    cat(sprintf("   %-16s %s\n", o, d))
  }
}
cat("\n Lancer un module   : lancer(\"15c_ch1_origine_ecart_source.R\")\n")
cat(" Relancer un groupe : lancer(MODULES_CH1)\n")
cat(" Apres modification d'un module, il suffit de le relancer : les donnees\n")
cat(" sont deja en memoire, aucun rechargement de xlsx n'est necessaire.\n\n")

MODULES_CH1 <- c("09_ch1_noyau_catabolique.R", "09b_ch1_noyau_voies.R",
                 "10_ch1_pca.R", "11_ch1_permanova.R", "12_ch1_heatmaps.R",
                 "13_ch1_rarefaction.R", "13b_ch1_saison_vs_lot.R", "14_ch1_kegg.R",
                 "15_ch1_test_source.R", "15b_ch1_completude.R",
                 "15c_ch1_origine_ecart_source.R",
                 "15d_ch1_restreindre_purs.R", "16_ch1_habitat.R",
                 "17_ch1_simper.R", "17b_ch1_simper_facteurs.R",
                 "18_ch1_kmeans.R", "19_ch1_intraespece.R")
MODULES_CH2 <- c("20_ch2_composition.R", "21_ch2_heatmap_consortiums.R",
                 "22_ch2_complementarite.R", "24_ch2_specialisation_genre.R",
                 "25_ch2_distance_partenaires.R", "26_ch2_inversion_voies.R",
                 "23_ch2_figures.R")
MODULES_CH3 <- c("30_ch3_croissance.R", "31_ch3_courbes.R",
                 "32_ch3_fonctions_genomes.R")
MODULES_ANNEXES <- c("91_figures_ch1.R", "92_annexe_taxonomie.R",
                     "93_annexe_purs_consortium.R", "40_annexe_genomes_ANI.Rmd")
MODULES_REV <- c("41_rev_une_souche_par_genome.R", "42_rev_jaccard.R",
                 "43_rev_sans_genres_singletons.R",
                 "44_rev_habitat_souches_voies.R", "45_rev_coculture_inoculum.R")
