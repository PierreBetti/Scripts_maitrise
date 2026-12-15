# ==============================================================================
#   master.R
# ==============================================================================

# ==============================================================================
#  DÉTECTION AUTOMATIQUE DU DOSSIER DU PROJET
# ==============================================================================

.est_projet <- function(d) {
  !is.null(d) && !is.na(d) && nzchar(d) &&
    file.exists(file.path(d, "R", "00_setup.R"))
}

.trouver_projet <- function() {

  for (i in seq_len(sys.nframe())) {
    of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (!is.null(of) && nzchar(of)) {
      d <- tryCatch(dirname(normalizePath(of)), error = function(e) NULL)
      if (.est_projet(d)) return(d)
    }
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                  error = function(e) NULL)
    if (!is.null(p) && nzchar(p)) {
      d <- tryCatch(dirname(normalizePath(p)), error = function(e) NULL)
      if (.est_projet(d)) return(d)
    }
  }

  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a) > 0) {
    d <- tryCatch(dirname(normalizePath(sub("^--file=", "", a[1]))),
                  error = function(e) NULL)
    if (.est_projet(d)) return(d)
  }

  if (.est_projet(getwd())) return(getwd())
  for (sd in c("03_analyses_memoire", "memoire_pipeline",
               file.path("memoire_pipeline", "memoire_pipeline"))) {
    d <- file.path(getwd(), sd)
    if (.est_projet(d)) return(normalizePath(d))
  }

  NA_character_
}

DIR_PROJET <- .trouver_projet()

if (is.na(DIR_PROJET)) {
  stop("Dossier du projet introuvable.\n",
       "Repertoire de travail actuel : ", getwd(), "\n\n",
       "Verifier que le dossier contient bien master.R ET un sous-dossier R/,\n",
       "puis relancer avec le chemin complet, par exemple :\n",
       '  source("03_analyses_memoire/master.R")\n\n',
       "Si la decompression a cree un dossier dans un dossier\n",
       "(memoire_pipeline/memoire_pipeline/), ouvrir le dossier interieur.")
}

setwd(DIR_PROJET)
cat("Projet  :", DIR_PROJET, "\n")


# ==============================================================================
#  MOTEUR
# ==============================================================================

source(file.path(DIR_PROJET, "R", "00_setup.R"))

.JOURNAL <- new.env(parent = emptyenv())
.JOURNAL$tbl <- data.frame(module = character(), statut = character(),
                           secondes = numeric(), message = character(),
                           stringsAsFactors = FALSE)

lancer <- function(modules, stop_si_erreur = TRUE) {
  for (m in modules) {
    chemin <- file.path(DIR_PROJET, "R", m)
    if (!file.exists(chemin)) {
      cat("\n!! module introuvable :", m, "\n"); next
    }
    cat("\n\n", strrep("=", 76), "\n>>> ", m, "\n", strrep("=", 76), "\n", sep = "")
    t0  <- Sys.time()
    err <- NULL
    tryCatch(
      if (grepl("\\.Rmd$", m))
        rmarkdown::render(chemin, output_dir = DIR_OUT, knit_root_dir = DIR_PROJET,
                          envir = new.env(parent = globalenv()), quiet = TRUE)
      else
        source(chemin, echo = FALSE, local = FALSE, print.eval = TRUE),
      error = function(e) err <<- conditionMessage(e)
    )
    if (length(grDevices::dev.list()) > 0) {
      cat("    [", length(grDevices::dev.list()),
          " peripherique(s) graphique(s) laisse(s) ouvert(s), fermeture]\n", sep = "")
      grDevices::graphics.off()
    }
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

    .JOURNAL$tbl <- rbind(.JOURNAL$tbl, data.frame(
      module   = m,
      statut   = if (is.null(err)) "ok" else "ERREUR",
      secondes = secs,
      message  = if (is.null(err)) "" else err,
      stringsAsFactors = FALSE))

    if (is.null(err)) {
      cat("\n--- ", m, " : ok (", secs, " s)\n", sep = "")
    } else {
      cat("\n!!! ", m, " : ERREUR apres ", secs, " s\n    ", err, "\n", sep = "")
      if (grepl("not found|introuvable", err)) {
        cat("\n    Un objet ou un fichier manque. La cause est en amont :\n")
        cat("    regarder le PREMIER module en erreur, pas celui-ci.\n")
      }
      if (stop_si_erreur) {
        cat("\n    Execution interrompue. Corriger, puis relancer avec :\n")
        cat("      lancer(TOUT[which(TOUT == \"", m, "\"):length(TOUT)])\n", sep = "")
        resume()
        stop("Arret sur erreur dans ", m, call. = FALSE)
      }
    }
  }
  invisible(.JOURNAL$tbl)
}

resume <- function() {
  cat("\n\n", strrep("=", 76), "\n RESUME\n", strrep("=", 76), "\n", sep = "")
  print(.JOURNAL$tbl[, c("module", "statut", "secondes")], row.names = FALSE)
  ko <- .JOURNAL$tbl[.JOURNAL$tbl$statut == "ERREUR", ]
  if (nrow(ko) > 0) {
    cat("\n", nrow(ko), " module(s) en erreur :\n", sep = "")
    for (i in seq_len(nrow(ko))) cat("  ", ko$module[i], " : ", ko$message[i], "\n", sep = "")
  } else {
    cat("\nTous les modules ont abouti.\n")
  }
  cat("Total :", round(sum(.JOURNAL$tbl$secondes) / 60, 1), "minutes\n")
  utils::write.csv(.JOURNAL$tbl,
                   file.path(DIR_LOG, paste0("journal_",
                             format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")),
                   row.names = FALSE)
  invisible(.JOURNAL$tbl)
}


# ==============================================================================
#  MODULES
# ==============================================================================

MODULES_DATA <- c("01_data.R")

MODULES_CH1 <- c(
  "09_ch1_noyau_catabolique.R",
  "09b_ch1_noyau_voies.R",
  "10_ch1_pca.R",
  "11_ch1_permanova.R",
  "12_ch1_heatmaps.R",
  "13_ch1_rarefaction.R",
  "13b_ch1_saison_vs_lot.R",
  "14_ch1_kegg.R",
  "15_ch1_test_source.R",
  "15b_ch1_completude.R",
  "15c_ch1_origine_ecart_source.R",
  "15d_ch1_restreindre_purs.R",
  "16_ch1_habitat.R",
  "17_ch1_simper.R",
  "17b_ch1_simper_facteurs.R",
  "18_ch1_kmeans.R",
  "19_ch1_intraespece.R"
)

MODULES_CH2 <- c(
  "20_ch2_composition.R",
  "21_ch2_heatmap_consortiums.R",
  "22_ch2_complementarite.R",
  "24_ch2_specialisation_genre.R",   
  "25_ch2_distance_partenaires.R",   
  "26_ch2_inversion_voies.R",
  "23_ch2_figures.R"
)

MODULES_CH3 <- c("30_ch3_croissance.R",
                 "31_ch3_courbes.R",
                 "32_ch3_fonctions_genomes.R")

MODULES_ANNEXES <- c("91_figures_ch1.R",
                     "92_annexe_taxonomie.R",
                     "93_annexe_purs_consortium.R",
                     "40_annexe_genomes_ANI.Rmd")

MODULES_REV <- c("41_rev_une_souche_par_genome.R",
                 "42_rev_jaccard.R",
                 "43_rev_sans_genres_singletons.R",
                 "44_rev_habitat_souches_voies.R",
                 "45_rev_coculture_inoculum.R")

MODULES_FIN <- c("99_export.R")

TOUT <- c(MODULES_DATA, MODULES_CH1, MODULES_CH2, MODULES_CH3,
          MODULES_ANNEXES, MODULES_REV, MODULES_FIN)


# ==============================================================================
#  EXÉCUTION
# ==============================================================================
# -- Journal de la console -----------------------------------------------------
.f_console <- file.path(DIR_LOG,
                        paste0("console_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
.con_log <- file(.f_console, open = "wt")
sink(.con_log, split = TRUE)
sink(.con_log, type = "message")
cat("Journal console :", .f_console, "\n")

cat("\n\n", strrep("#", 76), "\n",
    "# PIPELINE - depart ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n",
    "# ", length(TOUT), " modules\n",
    strrep("#", 76), "\n", sep = "")

lancer(TOUT)
resume()

grDevices::graphics.off()
if (!any(.JOURNAL$tbl$statut == "ERREUR")) sauvegarder_session()

cat("\n", strrep("=", 76), "\n", sep = "")
cat(" PIPELINE TERMINE - ", format(Sys.time(), "%H:%M:%S"), "\n", sep = "")
cat(" Figures : ", DIR_FIG, "\n Tableaux : ", DIR_TAB, "\n", sep = "")
cat(strrep("=", 76), "\n")
utils::flush.console()

.fermer_journal <- function() {
  while (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number() > 0) sink()
  if (isTRUE(tryCatch(isOpen(.con_log), error = function(e) FALSE)))
    close(.con_log)
}
.fermer_journal()
cat("\nJournal complet ecrit dans :", .f_console, "\n")

