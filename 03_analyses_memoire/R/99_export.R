# ==============================================================================
#  99_export.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n")
cat(" 99_export : consolidation des resultats\n")
cat("------------------------------------------------------------------\n")

ecrire_effectifs()
ecrire_betadisper()

fichiers <- list.files(DIR_TAB, pattern = "\\.csv$", full.names = TRUE)
fichiers <- fichiers[basename(fichiers) != "resultats_memoire.csv"]

if (length(fichiers) == 0) {
  cat("Aucun CSV dans out/tables. Lancer d'abord les modules d'analyse.\n")
} else {

  nom_feuille <- function(f) {
    n <- tools::file_path_sans_ext(basename(f))
    n <- gsub("[\\\\/\\?\\*\\[\\]:]", "_", n)
    substr(n, 1, 31)
  }

  feuilles <- list()
  noms_vus <- character(0)

  for (f in fichiers) {
    nm <- nom_feuille(f)
    i  <- 2
    while (nm %in% noms_vus) {
      nm <- paste0(substr(nom_feuille(f), 1, 28), "_", i); i <- i + 1
    }
    noms_vus <- c(noms_vus, nm)

    d <- tryCatch(
      utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL)

    if (is.null(d)) {
      cat("  ignore (illisible) :", basename(f), "\n"); next
    }
    if (nrow(d) == 0) {
      cat("  ignore (vide)      :", basename(f), "\n"); next
    }
    feuilles[[nm]] <- d
    cat(sprintf("  %-44s %5d lignes\n", basename(f), nrow(d)))
  }

  # -- Feuille INDEX -----------------------------------------------------------
  index <- data.frame(
    feuille = names(feuilles),
    fichier = basename(fichiers[seq_along(feuilles)]),
    lignes  = vapply(feuilles, nrow, integer(1)),
    colonnes= vapply(feuilles, ncol, integer(1)),
    stringsAsFactors = FALSE
  )
  index$tableau_memoire <- ""

  feuilles <- c(list(INDEX = index), feuilles)

  writexl::write_xlsx(feuilles,
                      path = file.path(DIR_TAB, "resultats_memoire.xlsx"))

  cat("\nEcrit out/tables/resultats_memoire.xlsx :",
      length(feuilles), "feuilles\n")
}


# ==============================================================================
#  RÉCAPITULATIF DES EFFECTIFS
# ==============================================================================

cat("\n-- Effectifs --\n")
print(.EFFECTIFS$tbl, row.names = FALSE)

cat("\n99_export : termine.\n")
