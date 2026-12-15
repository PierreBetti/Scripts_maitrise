# ==============================================================================
#   diagnostic.R
# ==============================================================================

cat("\n")
cat(strrep("=", 74), "\n")
cat(" DIAGNOSTIC DU PIPELINE\n")
cat(strrep("=", 74), "\n\n")

.pb <- character(0)
ko  <- function(msg) .pb <<- c(.pb, msg)


# ==============================================================================
#  1. OÙ SOMMES-NOUS
# ==============================================================================

cat("1. ENVIRONNEMENT\n")
cat("   R              : ", R.version.string, "\n", sep = "")
cat("   Repertoire     : ", getwd(), "\n", sep = "")

.dossier <- NA_character_
for (i in seq_len(sys.nframe())) {
  of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
  if (!is.null(of) && nzchar(of)) {
    d <- tryCatch(dirname(normalizePath(of)), error = function(e) NULL)
    if (!is.null(d) && file.exists(file.path(d, "master.R"))) { .dossier <- d; break }
  }
}
if (is.na(.dossier) && file.exists(file.path(getwd(), "master.R"))) {
  .dossier <- getwd()
}
if (is.na(.dossier) && file.exists(file.path(getwd(), "03_analyses_memoire", "master.R"))) {
  .dossier <- file.path(getwd(), "03_analyses_memoire")
}
if (is.na(.dossier) &&
    requireNamespace("rstudioapi", quietly = TRUE) &&
    isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
  p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL)
  if (!is.null(p) && nzchar(p)) {
    d <- dirname(normalizePath(p))
    if (file.exists(file.path(d, "master.R"))) .dossier <- d
  }
}

if (is.na(.dossier)) {
  cat("   Projet         : INTROUVABLE\n\n")
  cat("   diagnostic.R doit se trouver dans le meme dossier que master.R.\n")
  cat("   Verifier que la decompression n'a pas cree un dossier dans un\n")
  cat("   dossier (memoire_pipeline/memoire_pipeline/).\n\n")
  stop("Diagnostic interrompu.", call. = FALSE)
}
cat("   Projet         : ", .dossier, "\n\n", sep = "")


# ==============================================================================
#  2. STRUCTURE DU PROJET
# ==============================================================================

cat("2. STRUCTURE\n")

.dir_r <- file.path(.dossier, "R")
if (!dir.exists(.dir_r)) {
  cat("   R/             : ABSENT\n")
  ko("Le sous-dossier R/ manque a cote de master.R.")
} else {
  .mods <- list.files(.dir_r, pattern = "\\.R$")
  cat("   R/             : ", length(.mods), " modules\n", sep = "")
  if (length(.mods) < 20) {
    ko(paste0("Seulement ", length(.mods), " modules dans R/, il en faut 20. ",
              "Decompression incomplete."))
  }
  for (f in c("00_setup.R", "01_data.R", "99_export.R")) {
    if (!file.exists(file.path(.dir_r, f))) ko(paste0("R/", f, " manque."))
  }
}
cat("\n")


# ==============================================================================
#  3. PACKAGES
# ==============================================================================

cat("3. PACKAGES\n")

.cran <- c("readxl", "dplyr", "tidyr", "stringr", "vegan", "ggplot2",
           "RColorBrewer", "gridExtra", "cowplot", "circlize", "viridis",
           "writexl", "data.table", "patchwork", "scales", "rmarkdown", "knitr")
.bioc <- c("ComplexHeatmap")

.abs_cran <- .cran[!vapply(.cran, requireNamespace, logical(1), quietly = TRUE)]
.abs_bioc <- .bioc[!vapply(.bioc, requireNamespace, logical(1), quietly = TRUE)]

if (length(.abs_cran) == 0 && length(.abs_bioc) == 0) {
  cat("   Les ", length(.cran) + length(.bioc), " packages requis sont installes.\n",
      sep = "")
} else {
  if (length(.abs_cran) > 0) {
    cat("   Manquants (CRAN)        : ", paste(.abs_cran, collapse = ", "), "\n", sep = "")
    cat("     install.packages(c(",
        paste0('"', .abs_cran, '"', collapse = ", "), "))\n", sep = "")
  }
  if (length(.abs_bioc) > 0) {
    cat("   Manquants (Bioconductor) : ", paste(.abs_bioc, collapse = ", "), "\n", sep = "")
    cat('     if (!requireNamespace("BiocManager")) install.packages("BiocManager")\n')
    cat("     BiocManager::install(c(",
        paste0('"', .abs_bioc, '"', collapse = ", "), "))\n", sep = "")
  }
  ko("Packages manquants, voir les commandes d'installation ci-dessus.")
}
cat("\n")


# ==============================================================================
#  4. DOSSIER DES DONNÉES
# ==============================================================================

cat("4. DONNEES\n")

.setup <- file.path(.dir_r, "00_setup.R")
.dd <- NA_character_
if (file.exists(.setup)) {
  .dd <- normalizePath(file.path(.dossier, "..", "data"), mustWork = FALSE)
}

if (is.na(.dd)) {
  ko("DIR_DATA introuvable dans R/00_setup.R.")
} else {
  cat("   DIR_DATA : ", .dd, "\n", sep = "")
  if (!dir.exists(.dd)) {
    cat("   Ce dossier N'EXISTE PAS.\n")
    ko("Le dossier data/ doit se trouver a cote de 03_analyses_memoire/.")
  } else {
    .req <- c("KO_matrix_normalized_renamed.xlsx",
              "KO_matrix_full.xlsx",
              "Taxonomy_Pseudomonas.xlsx",
              "KEGG_pseudomonas_KO_matrix.xlsx",
              "KEGG_pseudomonas_metadata.xlsx",
              "raw_direct.csv",
              "raw_indirect.csv")
    .mod <- c("01_data.R", "01_data.R", "14_ch1_kegg.R", "14_ch1_kegg.R",
              "14_ch1_kegg.R", "30_ch3_croissance.R", "30_ch3_croissance.R")
    .ok <- file.exists(file.path(.dd, .req))

    cat("\n")
    for (i in seq_along(.req)) {
      cat("   ", ifelse(.ok[i], "[ok]     ", "[ABSENT] "),
          sprintf("%-38s", .req[i]), " requis par ", .mod[i], "\n", sep = "")
    }

    if (!all(.ok[1:2])) {
      ko("Les fichiers requis par 01_data.R manquent : rien ne peut demarrer.")
    } else if (!all(.ok)) {
      cat("\n   Les deux fichiers de 01_data.R sont la, le pipeline peut demarrer.\n")
      cat("   Les modules dont un fichier manque seront a relancer plus tard.\n")
    }

    .disp <- list.files(.dd, pattern = "\\.xlsx$|\\.csv$")
    cat("\n   Fichiers .xlsx et .csv presents dans ce dossier (",
        length(.disp), ") :\n", sep = "")
    if (length(.disp) == 0) cat("     (aucun)\n")
    else cat(paste0("     ", .disp, collapse = "\n"), "\n")
  }
}
cat("\n")


# ==============================================================================
#  5. LECTURE DE LA MATRICE PRINCIPALE
# ==============================================================================

cat("5. LECTURE DE LA MATRICE PRINCIPALE\n")

if (length(.pb) > 0) {
  cat("   Saute : corriger d'abord les points ci-dessus.\n")
} else {
  .f <- file.path(.dd, "KO_matrix_normalized_renamed.xlsx")
  .m <- tryCatch(readxl::read_excel(.f), error = function(e) e)

  if (inherits(.m, "error")) {
    cat("   Lecture IMPOSSIBLE : ", conditionMessage(.m), "\n", sep = "")
    ko("Le fichier .xlsx ne s'ouvre pas. Il est peut-etre corrompu, ou en\n  cours de synchronisation OneDrive (icone nuage au lieu de coche verte).")
  } else {
    .mc <- c("ko", "Gene", "Function", "Pathway", "Category",
             "Subcategory_I", "Subcategory_II")
    .abs_col <- .mc[!.mc %in% names(.m)]
    .sc  <- setdiff(names(.m), .mc)
    .sc2 <- .sc[grepl("^[A-Z]", .sc)]

    cat("   Dimensions          : ", nrow(.m), " lignes x ", ncol(.m),
        " colonnes\n", sep = "")
    cat("   Colonnes annotation : ", length(.mc) - length(.abs_col), "/7\n", sep = "")
    if (length(.abs_col) > 0) {
      cat("   MANQUANTES          : ", paste(.abs_col, collapse = ", "), "\n", sep = "")
      ko("Colonnes d'annotation absentes : ce n'est pas le bon fichier.")
    }
    cat("   Colonnes genome     : ", length(.sc), "\n", sep = "")
    cat("   Retenues (majuscule): ", length(.sc2), "   (attendu : 150)\n", sep = "")

    if (length(.sc2) == 0) {
      cat("\n   Aucune colonne ne commence par une majuscule.\n")
      cat("   Premiers noms de colonnes trouves :\n")
      cat(paste0("     ", utils::head(.sc, 8), collapse = "\n"), "\n")
      ko("Format des noms de colonnes inattendu, le parseur ne trouvera rien.")
    } else {
      cat("\n   Exemples de noms retenus :\n")
      cat(paste0("     ", utils::head(.sc2, 3), collapse = "\n"), "\n")
      .np <- lengths(strsplit(.sc2, "_"))
      if (min(.np) < 5) {
        cat("\n   ", sum(.np < 5), " nom(s) avec moins de 5 segments separes par _ :\n",
            sep = "")
        cat(paste0("     ", utils::head(.sc2[.np < 5], 5), collapse = "\n"), "\n")
        ko("Format attendu : Genre_Aquifere_Saison_barcodeX_VX")
      }
      if (length(.sc2) != 150) {
        cat("\n   Note : ", length(.sc2), " genomes, 150 attendus.\n",
            sep = "")
      }
    }
  }
}


# ==============================================================================
#  6. CHARGEMENT DE 00_setup.R ET 01_data.R
# ==============================================================================

cat("\n6. CHARGEMENT DES DEUX PREMIERS MODULES\n")

if (length(.pb) > 0) {
  cat("   Saute : corriger d'abord les points ci-dessus.\n")
} else {
  .wd <- getwd()
  setwd(.dossier)
  DIR_PROJET <- .dossier

  .e1 <- tryCatch({ source("R/00_setup.R"); NULL }, error = function(e) e)
  if (!is.null(.e1)) {
    cat("\n   00_setup.R ECHOUE : ", conditionMessage(.e1), "\n", sep = "")
    ko(paste0("00_setup.R : ", conditionMessage(.e1)))
  } else {
    cat("   00_setup.R : ok\n")
    .e2 <- tryCatch({ source("R/01_data.R"); NULL }, error = function(e) e)
    if (!is.null(.e2)) {
      cat("\n   01_data.R ECHOUE : ", conditionMessage(.e2), "\n", sep = "")
      ko(paste0("01_data.R : ", conditionMessage(.e2)))
    } else {
      cat("   01_data.R : ok, ", nrow(meta_df), " genomes charges\n", sep = "")
    }
  }
  setwd(.wd)
}


# ==============================================================================
#  VERDICT
# ==============================================================================

cat("\n", strrep("=", 74), "\n", sep = "")
if (length(.pb) == 0) {
  cat(" TOUT EST EN PLACE\n")
  cat(strrep("=", 74), "\n\n")
  cat(" Ouvrir master.R et cliquer sur Source.\n")
  cat(" Ou directement :\n")
  cat('   source("', file.path(.dossier, "master.R"), '")\n\n', sep = "")
} else {
  cat(" ", length(.pb), " POINT(S) A CORRIGER\n", sep = "")
  cat(strrep("=", 74), "\n\n")
  for (i in seq_along(.pb)) cat(" ", i, ". ", .pb[i], "\n\n", sep = "")
  cat(" Corriger, relancer diagnostic.R, puis master.R.\n\n")
}
