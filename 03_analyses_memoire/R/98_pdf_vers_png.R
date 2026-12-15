# ==============================================================================
#  98_pdf_vers_png.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 98_pdf_vers_png.R\n------------------------------------------------------------------\n")

if (!requireNamespace("pdftools", quietly = TRUE) ||
    !requireNamespace("png", quietly = TRUE)) {
  
  cat("Packages manquants. Installer avec :\n")
  cat('  install.packages(c("pdftools", "png"))\n')
  
} else {
  
  library(pdftools); library(png)
  
  if (!exists("DPI_CONVERSION")) DPI_CONVERSION <- 300
  if (!exists("REFAIRE"))        REFAIRE        <- FALSE
  
  dossier_png <- file.path(DIR_FIG, "PNG")
  dir.create(dossier_png, showWarnings = FALSE, recursive = TRUE)
  
  fichiers <- list.files(DIR_FIG, pattern = "\\.pdf$", full.names = TRUE,
                         ignore.case = TRUE)
  
  if (length(fichiers) == 0) {
    
    cat("Aucun PDF dans", DIR_FIG, "\n  Lancer master.R d'abord.\n")
    
  } else {
    
    cat(length(fichiers), "PDF a convertir, resolution visee",
        DPI_CONVERSION, "dpi\n")
    cat("Sortie :", dossier_png, "\n\n")
    
    faits <- 0L; sautes <- 0L; echecs <- 0L
    t0 <- Sys.time()
    
    for (chemin in fichiers) {
      
      souche <- tools::file_path_sans_ext(basename(chemin))
      infos   <- tryCatch(pdf_info(chemin), error = function(e) NULL)
      tailles <- tryCatch(pdf_pagesize(chemin), error = function(e) NULL)
      
      if (is.null(infos)) {
        cat("  x ", basename(chemin), " : PDF illisible\n", sep = "")
        echecs <- echecs + 1L
        next
      }
      
      for (i in seq_len(infos$pages)) {
        
        suffixe <- if (infos$pages == 1) ".png" else paste0("_page_", i, ".png")
        sortie  <- file.path(dossier_png, paste0(souche, suffixe))
        
        if (!REFAIRE && file.exists(sortie) &&
            file.mtime(sortie) > file.mtime(chemin)) {
          sautes <- sautes + 1L
          next
        }
        
        po_l <- po_h <- NA_real_
        if (!is.null(tailles) && nrow(tailles) >= i) {
          po_l <- tailles$width[i]  / 72
          po_h <- tailles$height[i] / 72
        }
        
        res <- DPI_CONVERSION
        if (is.finite(po_l) && is.finite(po_h) && po_l * po_h > 0) {
          res <- max(120, min(DPI_CONVERSION,
                              floor(sqrt(MAX_PX_FIGURE / (po_l * po_h)))))
        }
        
        rendre <- function(r) {
          img <- pdf_render_page(chemin, page = i, dpi = r, numeric = FALSE)
          writePNG(img, target = sortie)
          rm(img); invisible(gc(verbose = FALSE))
          TRUE
        }
        
        ok <- tryCatch(rendre(res), error = function(e) {
          r2 <- max(120, floor(res / 2))
          cat("  ! ", basename(sortie), " : echec a ", res,
              " dpi, nouvel essai a ", r2, " dpi\n", sep = "")
          tryCatch({ res <<- r2; rendre(r2) }, error = function(e2) {
            cat("  x ", basename(sortie), " : ", conditionMessage(e2), "\n", sep = "")
            FALSE })
        })
        
        if (isTRUE(ok)) {
          faits <- faits + 1L
          dims_txt <- if (is.finite(po_l)) sprintf("%5.1f x %4.1f po", po_l, po_h)
          else "     taille inconnue"
          cat(sprintf("  v %-44s %s  %3d dpi\n",
                      basename(sortie), dims_txt, res))
        } else {
          echecs <- echecs + 1L
        }
      }
    }
    
    cat("\n", faits, " converti(s), ", sautes, " deja a jour, ",
        echecs, " en echec  |  ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
        " min\n", sep = "")
    if (sautes > 0)
      cat("Pour tout reconvertir : REFAIRE <- TRUE puis relancer ce module.\n")
  }
}
