# ==============================================================================
#  PDF_to_PNG_loop.R
# ==============================================================================

if (!requireNamespace("pdftools", quietly = TRUE)) install.packages("pdftools")
library(pdftools)

# -- Settings ------------------------------------------------------------------
DPI        <- 300
PNG_FOLDER <- "PNG"

# -- Target directories --------------------------------------------------------
DIRS <- c(file.path("03_analyses_memoire", "out", "figures"),
          file.path("out", "figures"))
DIRS <- DIRS[dir.exists(DIRS)][1]
if (is.na(DIRS)) stop("Dossier out/figures introuvable : lancer master.R d'abord.")


convert_dir <- function(source_dir) {
  
  source_dir <- path.expand(source_dir)
  
  if (!dir.exists(source_dir)) {
    message("\n[SKIP] Directory not found: ", source_dir)
    return(invisible(NULL))
  }
  
  pdf_files <- list.files(source_dir, pattern = "\\.pdf$",
                          full.names = TRUE, ignore.case = TRUE)
  
  if (length(pdf_files) == 0) {
    message("\n[SKIP] No PDFs found in: ", source_dir)
    return(invisible(NULL))
  }
  
  out_dir <- file.path(source_dir, PNG_FOLDER)
  dir.create(out_dir, showWarnings = FALSE)
  
  message("\n-- ", source_dir)
  message("   Output -> ", out_dir)
  
  for (pdf_path in pdf_files) {
    stem    <- tools::file_path_sans_ext(basename(pdf_path))
    n_pages <- pdf_info(pdf_path)$pages
    message("   Converting: ", basename(pdf_path), " (", n_pages, " page(s))")
    
    tryCatch({
      for (i in seq_len(n_pages)) {
        img      <- pdf_render_page(pdf_path, page = i, dpi = DPI, numeric = FALSE)
        suffix   <- if (n_pages == 1) ".png" else paste0("_page_", i, ".png")
        out_path <- file.path(out_dir, paste0(stem, suffix))
        png::writePNG(img, target = out_path)
        message("     [OK] ", basename(out_path))
      }
    }, error = function(e) {
      message("     [ERREUR] ", e$message)
    })
  }
}


# -- Run -----------------------------------------------------------------------
message("=== PDF -> PNG conversion ===")
invisible(lapply(DIRS, convert_dir))
message("\nAll done!")
