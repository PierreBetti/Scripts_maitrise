# ==============================================================================
#  92_annexe_taxonomie.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 92_annexe_taxonomie.R\n------------------------------------------------------------------\n")

exiger("92_annexe_taxonomie.R", "01_data.R", c("meta_df"))

champs <- strsplit(meta_df$sample, "_")

tableau_taxo <- data.frame(
  Bin        = sapply(champs, function(x) paste(x[4], x[5], sep = "_")),
  Genre      = meta_df$Genus,
  Aquifere   = meta_df$Aquifer,
  Saison     = meta_df$Season,
  Obtention  = ifelse(meta_df$Source == "co", "Bin de consortium", "Isolat pur"),
  stringsAsFactors = FALSE
)

# -- Jointure du milieu de culture ---------------------------------------------
milieux <- read.csv(file.path(DIR_DATA, "milieux_par_barcode.csv"),
                    fileEncoding = "UTF-8-BOM")

faire_cle <- function(x) {
  num <- as.integer(sub("^.*barcode0*([0-9]+).*$", "\\1", x))
  ver <- sub("^.*_(V[0-9]+)$", "\\1", x)
  sprintf("barcode%02d_%s", num, ver)
}

cle     <- faire_cle(tableau_taxo$Bin)
cle_ref <- faire_cle(milieux$identifiant_pipeline)

tableau_taxo$Milieu <- milieux$milieu[match(cle, cle_ref)]

n_na <- sum(is.na(tableau_taxo$Milieu))
cat("Milieux non apparies :", n_na, "\n")
if (n_na > 0) print(sort(unique(cle[is.na(tableau_taxo$Milieu)])))

# -- Ordre des colonnes et tri -------------------------------------------------
tableau_taxo <- tableau_taxo[, c("Bin", "Genre", "Aquifere", "Saison",
                           "Milieu", "Obtention")]
tableau_taxo <- tableau_taxo[order(tableau_taxo$Obtention,
                             tableau_taxo$Bin), ]

# -- Contrôles -----------------------------------------------------------------
cat("Lignes :", nrow(tableau_taxo), "\n")
cat("Isolats purs :", sum(tableau_taxo$Obtention == "Isolat pur"), "\n")
cat("Bins de consortium :", sum(tableau_taxo$Obtention == "Bin de consortium"), "\n")
print(table(tableau_taxo$Milieu, useNA = "ifany"))

write.csv(tableau_taxo, file.path(DIR_TAB, "ch1_annexe_taxonomie.csv"),
          row.names = FALSE, na = "")
cat("Ecrit :", file.path(DIR_TAB, "ch1_annexe_taxonomie.csv"), "\n")

cat("\n92_annexe_taxonomie : termine.\n")
