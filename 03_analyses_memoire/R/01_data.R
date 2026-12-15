# ==============================================================================
#  01_data.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n")
cat(" 01_data : chargement\n")
cat("------------------------------------------------------------------\n")

# -- Fichiers d'entrée ---------------------------------------------------------
FICHIERS_ENTREE <- c(
  matrice_norm  = "KO_matrix_normalized_renamed.xlsx",
  matrice_brute = "KO_matrix_full.xlsx"
)

chemin_donnees <- function(f) file.path(DIR_DATA, f)

exiger_fichiers <- function(fichiers, module) {
  absents <- fichiers[!file.exists(chemin_donnees(fichiers))]
  if (length(absents) == 0) {
    cat("Fichiers requis presents :", paste(fichiers, collapse = ", "), "\n")
    return(invisible(TRUE))
  }
  cat("\nFichiers introuvables dans DIR_DATA :\n")
  cat(paste0("  - ", absents, collapse = "\n"), "\n")
  cat("\nDIR_DATA = ", DIR_DATA, "\n", sep = "")
  if (!dir.exists(DIR_DATA)) {
    cat("Ce dossier n'existe pas. Corriger DIR_DATA en haut de R/00_setup.R.\n")
  } else {
    dispo <- list.files(DIR_DATA, pattern = "\\.xlsx$|\\.csv$")
    cat("\nFichiers .xlsx et .csv presents dans ce dossier :\n")
    if (length(dispo) == 0) cat("  (aucun)\n")
    else cat(paste0("  ", dispo, collapse = "\n"), "\n")
    cat("\nComparer les noms ci-dessus a ceux attendus, et corriger\n")
    cat("FICHIERS_ENTREE dans R/", module, " si un nom differe.\n", sep = "")
  }
  stop("Fichiers manquants pour ", module)
}

exiger_fichiers(FICHIERS_ENTREE, "01_data.R")


# ==============================================================================
#  MATRICE PRINCIPALE
# ==============================================================================

mat <- read_excel(chemin_donnees(FICHIERS_ENTREE[["matrice_norm"]]))

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category",
                     "Subcategory_I", "Subcategory_II")
all_sample_cols <- setdiff(names(mat), meta_cols)
sample_cols     <- all_sample_cols[grepl("^[A-Z]", all_sample_cols)]

note_effectif("colonnes_totales", length(all_sample_cols),
              "colonnes echantillon dans le xlsx")
note_effectif("genomes_retenus", length(sample_cols),
              "genomes avec taxonomie (= n cite dans le memoire)")
note_effectif("genomes_ecartes", length(all_sample_cols) - length(sample_cols),
              "colonnes sans taxonomie, exclues")


# -- Parseur des noms d'échantillon --------------------------------------------
parse_sample_meta <- function(s) {
  parts   <- str_split(s, "_")[[1]]
  barcode <- parts[4]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  data.frame(sample  = s,
             Genus   = parts[1],
             Aquifer = parts[2],
             Season  = parts[3],
             Source  = ifelse(is_co, "co", "pure"),
             stringsAsFactors = FALSE)
}

meta_df           <- bind_rows(lapply(sample_cols, parse_sample_meta))
rownames(meta_df) <- meta_df$sample

# -- Identifiant de consortium -------------------------------------------------
meta_df <- meta_df %>%
  mutate(
    version      = sapply(str_split(sample, "_"), function(x) x[5]),
    barcode_raw  = sapply(str_split(sample, "_"), function(x) x[4]),
    barcode_base = ifelse(Source == "co",
                          gsub("\\.[0-9]+$", "", barcode_raw),
                          barcode_raw),
    pair_id      = paste(barcode_base, version, sep = "_")
  ) %>%
  select(-barcode_raw, -barcode_base, -version)
rownames(meta_df) <- meta_df$sample


# ==============================================================================
#  MATRICES
# ==============================================================================

count_mat           <- t(as.matrix(mat[, sample_cols]))
rownames(count_mat) <- sample_cols
colnames(count_mat) <- mat$ko

meta_ko          <- mat[, meta_cols]
meta_ko$Pathway  <- sub("\\s*-->.*$", "", meta_ko$Pathway)
meta_ko$Pathway  <- sub("\\s*=>.*$",  "", meta_ko$Pathway)
meta_ko$Pathway  <- trimws(meta_ko$Pathway)

cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

LEVELS_MAT <- list(Category = cat_mat, Pathway = path_mat, KO = count_mat)

note_effectif("nb_KO",         ncol(count_mat), "orthologues KEGG")
note_effectif("nb_voies",      ncol(path_mat),  "voies metaboliques")
note_effectif("nb_categories", ncol(cat_mat),   "categories fonctionnelles")


# ==============================================================================
#  MATRICE BRUTE ET PRÉSENCE / ABSENCE
# ==============================================================================

raw_mat_full    <- read_excel(chemin_donnees(FICHIERS_ENTREE[["matrice_brute"]]))
raw_sample_cols <- setdiff(names(raw_mat_full), meta_cols)

get_raw_col <- function(renamed, raw_cols) {
  parts   <- str_split(renamed, "_")[[1]]
  barcode <- parts[4]; version <- parts[5]
  candidate <- if (grepl("\\.assembly", barcode)) {
    paste0(sub("\\.assembly$", "", barcode), "_", version)
  } else {
    paste0(barcode, "_", version)
  }
  if (candidate %in% raw_cols) candidate else NA_character_
}

raw_map     <- sapply(sample_cols, get_raw_col, raw_cols = raw_sample_cols)
matched     <- !is.na(raw_map)
raw_samples <- sample_cols[matched]

raw_mat           <- t(as.matrix(raw_mat_full[, raw_map[matched]]))
rownames(raw_mat) <- raw_samples
colnames(raw_mat) <- raw_mat_full$ko
pa_mat            <- (raw_mat > 0) * 1

note_effectif("genomes_apparies_brut", sum(matched),
              "genomes retrouves dans la matrice brute")
if (any(!matched)) {
  cat("  ATTENTION : ", sum(!matched),
      " genome(s) sans correspondance dans KO_matrix_full.xlsx :\n", sep = "")
  cat(paste0("    ", sample_cols[!matched], collapse = "\n"), "\n")
}


# ==============================================================================
#  PALETTE DE GENRES
# ==============================================================================

genera    <- sort(unique(meta_df$Genus))
PAL_GENUS <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(genera)),
  genera
)

# -- Validation des palettes ---------------------------------------------------
aquifers <- sort(unique(meta_df$Aquifer))
seasons  <- sort(unique(meta_df$Season))

missing_aq  <- setdiff(aquifers, names(PAL_AQUIFER))
missing_sea <- setdiff(seasons,  names(PAL_SEASON))
if (length(missing_aq) > 0)
  warning("PAL_AQUIFER : cles manquantes : ", paste(missing_aq, collapse = ", "),
          " -- completer la section palettes de 00_setup.R")
if (length(missing_sea) > 0)
  warning("PAL_SEASON : cles manquantes : ", paste(missing_sea, collapse = ", "),
          " -- completer la section palettes de 00_setup.R")

cat("Niveaux Aquifer :", paste(aquifers, collapse = ", "), "\n")
cat("Niveaux Season  :", paste(seasons,  collapse = ", "), "\n")


# ==============================================================================
#  EFFECTIFS
# ==============================================================================

cat("\n-- Effectifs de reference --\n")

note_effectif("total_genomes",   nrow(meta_df),                          "texte : 150")
note_effectif("consortium",      sum(meta_df$Source == "co"),            "texte : 108")
note_effectif("isolats_purs",    sum(meta_df$Source == "pure"),          "texte : 42")
note_effectif("nb_consortiums",
              length(unique(meta_df$pair_id[meta_df$Source == "co"])),   "texte : 39")
note_effectif("nb_genres",       length(genera),                         "")

ps <- meta_df$Genus == "Pseudomonas"
note_effectif("pseudomonas_total",      sum(ps),                             "texte : 46")
note_effectif("pseudomonas_purs",       sum(ps & meta_df$Source == "pure"),  "texte : 12")
note_effectif("pseudomonas_consortium", sum(ps & meta_df$Source == "co"),    "texte : 34")

cat("\nSaison x Aquifere :\n");  print(table(meta_df$Season, meta_df$Aquifer))
cat("\nSource x Aquifere :\n");  print(table(meta_df$Source, meta_df$Aquifer))
cat("\nGenres (decroissant) :\n")
print(sort(table(meta_df$Genus), decreasing = TRUE))

tailles <- table(table(meta_df$pair_id[meta_df$Source == "co"]))
cat("\nTaille des consortiums (nb de genomes -> nb de consortiums) :\n")
print(tailles)
note_effectif("taille_consortium_min", min(as.integer(names(tailles))), "texte : 2")
note_effectif("taille_consortium_max", max(as.integer(names(tailles))), "texte : 4")

# -- Tableau taxonomique --------------------------------------------------------
tableau_taxo <- meta_df %>%
  mutate(Type = etiq_source(Source),
         Consortium = ifelse(Source == "co", pair_id, NA_character_),
         Milieu_de_culture = NA_character_) %>%
  select(Genome = sample, Genre = Genus, Aquifere = Aquifer, Saison = Season,
         Type, Consortium, Milieu_de_culture) %>%
  arrange(Genre, Aquifere, Saison)

write.csv(tableau_taxo, "01_tableau_taxonomique_annexe.csv", row.names = FALSE)
cat("\nEcrit 01_tableau_taxonomique_annexe.csv\n")

cat("\n01_data : termine.\n")
