library(readr)
library(dplyr)
library(stringr)

# Définir le dossier contenant les fichiers à traiter
dossier_entree <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 1"
dossier_sortie <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 1/CSV"


# --- Fonction pour détecter automatiquement le séparateur ---
detect_delimiter <- function(fichier, n_max = 5) {
  lignes <- read_lines(fichier, n_max = n_max)
  score_tab <- sum(str_count(lignes, "\t"))
  score_pv  <- sum(str_count(lignes, ";"))
  if (score_tab >= score_pv) return("\t") else return(";")
}

# --- Lister les fichiers .txt ---
fichiers <- list.files(path = dossier_entree, pattern = "\\.txt$", full.names = TRUE)

# --- Boucle sur les fichiers ---
for (fichier in fichiers) {
  
  # Détecter le séparateur le plus probable
  delimiteur <- detect_delimiter(fichier)
  
  # Lire le fichier avec le bon séparateur
  df <- read_delim(
    file = fichier,
    delim = delimiteur,
    col_names = TRUE,
    locale = locale(encoding = "UTF-8"),
    na = c("", "NA")
  )
  
  # Vérification : au moins 2 colonnes ?
  if (ncol(df) <= 1) {
    message("Fichier ignoré (pas assez de colonnes) : ", basename(fichier))
    next
  }
  
  # Supprimer la première colonne
  df <- df[, -1]
  
  # Supprimer les lignes complètement vides
  df <- df %>% filter(if_any(everything(), ~ !is.na(.) & . != ""))
  
  # Garder les 3 premières colonnes si possible, et les renommer
  if (ncol(df) >= 3) {
    df <- df[, 1:3]
    colnames(df) <- c("KO", "Pathway", "Function")
  } else {
    message("Fichier ignoré (moins de 3 colonnes utiles) : ", basename(fichier))
    next
  }
  
  # Compter les KO
  result <- df %>%
    count(KO, name = "Count") %>%
    arrange(desc(Count))
  
  # Créer le nom du fichier de sortie
  nom_fichier <- tools::file_path_sans_ext(basename(fichier))
  chemin_sortie <- file.path(dossier_sortie, paste0(nom_fichier, "_KO_counts.csv"))
  
  # Exporter en CSV UTF-8
  write_csv(result, file = chemin_sortie)
  
  # Message console
  message("✔ Fichier traité : ", basename(fichier), 
          " (séparateur : ", ifelse(delimiteur == "\t", "tabulation", "point-virgule"), ")")
}
