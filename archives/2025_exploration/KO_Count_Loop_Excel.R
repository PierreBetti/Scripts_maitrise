# Charger les librairies nécessaires
library(readxl)
library(dplyr)
library(openxlsx)
library(writexl)

# Définir les dossiers
input_folder <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 2"     # <-- Remplace par ton dossier d'entrée
output_folder <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 2/CSV 2"    # <-- Remplace par ton dossier de sortie

# Lister les fichiers .xlsx dans le dossier d'entrée
excel_files <- list.files(path = input_folder, pattern = "\\.xlsx$", full.names = TRUE)

# Traiter chaque fichier
for (file in excel_files) {
  
  # Obtenir la liste des feuilles
  feuilles <- excel_sheets(file)
  
  # Déterminer la feuille à lire
  if ("Feuil2" %in% feuilles) {
    sheet_to_read <- "Feuil2"
  } else if (length(feuilles) >= 3) {
    sheet_to_read <- feuilles[3]
    message("⚠️ Feuille 'Feuil2' non trouvée, utilisation de la 3ᵉ feuille : ", sheet_to_read)
  } else {
    warning("❌ Moins de 3 feuilles dans le fichier : ", basename(file), " → Fichier ignoré.")
    next
  }
  
  # Lire la feuille sélectionnée
  sheet_data <- read_excel(file, sheet = sheet_to_read, col_names = TRUE)
  
  # Supprimer les deux dernières lignes
  cleaned_data <- head(sheet_data, -2)
  
  # Renommer les colonnes 1 et 2
  colnames(cleaned_data)[1:2] <- c("KO", "Count")
  
  # Nom du fichier de sortie
  output_filename <- paste0(tools::file_path_sans_ext(basename(file)), "_cleaned.csv")
  output_path <- file.path(output_folder, output_filename)
  
  # Exporter en CSV UTF-8
  write.csv(cleaned_data, file = output_path, row.names = FALSE, fileEncoding = "UTF-8")
  
  # Message console
  message("✔ Fichier traité : ", basename(file), " → Exporté en CSV UTF-8.")
}
