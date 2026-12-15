# Dossiers contenant les fichiers CSV
folder_batch1 <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 1/CSV"
folder_batch2 <- "~/OneDrive/UQAM/Maîtrise/données génétiques/Batch 2/CSV 2"

# Lister les fichiers CSV dans chaque dossier
files_batch1 <- list.files(path = folder_batch1, pattern = "\\.csv$", full.names = TRUE)
files_batch2 <- list.files(path = folder_batch2, pattern = "\\.csv$", full.names = TRUE)

# Combiner les listes
all_files <- c(files_batch1, files_batch2)

# Fonction pour lire et renommer
read_rename <- function(file) {
  df <- read.csv(file, header=TRUE, sep=";")
  strain_name <- tools::file_path_sans_ext(basename(file))
  
  if (ncol(df) == 1 && grepl(",", df[1, 1])) {
    # Cas où la seule colonne contient les KO et les counts, séparés par une virgule
    df_split <- do.call(rbind, strsplit(df[[1]], ","))
    df <- data.frame(KO = df_split[,1], Count = as.numeric(df_split[,2]))
  } else if (ncol(df) == 1) {
    # Cas avec une seule colonne, uniquement la liste des KO (Count = 1)
    colnames(df)[1] <- "KO"
    df$Count <- 1
  } else if (ncol(df) == 2) {
    # Cas classique avec 2 colonnes déjà séparées
    colnames(df) <- c("KO", "Count")
  } else {
    stop(paste("❌ Le fichier", basename(file), "n’a pas 1 ou 2 colonnes :", paste(names(df), collapse = ", ")))
  }
  
  # Sécurité : supprimer les lignes vides
  df <- df[!is.na(df$KO) & df$KO != "", ]
  
  # Aggréger si des KO sont présents plusieurs fois
  df <- aggregate(Count ~ KO, data=df, FUN=sum)
  
  # Renommer la colonne Count avec le nom de la souche
  colnames(df)[2] <- strain_name
  
  return(df)
}


# Lire tous les fichiers
{
list_df <- lapply(all_files, read_rename)
list_df <- Filter(Negate(is.null), list_df)

# Fusionner
merged_df <- Reduce(function(x, y) merge(x, y, by="KO", all=TRUE), list_df)

# Remplacer NA par 0
merged_df[is.na(merged_df)] <- 0

# Sauvegarder
write.table(merged_df, file="~/OneDrive/UQAM/Maîtrise/données génétiques/Matrice_KO.txt", sep="\t", row.names=FALSE, quote=FALSE)

cat("✅ Fichier 'Matrice_KO.txt' créé avec succès !\n")
cat("→", nrow(merged_df), "KO uniques ;", ncol(merged_df) - 1, "souches analysées.\n")
}