# 1_Taxonomy_Cleaning.R

library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(stringr)

# -- Load data ----------------------------------------------------------------

Taxonomy_full <- read_excel(file.path("data", "Taxonomy_full_2026.xlsx"))

v1_pure <- read_excel(file.path("data", "Taxonomy_full_2026.xlsx"), sheet = "V1_pure")
v1_co   <- read_excel(file.path("data", "Taxonomy_full_2026.xlsx"), sheet = "V1_co")
v2_pure <- read_excel(file.path("data", "Taxonomy_full_2026.xlsx"), sheet = "V2_pure")
v2_co   <- read_excel(file.path("data", "Taxonomy_full_2026.xlsx"), sheet = "V2_co")

# -- Barcode base --------------------------------------------------------------
extract_base <- function(sample_ids) {
  str_extract(sample_ids, "barcode\\d+(?=\\.)")
}

# -- V1 cleaning --------------------------------------------------------------
co_bases_v1   <- unique(na.omit(extract_base(v1_co$SampleID)))
pure_bases_v1 <- extract_base(v1_pure$SampleID)
v1_pure_clean <- v1_pure[!(pure_bases_v1 %in% co_bases_v1), ]

cat("V1_pure:", nrow(v1_pure), "->", nrow(v1_pure_clean),
    "rows (removed", nrow(v1_pure) - nrow(v1_pure_clean), ")\n")

# -- V2 cleaning --------------------------------------------------------------
co_bases_v2  <- unique(na.omit(extract_base(v2_co$SampleID)))
v2_pure_clean <- v2_pure[!(v2_pure$SampleID %in% co_bases_v2), ]

cat("V2_pure:", nrow(v2_pure), "->", nrow(v2_pure_clean),
    "rows (removed", nrow(v2_pure) - nrow(v2_pure_clean), ")\n")

# --- Taxonomic precision cleaning ----

filter_genus <- function(df, sheet_name) {
  cleaned <- df[df$Genus != "NA", ]
  cat(sheet_name, ":", nrow(df), "->", nrow(cleaned),
      "rows (removed", nrow(df) - nrow(cleaned), "rows with NA Genus)\n")
  return(cleaned)
}

v1_pure_clean <- filter_genus(v1_pure_clean, "V1_pure")
v1_co_clean   <- filter_genus(v1_co,         "V1_co")
v2_pure_clean <- filter_genus(v2_pure_clean, "V2_pure")
v2_co_clean   <- filter_genus(v2_co,         "V2_co")

# --- Name format cleaning ----

merge_species <- function(df) {
  epithet_col <- "...11"
  if (epithet_col %in% names(df)) {
    genus_part   <- sub("_[A-Z]{1,2}$", "", sub("^[a-z]__", "", df$Species))
    epithet_part <- sub("_[A-Z]{1,2}$", "", sub("^[a-z]__", "", df[[epithet_col]]))
    df$Species <- ifelse(
      !is.na(epithet_part) & epithet_part != "NA" & epithet_part != "",
      paste(genus_part, epithet_part),
      genus_part
    )
    df[[epithet_col]] <- NULL
  }
  return(df)
}

v1_pure_clean <- merge_species(v1_pure_clean)
v1_co_clean   <- merge_species(v1_co_clean)
v2_pure_clean <- merge_species(v2_pure_clean)
v2_co_clean   <- merge_species(v2_co_clean)

clean_taxon_name <- function(x) {
  x <- sub("^[a-z]__", "", x)
  x <- sub("_[A-Z]{1,2}$", "", x)
  return(x)
}

taxon_cols <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus")

clean_taxon_cols <- function(df) {
  for (col in taxon_cols) {
    if (col %in% names(df)) df[[col]] <- clean_taxon_name(df[[col]])
  }
  return(df)
}

v1_pure_clean <- clean_taxon_cols(v1_pure_clean)
v1_co_clean   <- clean_taxon_cols(v1_co_clean)
v2_pure_clean <- clean_taxon_cols(v2_pure_clean)
v2_co_clean   <- clean_taxon_cols(v2_co_clean)

cat("Taxonomic names cleaned.\n")

# -- Merge --------------------

v1_pure_clean$Source <- "V1_pure"
v1_co_clean$Source   <- "V1_co"
v2_pure_clean$Source <- "V2_pure"
v2_co_clean$Source   <- "V2_co"

pure_merged <- rbind(v1_pure_clean, v2_pure_clean)
co_merged   <- rbind(v1_co_clean,   v2_co_clean)

cat("Pure merged:", nrow(pure_merged), "rows\n")
cat("Co merged:  ", nrow(co_merged),   "rows\n")

write_xlsx(
  list(Pure = pure_merged, Co = co_merged),
  file.path("data", "Taxonomy_merged.xlsx")
)
cat("Saved to Taxonomy_merged.xlsx\n")

# -- Filter for Pseudomonas only --------------------------------------
all_data       <- rbind(pure_merged, co_merged)
pseudomonas_df <- all_data[all_data$Genus == "Pseudomonas", ]

cat("\nPseudomonas rows found:", nrow(pseudomonas_df), "\n")

write_xlsx(
  list(Pseudomonas = pseudomonas_df),
  file.path("data", "Taxonomy_Pseudomonas.xlsx")
)
cat("Saved to Taxonomy_Pseudomonas.xlsx\n")

