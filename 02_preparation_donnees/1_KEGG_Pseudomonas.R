# 1_KEGG_Pseudomonas.R

library(dplyr)
library(tidyr)
library(stringr)
library(readxl)
library(writexl)

# ==============================================================================
# STEP 1 - GET LIST OF ALL PSEUDOMONAS GENOMES FROM KEGG
# ==============================================================================
cat("Fetching Pseudomonas genome list from KEGG...\n")

kegg_list_url <- "https://rest.kegg.jp/list/organism"
response      <- tryCatch(readLines(kegg_list_url), error = function(e) NULL)
if (is.null(response)) stop("Could not reach KEGG API. Check your internet connection.")

org_df <- do.call(rbind, lapply(strsplit(response, "\t"), function(x) {
  if (length(x) >= 3) data.frame(T_number = x[1], org_code = x[2],
                                 name = x[3], stringsAsFactors = FALSE)
  else NULL
}))

pseudo_df <- org_df %>%
  filter(grepl("Pseudomonas", name, ignore.case = TRUE))

cat("Pseudomonas genomes found:", nrow(pseudo_df), "\n")
print(head(pseudo_df, 10))

# ==============================================================================
# STEP 2 - DOWNLOAD KO PROFILES FOR EACH GENOME
# ==============================================================================
cat("\nDownloading KO profiles (this may take several minutes)...\n")
Sys.sleep(0.5)

ko_list <- list()
failed  <- c()
n       <- nrow(pseudo_df)

for (i in seq_len(n)) {
  org <- pseudo_df$org_code[i]
  url <- paste0("https://rest.kegg.jp/link/ko/", org)
  raw <- tryCatch(readLines(url, warn = FALSE), error = function(e) NULL)
  
  if (is.null(raw) || length(raw) == 0) {
    failed <- c(failed, org)
    next
  }
  
  ko_ids <- sub(".*\t", "", raw)
  ko_ids <- sub("ko:", "", ko_ids)
  ko_ids <- ko_ids[grepl("^K\\d+$", ko_ids)]
  
  if (length(ko_ids) > 0) {
    ko_counts        <- as.data.frame(table(ko_ids))
    names(ko_counts) <- c("ko", "count")
    ko_counts$sample <- paste0(org, "_KEGG")
    ko_list[[org]]   <- ko_counts
  }
  
  if (i %% 10 == 0) cat("  Downloaded", i, "/", n, "genomes\n")
  Sys.sleep(0.3)
}

cat("Download complete:", length(ko_list), "genomes,", length(failed), "failed\n")
if (length(failed) > 0) cat("Failed:", paste(failed, collapse = ", "), "\n")

# ==============================================================================
# STEP 3 - GET METADATA FOR EACH GENOME
# ==============================================================================
cat("\nFetching metadata for each genome...\n")

meta_list <- list()

for (i in seq_along(names(ko_list))) {
  org     <- names(ko_list)[i]
  t_num   <- pseudo_df$T_number[pseudo_df$org_code == org]
  url     <- paste0("https://rest.kegg.jp/get/genome:", t_num)
  raw     <- tryCatch(readLines(url, warn = FALSE), error = function(e) NULL)
  if (is.null(raw)) next
  
  get_field <- function(field) {
    line <- raw[grepl(paste0("^", field), raw)]
    if (length(line) == 0) return(NA)
    trimws(sub(paste0("^", field, "\\s+"), "", line[1]))
  }
  
  meta_list[[org]] <- data.frame(
    sample     = paste0(org, "_KEGG"),
    org_code   = org,
    organism   = pseudo_df$name[pseudo_df$org_code == org],
    definition = get_field("DEFINITION"),
    comment    = get_field("COMMENT"),
    stringsAsFactors = FALSE
  )
  
  if (i %% 20 == 0) cat("  Metadata:", i, "/", length(ko_list), "\n")
  Sys.sleep(0.3)
}

meta_df_kegg <- bind_rows(meta_list)

# ==============================================================================
# STEP 4 - EXTRACT SPECIES, MAP HABITAT, FILTER CLINICAL
# ==============================================================================
clinical_keywords <- "clinical|hospital|patient|blood|lung|infection|wound|human|medical|sputum|urine|burn|nosocomial|pathogen|virulence"

meta_df_kegg <- meta_df_kegg %>%
  mutate(
    Species = str_extract(organism, "^\\S+\\s+\\S+"),
    text    = paste(definition, comment),
    Habitat = case_when(
      grepl(clinical_keywords, text, ignore.case = TRUE)                                              ~ "clinical",
      grepl("soil|rhizosphere|rhizo|plant|root|sediment|compost|agricultural|forest|leaf|phyllosphere",
            text, ignore.case = TRUE)                                                                  ~ "soil/rhizosphere",
      grepl("water|aquatic|lake|river|stream|marine|ocean|sea|groundwater|aquifer|spring|freshwater|subsurface",
            text, ignore.case = TRUE)                                                                  ~ "water/aquifer",
      grepl("air|atmosphere|aerosol|indoor",
            text, ignore.case = TRUE)                                                                  ~ "air",
      TRUE                                                                                             ~ "other/unknown"
    ),
    Source = "KEGG_isolate",
    Season = NA_character_
  ) %>%
  select(-text)

cat("\nHabitat distribution BEFORE filtering:\n")
print(table(meta_df_kegg$Habitat))

# -- Remove irrelevant isolates --------------------------------------------------
meta_df_kegg <- meta_df_kegg %>% filter(Habitat != "clinical")
meta_df_kegg <- meta_df_kegg %>% filter(Habitat != "air")
meta_df_kegg <- meta_df_kegg %>% filter(Habitat != "other/unknown")
ko_list      <- ko_list[names(ko_list) %in% meta_df_kegg$org_code]

cat("\nHabitat distribution AFTER filtering:\n")
print(table(meta_df_kegg$Habitat))
cat("\nTop species:\n")
print(sort(table(meta_df_kegg$Species), decreasing = TRUE)[1:15])

# ==============================================================================
# STEP 5 - BUILD KO COUNT MATRIX
# ==============================================================================
cat("\nBuilding KO count matrix...\n")

kegg_matrix <- bind_rows(ko_list) %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0)

cat("KEGG KO matrix:", nrow(kegg_matrix), "KOs x", ncol(kegg_matrix) - 1, "samples\n")

# ==============================================================================
# STEP 6 - SAVE
# ==============================================================================
write_xlsx(list(KO_matrix = kegg_matrix),  file.path("data", "KEGG_pseudomonas_KO_matrix.xlsx"))
write_xlsx(list(metadata  = meta_df_kegg), file.path("data", "KEGG_pseudomonas_metadata.xlsx"))

cat("\nSaved KEGG_pseudomonas_KO_matrix.xlsx and KEGG_pseudomonas_metadata.xlsx\n")
