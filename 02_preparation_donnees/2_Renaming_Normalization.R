# 2_Renaming_Normalization.R

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(readxl)
library(writexl)
library(tibble)

# ==============================================================================
# PATHS
# ==============================================================================
v1_dir         <- file.path("data", "V1_pure_KO_count")
v2_dir         <- file.path("data", "V2_pure_KO_count")
genome_path    <- file.path("data", "GENOME_MATRIX.xlsx")
v1_co_path     <- file.path("data", "V1_co_KOFAMSCAN_OUTPUT_PARSED.tsv")
v2_co_path     <- file.path("data", "V2_co_KOFAMSCAN_OUTPUT_PARSED.tsv")

# ==============================================================================
# GENOME METADATA
# ==============================================================================
genome_meta <- read_excel(genome_path) %>%
  select(KO, Gene, Function, Pathway, Category, Subcategory_I, Subcategory_II) %>%
  distinct(KO, .keep_all = TRUE)

genome_meta$...8 <- NULL
genome_meta$...9 <- NULL

meta_cols <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")

# ==============================================================================
# PART 1 - PURE DATA
# ==============================================================================
clean_sample_name <- function(filename, version) {
  name <- basename(filename)
  name <- sub("\\.assembly.*$", "", name)
  name <- sub("_cleaned.*$",    "", name)
  name <- sub("_KO_counts.*$",  "", name)
  return(paste0(name, "_", version))
}

read_ko_file <- function(filepath, version) {
  first_line <- readLines(filepath, n = 1)
  delim <- if (grepl(";", first_line)) ";" else if (grepl("\t", first_line)) "\t" else ","
  df <- read_delim(filepath, delim = delim, show_col_types = FALSE)
  colnames(df) <- c("ko", "count")
  df$count  <- as.numeric(df$count)
  df$sample <- clean_sample_name(filepath, version)
  return(df)
}

v1_files <- list.files(v1_dir, pattern = "\\.csv$", full.names = TRUE)
v2_files <- list.files(v2_dir, pattern = "\\.csv$", full.names = TRUE)
cat("V1 pure files found:", length(v1_files), "\n")
cat("V2 pure files found:", length(v2_files), "\n")

if (length(c(v1_files, v2_files)) == 0) stop("No CSV files found - check your directory paths.")

all_ko <- bind_rows(
  bind_rows(lapply(v1_files, read_ko_file, version = "V1")),
  bind_rows(lapply(v2_files, read_ko_file, version = "V2"))
)

pure_matrix <- all_ko %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0) %>%
  arrange(ko) %>%
  left_join(genome_meta, by = c("ko" = "KO")) %>%
  relocate(all_of(meta_cols))

cat("Pure matrix:", nrow(pure_matrix), "KOs,",
    ncol(pure_matrix) - length(meta_cols), "samples\n")

# ==============================================================================
# PART 2 - CO DATA
# ==============================================================================

process_kofamscan <- function(filepath, version) {
  read_tsv(filepath, show_col_types = FALSE) %>%
    mutate(sample = paste0(SampleID, "_", version)) %>%
    group_by(KO, sample) %>%
    summarise(count = n_distinct(Node), .groups = "drop")
}

v1_co <- process_kofamscan(v1_co_path, "V1")
v2_co <- process_kofamscan(v2_co_path, "V2")

cat("V1_co unique KO-sample pairs:", nrow(v1_co), "\n")
cat("V2_co unique KO-sample pairs:", nrow(v2_co), "\n")

co_matrix <- bind_rows(v1_co, v2_co) %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0) %>%
  rename(ko = KO) %>%
  arrange(ko) %>%
  left_join(genome_meta, by = c("ko" = "KO")) %>%
  relocate(all_of(meta_cols))

cat("Co matrix:", nrow(co_matrix), "KOs,",
    ncol(co_matrix) - length(meta_cols), "samples\n")

# ==============================================================================
# PART 3 - MERGE PURE + CO
# ==============================================================================
pure_matrix <- pure_matrix %>% distinct(ko, .keep_all = TRUE)
co_matrix   <- co_matrix   %>% distinct(ko, .keep_all = TRUE)

merged <- full_join(
  pure_matrix,
  co_matrix %>% select(-Gene, -Function, -Pathway, -Category, -Subcategory_I, -Subcategory_II),
  by = "ko"
) %>%
  arrange(ko)

sample_cols <- setdiff(names(merged), meta_cols)
merged[sample_cols] <- lapply(merged[sample_cols], function(x) replace(x, is.na(x), 0))

cat("\nFinal merged matrix:", nrow(merged), "KOs x", ncol(merged), "columns\n")
cat("  Metadata columns:", length(meta_cols), "\n")
cat("  Pure samples:    ", length(grep("_V[12]$", sample_cols, value = TRUE)), "\n")
cat("  Co samples:      ", length(grep("\\._V[12]$", sample_cols, value = TRUE)), "\n")

write_xlsx(list(KO_matrix = merged), file.path("data", "KO_matrix_full.xlsx"))
cat("\nSaved to KO_matrix_full.xlsx\n")


#### Normalization ####

# -- Load merged KO matrix -----------------------------------------------------
merged <- read_excel(file.path("data", "KO_matrix_full.xlsx"))

meta_cols   <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
sample_cols <- setdiff(names(merged), meta_cols)

cat("KO matrix loaded:", nrow(merged), "KOs x", length(sample_cols), "samples\n")
cat("% zeros before normalization:",
    round(sum(merged[sample_cols] == 0) / (nrow(merged) * length(sample_cols)) * 100, 1), "%\n")

# -- CLR transformation --------------------------------------------------------

clr_transform <- function(mat) {
  mat <- mat + 1
  apply(mat, 2, function(x) {
    log(x / exp(mean(log(x))))
  })
}

count_mat <- as.matrix(merged[, sample_cols])
clr_mat   <- clr_transform(count_mat)

col_means <- round(colMeans(clr_mat), 10)
cat("CLR sanity check - all column means ~0:", all(abs(col_means) < 1e-8), "\n")

# -- Reassemble normalized matrix ----------------------------------------------
normalized <- merged %>%
  select(all_of(meta_cols)) %>%
  bind_cols(as_tibble(clr_mat))

cat("\nNormalized matrix:", nrow(normalized), "KOs x", ncol(normalized), "columns\n")
cat("CLR value range: [",
    round(min(clr_mat), 3), ",", round(max(clr_mat), 3), "]\n")

# -- Save ----------------------------------------------------------------------
write_xlsx(list(KO_normalized = normalized), file.path("data", "KO_matrix_normalized.xlsx"))
cat("Saved to KO_matrix_normalized.xlsx\n")


#### Taxonomic names ####

# -- Load files ----------------------------------------------------------------
normalized <- read_excel(file.path("data", "KO_matrix_full_CLRnormalized.xlsx"))
tax        <- read_excel(file.path("data", "Taxonomy_full_cleaned_merged.xlsx")) %>%
  select(SampleID, Source, Genus, Species, Aquifer, Season)

meta_cols   <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
sample_cols <- setdiff(names(normalized), meta_cols)

cat("Samples to rename:", length(sample_cols), "\n")

# -- Lookup table --------------------------------------------------------------

normalise_to_tax_id <- function(col_name) {
  version  <- str_extract(col_name, "V[12]$")
  barcode  <- sub("_V[12]$", "", col_name)
  is_co    <- grepl("\\.", barcode)
  
  if (is_co) {
    return(list(tax_id = barcode, source = paste0(version, "_co")))
  } else {
    if (version == "V1") {
      return(list(tax_id = paste0(barcode, ".assembly"),
                  source = "V1_pure"))
    } else {
      tax_id <- sub("barcode(\\d)$", "barcode0\\1", barcode)
      return(list(tax_id = tax_id, source = "V2_pure"))
    }
  }
}

build_new_name <- function(col_name, tax) {
  info    <- normalise_to_tax_id(col_name)
  version <- str_extract(col_name, "V[12]$")
  barcode <- sub("_V[12]$", "", col_name)
  
  match <- tax %>%
    filter(SampleID == info$tax_id, Source == info$source)
  
  if (nrow(match) == 0) {
    warning("No taxonomy match for: ", col_name, " (looked for SampleID=",
            info$tax_id, ", Source=", info$source, ")")
    return(col_name)
  }
  
  row     <- match[1, ]
  genus   <- row$Genus
  aquifer <- gsub(" ", "-", row$Aquifer)
  season  <- row$Season
  
  paste(genus, aquifer, season, barcode, version, sep = "_")
}

new_names <- sapply(sample_cols, build_new_name, tax = tax)

cat("\nSample renaming map (first 10):\n")
print(head(data.frame(original = sample_cols, new = new_names), 10))

unmatched <- sum(new_names == sample_cols)
if (unmatched > 0) {
  cat("\nWarning:", unmatched, "samples could not be matched to taxonomy.\n")
} else {
  cat("\nAll", length(sample_cols), "samples successfully renamed.\n")
}

# -- Rename columns in normalized matrix ---------------------------------------
names(normalized)[names(normalized) %in% sample_cols] <- new_names

# -- Save ----------------------------------------------------------------------
write_xlsx(list(KO_normalized = normalized), file.path("data", "KO_matrix_normalized_renamed.xlsx"))
cat("Saved to KO_matrix_normalized_renamed.xlsx\n")

