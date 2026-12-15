##### WORKING ON THE SYNTHOPHY ANALYSIS ######

# libraries #

library(readxl)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(purrr)
library(vegan)
library(pheatmap)
library(tibble)
library(reshape2)
library(RColorBrewer)
library(stringr)
library(grid) 
library(gridExtra)
library(ComplexHeatmap)
library(circlize)
library(tidyverse)

#### 1. cleaning the taxonomy tables outputs -----

# importing data
df1 <- read_excel("V1_taxonomy.xlsx")

names(df1)[11] <- "Strain" 

# Columns to clean: 4 (Domain) to 11 (Species/strain)
cols_to_clean <- 4:11

# Function to clean each column
clean_tax <- function(x) {
  x <- gsub("^[a-z]__", "", x)   # remove lowercase letter + two underscores at the start
  x <- gsub("_[A-Za-z]$", "", x) # remove underscore + single letter at the end
  return(x)
}

# Apply function to selected columns
df1[ , cols_to_clean] <- lapply(df1[ , cols_to_clean], clean_tax)


# Combine Species + Strain into FullSpecies
df1$FullSpecies <- ifelse(df1$Strain == "" | is.na(df1$Strain),
                         df1$Species,
                         paste(df1$Species, df1$Strain, sep = "_"))

head(df1)

##### 2. Kofamscan outputs -----

df1_kofamscan <- read_tsv("V1_KOFAMSCAN_OUTPUT_PARSED.tsv")


ko_summary1 <- df1_kofamscan %>%
  group_by(SampleID, KO, Pathway, Class, Module) %>%
  summarise(Total_Count = sum(Count_annotated_contigs, na.rm = TRUE), .groups = "drop")

##### 3. Merging with taxonomy data -----

df1_merged <- ko_summary1 %>%
  left_join(df1, by = "SampleID")

##### 4. Normalizing KO counts per sample (relative abundance) -----

df1_normalized <- df1_merged %>%
  group_by(SampleID) %>%
  mutate(Total_Sample_Count = sum(Total_Count),
         Relative_Abundance = Total_Count / Total_Sample_Count) %>%
  ungroup()


# Create a barcode-level ID (without the .1/.2) to track co-occurrence
df1_normalized <- df1_normalized %>%
  mutate(Barcode = sub("\\.\\d+$", "", SampleID))  # removes .1, .2, etc.

species_pathway_barcode1 <- df1_normalized %>%
  group_by(Barcode, Genus, Pathway) %>%
  summarise(RelAb = sum(Relative_Abundance, na.rm = TRUE), .groups = "drop")

df1_normalized %>%
  distinct(SampleID, Barcode) %>%
  count(Barcode)

# shit some IDs are not species specific so group by FullSpecies gives empty rows

##### 5. Normalizing CPM -----

# Create KO count matrix: rows = SampleID, columns = KO
ko_counts <- df1_kofamscan %>%
  group_by(SampleID, KO) %>%
  summarise(Total_Count = sum(as.numeric(Count_annotated_contigs),
                              na.rm = TRUE),
            .groups = "drop")

ko_wide <- ko_counts %>%
  pivot_wider(
    names_from = KO,
    values_from = Total_Count,
    values_fill = list(Total_Count = 0)
  )

ko_matrix <- as.data.frame(ko_wide)

rownames(ko_matrix) <- ko_matrix$SampleID
ko_matrix$SampleID <- NULL

ko_matrix <- as.matrix(ko_matrix)

head(rownames(ko_matrix))
dim(ko_matrix)

library_sizes <- rowSums(ko_matrix)

ko_cpm <- sweep(ko_matrix, 1, library_sizes, "/") * 1e6

ko_cpm_log <- log(ko_cpm + 1)

head(rownames(ko_cpm_log))

# addind the genus names for each barcode of the ko_cpm_log count

id_genus <- df1 %>%
  select(SampleID, Genus) %>%
  distinct()

# Extract rownames
sample_ids <- rownames(ko_cpm_log)

# Create temporary dataframe
temp_df <- data.frame(SampleID = sample_ids)

# Join genus
temp_df <- temp_df %>%
  left_join(id_genus, by = "SampleID")

new_names <- paste(temp_df$SampleID, temp_df$Genus, sep = "_")

head(new_names)

# replacing the rownames in ko_cpm_log

rownames(ko_cpm_log) <- new_names

##### 6. Pathways ----

# Get KO → Pathway mapping
ko2pathway <- df1_kofamscan %>%
  select(KO, Pathway) %>%
  distinct()


# Creating a matrix to show pathways relative abundance instead of just raw KOs counts to avoid ambiguity with raw KOs being associated with multiple pathways

pathway_counts <- df1_kofamscan %>%
  group_by(SampleID, Pathway) %>%
  summarise(
    Pathway_Count = sum(as.numeric(Count_annotated_contigs), na.rm = TRUE),
    .groups = "drop"
  )

# pathway_counts: raw counts per barcode per pathway

pathway_matrix_counts <- pathway_counts %>%
  pivot_wider(
    names_from = Pathway,
    values_from = Pathway_Count,
    values_fill = 0
  ) %>%
  column_to_rownames("SampleID") %>%
  as.matrix()

# Transforming it into relative abundance

pathway_rel <- pathway_counts %>%
  group_by(SampleID) %>%
  mutate(
    Total_per_Sample = sum(Pathway_Count),
    Relative_Abundance = Pathway_Count / Total_per_Sample
  ) %>%
  ungroup()

# Wide matrix format

pathway_wide <- pathway_rel %>%
  select(SampleID, Pathway, Relative_Abundance) %>%
  pivot_wider(
    names_from = Pathway,
    values_from = Relative_Abundance,
    values_fill = 0
  )

pathway_matrix <- as.matrix(pathway_wide[,-1])
rownames(pathway_matrix) <- pathway_wide$SampleID

#### playing with transformation of the Pathway counts per barcode

# log transformation (+1 if using raw counts, +1e-6 if using relative abundance)

pathway_matrix_log <- log(pathway_matrix_counts + 1)

# square root transformation

pathway_matrix_sqrt <- sqrt(pathway_matrix_counts)

# z-score transformation

pathway_matrix_scaled <- t(scale(t(pathway_matrix)))

#### renaming the rownames of the matrix

rownames(pathway_matrix) <- new_names
rownames(pathway_matrix_counts) <- new_names
rownames(pathway_matrix_log) <- new_names
rownames(pathway_matrix_scaled) <- new_names
rownames(pathway_matrix_sqrt) <- new_names


######################################

# 6. Heatmap attempt -----

# Compute mean abundance per pathway
top30_pathways <- colMeans(pathway_matrix, na.rm = TRUE) %>%
  sort(decreasing = TRUE) %>%
  head(30) %>%
  names()

# Subset the matrix to top30 pathways
top30_matrix <- pathway_matrix[, top30_pathways]

# Convert to long format for ggplot
top30_long <- melt(top30_matrix)
# melt will create columns: Var1 (SampleID), Var2 (Pathway), value (relative abundance)
colnames(top30_long) <- c("SampleID", "Pathway", "RelAbundance")


# -------------------------------
# Sample info extraction
# -------------------------------
sample_info <- data.frame(
  FullSampleID = rownames(top30_matrix),
  Barcode      = str_extract(rownames(top30_matrix), "barcode\\d+"),
  Genus        = sub(".*_(.*)$", "\\1", rownames(top30_matrix)),
  stringsAsFactors = FALSE
)
sample_info$BarcodeNum <- as.numeric(str_extract(sample_info$Barcode, "\\d+"))

# -------------------------------
# Transpose and reorder
# -------------------------------
top30_matrix_t <- t(top30_matrix)  # rows = pathways, columns = samples
col_order <- sample_info$FullSampleID[order(sample_info$BarcodeNum, sample_info$FullSampleID)]
top30_matrix_t <- top30_matrix_t[, col_order]

# -------------------------------
# Column annotation
# -------------------------------
col_anno <- data.frame(
  Barcode = sample_info$Barcode[match(col_order, sample_info$FullSampleID)]
)
rownames(col_anno) <- col_order  # must match column names

# Assign colors to barcodes
unique_barcodes <- unique(col_anno$Barcode)
barcode_colors <- setNames(
  colorRampPalette(brewer.pal(min(12, length(unique_barcodes)), "Set3"))(length(unique_barcodes)),
  unique_barcodes
)
col_anno_colors <- list(Barcode = barcode_colors)

# Column labels (Genus)
labels_col <- sample_info$Genus[match(col_order, sample_info$FullSampleID)]

# Gaps between barcodes
barcode_nums_ordered <- sample_info$BarcodeNum[match(col_order, sample_info$FullSampleID)]
gaps <- which(diff(barcode_nums_ordered) != 0)

# -------------------------------
# Plot heatmap
# -------------------------------
pheatmap(
  top30_matrix_t,
  cluster_rows = FALSE,          # disable row dendrogram to remove black line
  cluster_cols = FALSE,          # manual order
  treeheight_row = 0,            # remove any residual dendrogram height
  treeheight_col = 0,
  show_rownames = TRUE,
  show_colnames = TRUE,
  labels_col = labels_col,       # Genus labels
  cellwidth = 12,
  cellheight = 10,
  scale = "row",
  color = colorRampPalette(c("darkblue", "white", "darkred"))(100),
  annotation_col = col_anno,
  annotation_colors = col_anno_colors,
  border_color = NA,
  gaps_col = gaps,
  legend_labels = c("Low", "Mid", "High"),   # replaces "matrix_2"
  legend_breaks = c(-2, 0, 2)               # optional: match z-score range
)


#### BARCODE LEGEND UNDER THE COLUMNS IS STILL A MYSTERY ####



################################################################################

# SAME THING WITH V2 BATCH #

################################################################################

#### 1. cleaning the taxonomy tables outputs -----

# importing data
df2 <- read_excel("V2_taxonomy.xlsx")

names(df2)[11] <- "Strain" 

# Columns to clean: 4 (Domain) to 11 (Species/strain)
cols_to_clean <- 4:11

# Function to clean each column
clean_tax <- function(x) {
  x <- gsub("^[a-z]__", "", x)   # remove lowercase letter + two underscores at the start
  x <- gsub("_[A-Za-z]$", "", x) # remove underscore + single letter at the end
  return(x)
}

# Apply function to selected columns
df2[ , cols_to_clean] <- lapply(df2[ , cols_to_clean], clean_tax)


# Combine Species + Strain into FullSpecies
df2$FullSpecies <- ifelse(df2$Strain == "" | is.na(df2$Strain),
                          df2$Species,
                          paste(df2$Species, df2$Strain, sep = "_"))

head(df2)

##### 2. Kofamscan outputs -----

df2_kofamscan <- read_tsv("V2_KOFAMSCAN_OUTPUT_PARSED.tsv")


ko_summary2 <- df2_kofamscan %>%
  group_by(SampleID, KO, Pathway, Class, Module) %>%
  summarise(Total_Count = sum(Count_annotated_contigs, na.rm = TRUE), .groups = "drop")

##### 3. Merging with taxonomy data -----

df2_merged <- ko_summary2 %>%
  left_join(df2, by = "SampleID")

##### 4. Normalizing KO counts per sample (relative abundance) -----

df2_normalized <- df2_merged %>%
  group_by(SampleID) %>%
  mutate(Total_Sample_Count = sum(Total_Count),
         Relative_Abundance = Total_Count / Total_Sample_Count) %>%
  ungroup()


# Create a barcode-level ID (without the .1/.2) to track co-occurrence
df2_normalized <- df2_normalized %>%
  mutate(Barcode = sub("\\.\\d+$", "", SampleID))  # removes .1, .2, etc.

species_pathway_barcode2 <- df2_normalized %>%
  group_by(Barcode, Genus, Pathway) %>%
  summarise(RelAb = sum(Relative_Abundance, na.rm = TRUE), .groups = "drop")

df2_normalized %>%
  distinct(SampleID, Barcode) %>%
  count(Barcode)

# shit some IDs are not species specific so group by FullSpecies gives empty rows

##### 5. Normalizing CPM -----

# Create KO count matrix: rows = SampleID, columns = KO
ko_counts <- df2_kofamscan %>%
  group_by(SampleID, KO) %>%
  summarise(Total_Count = sum(as.numeric(Count_annotated_contigs),
                              na.rm = TRUE),
            .groups = "drop")

ko_wide <- ko_counts %>%
  pivot_wider(
    names_from = KO,
    values_from = Total_Count,
    values_fill = list(Total_Count = 0)
  )

ko_matrix <- as.data.frame(ko_wide)

rownames(ko_matrix) <- ko_matrix$SampleID
ko_matrix$SampleID <- NULL

ko_matrix <- as.matrix(ko_matrix)

head(rownames(ko_matrix))
dim(ko_matrix)

library_sizes <- rowSums(ko_matrix)

ko_cpm <- sweep(ko_matrix, 1, library_sizes, "/") * 1e6

ko_cpm_log <- log(ko_cpm + 1)

head(rownames(ko_cpm_log))

# addind the genus names for each barcode of the ko_cpm_log count

id_genus <- df2 %>%
  select(SampleID, Genus) %>%
  distinct()

# Extract rownames
sample_ids <- rownames(ko_cpm_log)

# Create temporary dataframe
temp_df <- data.frame(SampleID = sample_ids)

# Join genus
temp_df <- temp_df %>%
  left_join(id_genus, by = "SampleID")

new_names <- paste(temp_df$SampleID, temp_df$Genus, sep = "_")

head(new_names)

# replacing the rownames in ko_cpm_log

rownames(ko_cpm_log) <- new_names

##### 6. Pathways ----

# Get KO → Pathway mapping
ko2pathway <- df2_kofamscan %>%
  select(KO, Pathway) %>%
  distinct()


# Creating a matrix to show pathways relative abundance instead of just raw KOs counts to avoid ambiguity with raw KOs being associated with multiple pathways

pathway_counts <- df2_kofamscan %>%
  group_by(SampleID, Pathway) %>%
  summarise(
    Pathway_Count = sum(as.numeric(Count_annotated_contigs), na.rm = TRUE),
    .groups = "drop"
  )

# pathway_counts: raw counts per barcode per pathway

pathway_matrix_counts <- pathway_counts %>%
  pivot_wider(
    names_from = Pathway,
    values_from = Pathway_Count,
    values_fill = 0
  ) %>%
  column_to_rownames("SampleID") %>%
  as.matrix()

# Transforming it into relative abundance

pathway_rel <- pathway_counts %>%
  group_by(SampleID) %>%
  mutate(
    Total_per_Sample = sum(Pathway_Count),
    Relative_Abundance = Pathway_Count / Total_per_Sample
  ) %>%
  ungroup()

# Wide matrix format

pathway_wide <- pathway_rel %>%
  select(SampleID, Pathway, Relative_Abundance) %>%
  pivot_wider(
    names_from = Pathway,
    values_from = Relative_Abundance,
    values_fill = 0
  )

pathway_matrix <- as.matrix(pathway_wide[,-1])
rownames(pathway_matrix) <- pathway_wide$SampleID

#### playing with transformation of the Pathway counts per barcode

# log transformation (+1 if using raw counts, +1e-6 if using relative abundance)

pathway_matrix_log <- log(pathway_matrix_counts + 1)

# square root transformation

pathway_matrix_sqrt <- sqrt(pathway_matrix_counts)

# z-score transformation

pathway_matrix_scaled <- t(scale(t(pathway_matrix)))

#### renaming the rownames of the matrix

rownames(pathway_matrix) <- new_names
rownames(pathway_matrix_counts) <- new_names
rownames(pathway_matrix_log) <- new_names
rownames(pathway_matrix_scaled) <- new_names
rownames(pathway_matrix_sqrt) <- new_names


######################################

# 6. Heatmap attempt -----

# Compute mean abundance per pathway
top30_pathways <- colMeans(pathway_matrix, na.rm = TRUE) %>%
  sort(decreasing = TRUE) %>%
  head(30) %>%
  names()

# Subset the matrix to top30 pathways
top30_matrix <- pathway_matrix[, top30_pathways]

# Convert to long format for ggplot
top30_long <- melt(top30_matrix)
# melt will create columns: Var1 (SampleID), Var2 (Pathway), value (relative abundance)
colnames(top30_long) <- c("SampleID", "Pathway", "RelAbundance")


# -------------------------------
# Sample info extraction
# -------------------------------
sample_info <- data.frame(
  FullSampleID = rownames(top30_matrix),
  Barcode      = str_extract(rownames(top30_matrix), "barcode\\d+"),
  Genus        = sub(".*_(.*)$", "\\1", rownames(top30_matrix)),
  stringsAsFactors = FALSE
)
sample_info$BarcodeNum <- as.numeric(str_extract(sample_info$Barcode, "\\d+"))

# -------------------------------
# Transpose and reorder
# -------------------------------
top30_matrix_t <- t(top30_matrix)  # rows = pathways, columns = samples
col_order <- sample_info$FullSampleID[order(sample_info$BarcodeNum, sample_info$FullSampleID)]
top30_matrix_t <- top30_matrix_t[, col_order]

# -------------------------------
# Column annotation
# -------------------------------
col_anno <- data.frame(
  Barcode = sample_info$Barcode[match(col_order, sample_info$FullSampleID)]
)
rownames(col_anno) <- col_order  # must match column names

# Assign colors to barcodes
unique_barcodes <- unique(col_anno$Barcode)
barcode_colors <- setNames(
  colorRampPalette(brewer.pal(min(12, length(unique_barcodes)), "Set3"))(length(unique_barcodes)),
  unique_barcodes
)
col_anno_colors <- list(Barcode = barcode_colors)

# Column labels (Genus)
labels_col <- sample_info$Genus[match(col_order, sample_info$FullSampleID)]

# Gaps between barcodes
barcode_nums_ordered <- sample_info$BarcodeNum[match(col_order, sample_info$FullSampleID)]
gaps <- which(diff(barcode_nums_ordered) != 0)

# -------------------------------
# Plot heatmap
# -------------------------------
pheatmap(
  top30_matrix_t,
  cluster_rows = FALSE,          # disable row dendrogram to remove black line
  cluster_cols = FALSE,          # manual order
  treeheight_row = 0,            # remove any residual dendrogram height
  treeheight_col = 0,
  show_rownames = TRUE,
  show_colnames = TRUE,
  labels_col = labels_col,       # Genus labels
  cellwidth = 12,
  cellheight = 10,
  scale = "row",
  color = colorRampPalette(c("darkblue", "white", "darkred"))(100),
  annotation_col = col_anno,
  annotation_colors = col_anno_colors,
  border_color = NA,
  gaps_col = gaps,
  legend_labels = c("Low", "Mid", "High"),   # replaces "matrix_2"
  legend_breaks = c(-2, 0, 2)               # optional: match z-score range
)

#####################
############################
# 1. Libraries
############################

library(readxl)
library(dplyr)
library(compositions)
library(ggplot2)
library(ggforce)
library(tidyverse)   # for data manipulation
library(FactoMineR)  # for PCA
library(ggrepel)

# Read your Excel matrix
ko_matrix <- read_excel("Matrice_KO.xlsx")

# Subset only Pseudomonas samples
pseudo_cols <- grep("^Pseudomonas_", colnames(ko_matrix), value = TRUE)
ko_pseudo <- ko_matrix[, pseudo_cols]

# Log-transform counts
ko_pseudo_log <- log2(ko_pseudo + 1)

# Run PCA (samples as rows)
pca_res <- PCA(t(ko_pseudo_log), scale.unit = TRUE, graph = FALSE)

# Extract PCA coordinates
pca_coords <- as.data.frame(pca_res$ind$coord)
pca_coords$Sample <- rownames(pca_coords)

# Extract metadata and clean labels
pca_coords <- pca_coords %>%
  mutate(
    Genus  = sub("_.*", "", Sample),
    Site   = sub(".*_(SaintLazare|Rigaud)_.*", "\\1", Sample) %>%
      recode("SaintLazare" = "Saint-Lazare"),
    Season = sub(".*_(ete|hiver)_.*", "\\1", Sample) %>%
      recode("ete" = "Summer", "hiver" = "Winter"),
    Rep    = sub(".*_(\\d+)$", "\\1", Sample)
  )

# ggplot2 PCA plot
ggplot(pca_coords, aes(x = Dim.1, y = Dim.2, color = Season, shape = Site)) +
  geom_point(size = 4) +
  geom_text(aes(label = Rep), vjust = -1, size = 3) +  # optional: replicate number labels
  theme_minimal() +
  labs(x = paste0("PC1 (", round(pca_res$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(pca_res$eig[2,2], 1), "%)"),
       title = "PCA of Pseudomonas KO counts")


#################################################################### pathways PCA Pseudomonas PURE

pathway_rel_abundance <- read_csv("Normalized_Pathway_matrix.csv")

# Suppose `pathway_rel_abundance` is your CSV: rows = pathways, cols = samples
pseudo_cols <- grep("^Pseudomonas_", colnames(pathway_rel_abundance), value = TRUE)
data_pseudo <- pathway_rel_abundance[, pseudo_cols]

# Hellinger transform: sqrt of relative abundance
data_hellinger <- sqrt(data_pseudo)

# PCA
pca_res <- PCA(t(data_hellinger), scale.unit = TRUE, graph = FALSE)

# Extract PCA coordinates
pca_coords <- as.data.frame(pca_res$ind$coord)
pca_coords$Sample <- rownames(pca_coords)

# Extract metadata and clean labels
pca_coords <- pca_coords %>%
  mutate(
    Genus  = sub("_.*", "", Sample),
    Site   = sub(".*_(SaintLazare|Rigaud)_.*", "\\1", Sample) %>%
      recode("SaintLazare" = "Saint-Lazare"),
    Season = sub(".*_(ete|hiver)_.*", "\\1", Sample) %>%
      recode("ete" = "Summer", "hiver" = "Winter"),
    Rep    = sub(".*_(\\d+)$", "\\1", Sample)
  )

# ggplot2 PCA plot
ggplot(pca_coords, aes(x = Dim.1, y = Dim.2, color = Season, shape = Site)) +
  geom_jitter(size = 5, width = 2, height = 2) +        # repel points
  geom_text_repel(aes(label = ""), size = 1, max.overlaps = 20) +
  stat_ellipse(aes(group = Season, fill = Season), alpha = 0.1, geom = "polygon", show.legend = FALSE) +
  theme_minimal(base_size = 15) +
  labs(
    x = paste0("PC1 (", round(pca_res$eig[1,2],1), "%)"),
    y = paste0("PC2 (", round(pca_res$eig[2,2],1), "%)")
  ) +
  scale_color_manual(values = c("Summer"="#E69F00","Winter"="#56B4E9")) +
  scale_shape_manual(values = c("Saint-Lazare"=16,"Rigaud"=17)) +
  coord_cartesian(clip = "on")



###### HEATMAP PSEUDOMONAS PURE 

###########

# --- Load CSV ---
pathway_rel_abundance <- read_csv("Normalized_Pathway_matrix.csv")

# --- Subset only Pseudomonas samples ---
pseudo_cols <- grep("^Pseudomonas_", colnames(pathway_rel_abundance), value = TRUE)
data_pseudo <- pathway_rel_abundance %>%
  select(1, all_of(pseudo_cols))  # first column = pathway names

# --- Hellinger transform ---
data_hellinger <- data_pseudo %>%
  mutate(across(-1, sqrt))

# --- Remove pathways with all zeros ---
data_hellinger <- data_hellinger %>%
  filter(rowSums(across(-1), na.rm = TRUE) > 0)

# --- Top 30 pathways ---
top30_df <- data_hellinger %>%
  rowwise() %>%
  mutate(mean_abund = mean(c_across(-1), na.rm = TRUE)) %>%
  ungroup() %>%
  slice_max(order_by = mean_abund, n = 30) %>%
  select(-mean_abund)

# --- Convert to matrix ---
top30_matrix <- as.matrix(top30_df[,-1])
rownames(top30_matrix) <- top30_df[[1]]

# --- Clean sample names for display only (duplicates possible) ---
sample_labels <- colnames(top30_matrix) %>%
  str_replace("_(ete|hiver)_\\d+$", "")  # Pseudomonas_Rigaud_ete_1 -> Pseudomonas_Rigaud

# --- Column metadata ---
sample_info <- data.frame(
  Sample = colnames(top30_matrix),       # keep original column names to avoid duplicates
  Sample_label = sample_labels
) %>%
  mutate(
    Site   = str_extract(Sample, "SaintLazare|Rigaud") %>%
      recode("SaintLazare" = "Saint-Lazare"),
    Season = str_extract(Sample, "ete|hiver") %>%
      recode("ete" = "Summer", "hiver" = "Winter")
  )

#############

# --- Clean sample labels ---
sample_info$Sample_label <- colnames(top30_matrix) %>%
  str_replace("_(ete|hiver)_\\d+$", "")  # remove _1/_2/_ete/_hiver

# --- Hierarchical ordering by Site > Season > similarity ---
sites <- unique(sample_info$Site)
col_order <- c()
gaps <- c()
pos <- 0

for(site in sites){
  site_idx <- which(sample_info$Site == site)
  seasons <- unique(sample_info$Season[site_idx])
  
  for(season in seasons){
    idx <- site_idx[sample_info$Season[site_idx] == season]
    
    if(length(idx) > 1){
      # Cluster within Site × Season
      hc <- hclust(dist(t(top30_matrix[, idx, drop = FALSE])))
      ordered_idx <- idx[hc$order]
    } else {
      ordered_idx <- idx
    }
    
    col_order <- c(col_order, ordered_idx)
    pos <- pos + length(ordered_idx)
  }
  
  # Add gap after this Site (except last site)
  if(site != tail(sites,1)){
    gaps <- c(gaps, pos)
  }
}

# --- Reorder matrix and sample_info ---
top30_matrix <- top30_matrix[, col_order]
sample_info <- sample_info[col_order, ]

# --- Annotation colors ---
ann_colors <- list(
  Season = c(Summer = "#FFDE21", Winter = "#56B4E9"),
  Site   = c("Saint-Lazare" = "#999999", "Rigaud" = "#333333")
)

# --- Plot heatmap ---
pheatmap(
  top30_matrix,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,               # manual ordering already
  annotation_col = sample_info %>% select(Season),
  annotation_colors = ann_colors,
  fontsize_row = 10,
  fontsize_col = 10,
  main = "",
  labels_col = sample_info$Sample_label,
  color = colorRampPalette(c("darkblue", "white", "darkred"))(100),
  gaps_col = gaps
)


