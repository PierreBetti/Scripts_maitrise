# ===========================================
# BigBoyEcologyV1: Functional Diversity Workflow
# ===========================================

# -------------------------------
##### Load required libraries #####
# -------------------------------
library(dplyr)
library(readxl)
library(vegan)
library(pheatmap)
library(ggplot2)
library(RColorBrewer)

# -------------------------------
##### Read KO counts and metadata #####
# -------------------------------
ko_counts <- read_excel("Matrice_KO.xlsx") |> as.data.frame()
metadata  <- read_excel("metadata.xlsx")

metadata$Barcode_ID  <- make.names(metadata$Barcode_ID)
metadata$Total_Reads <- as.numeric(gsub("[^0-9]", "", metadata$Total_Reads))
metadata$Completeness <- as.numeric(metadata$Completeness)

# -------------------------------
##### Clean KO matrix and normalize #####
# -------------------------------
rownames(ko_counts) <- toupper(trimws(ko_counts[[1]]))
ko_counts <- ko_counts[, -1]
ko_counts[is.na(ko_counts)] <- 0

colnames(ko_counts) <- make.names(colnames(ko_counts))
metadata <- metadata[match(colnames(ko_counts), metadata$Barcode_ID), ]

# Normalize by total reads and completeness
norm_frac <- sweep(ko_counts, 2, metadata$Total_Reads, "/")
norm_frac <- sweep(norm_frac, 2, metadata$Completeness, "/")

# CPM normalization
col_sums   <- colSums(norm_frac, na.rm = TRUE)
cpm_counts <- sweep(norm_frac, 2, col_sums, "/") * 1e6

# -------------------------------
##### Merge with KO -> Pathway mapping #####
# -------------------------------
mapping <- read.csv("KO_to_Pathway_Function.csv", stringsAsFactors = FALSE)
mapping$KO_ID <- toupper(trimws(mapping$KO_ID))
rownames(norm_frac) <- toupper(trimws(rownames(norm_frac)))

merged <- merge(mapping, norm_frac, by.x = "KO_ID", by.y = "row.names")

# Aggregate by pathway
agg_pathways <- merged %>%
  group_by(Pathway_Name) %>%
  summarise(across(where(is.numeric), sum))

agg_df <- as.data.frame(agg_pathways)
rownames(agg_df) <- agg_df$Pathway_Name
agg_df <- agg_df[, -1]

# -------------------------------
##### Select top 30 variable pathways #####
# -------------------------------
var_pathways <- apply(agg_df, 1, var)
top30 <- agg_df[order(var_pathways, decreasing = TRUE)[1:30], ]
data_matrix <- top30
data_matrix_t <- t(data_matrix)  # samples as rows

# -------------------------------
##### Prepare sample metadata #####
# -------------------------------
samples <- rownames(data_matrix_t)
split_samples <- strsplit(samples, "_")
split_samples <- lapply(split_samples, function(x) { length(x) <- 4; x })
sample_info <- as.data.frame(do.call(rbind, split_samples))
colnames(sample_info) <- c("Strain", "Site", "Season", "Replicate")
rownames(sample_info) <- samples

# -------------------------------
##### Alpha diversity #####
# -------------------------------
# Use CPM counts (non-negative) for diversity
shannon <- diversity(data_matrix_t, index = "shannon")
simpson <- diversity(data_matrix_t, index = "simpson")
FRic <- apply(data_matrix_t > 0, 1, sum)

alpha_df <- data.frame(
  Sample  = rownames(data_matrix_t),
  Shannon = shannon,
  Simpson = simpson,
  FRic    = FRic,
  Site    = sample_info$Site,
  Season  = sample_info$Season
)

# Example plot (can do Site or Season)
ggplot(alpha_df, aes(x = Site, y = Shannon, fill = Site)) +
  geom_boxplot() +
  theme_minimal() +
  scale_fill_brewer(palette = "Set2") +
  ggtitle("Shannon diversity by Site")

# -------------------------------
##### Beta diversity & PERMANOVA #####
# -------------------------------
bray_dist <- vegdist(data_matrix_t, method = "bray")
adonis_res <- adonis2(bray_dist ~ Site + Season, data = sample_info)
print(adonis_res)


# -------------------------------
##### Ordinations: PCoA & NMDS #####
# -------------------------------

# ---- PCoA ----
pcoa_res <- cmdscale(bray_dist, eig = TRUE, k = 2)
pcoa_df <- as.data.frame(pcoa_res$points)
colnames(pcoa_df) <- c("PC1", "PC2")
pcoa_df$Sample <- rownames(pcoa_df)
pcoa_df$Site <- sample_info$Site
pcoa_df$Season <- sample_info$Season
pcoa_df$FRic <- alpha_df$FRic  # optional: size reflects FRic

# Compute % variance explained
eig <- pcoa_res$eig
var_exp <- round(100 * eig[1:2] / sum(eig), 1)

# PCoA plot grouped by Site
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Site, size = FRic)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(aes(group = Site), linetype = 2, size = 1, alpha = 0.3) +
  theme_minimal(base_size = 14) +
  scale_color_brewer(palette = "Set2") +
  xlab(paste0("PC1 (", var_exp[1], "%)")) +
  ylab(paste0("PC2 (", var_exp[2], "%)")) +
  ggtitle("PCoA grouped by Site (point size = FRic)")

# PCoA plot grouped by Season
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Season, size = FRic)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(aes(group = Season), linetype = 2, size = 1, alpha = 0.3) +
  theme_minimal(base_size = 14) +
  scale_color_brewer(palette = "Set1") +
  xlab(paste0("PC1 (", var_exp[1], "%)")) +
  ylab(paste0("PC2 (", var_exp[2], "%)")) +
  ggtitle("PCoA grouped by Season (point size = FRic)")


# Ensure sample_info matches only the samples present
sample_info_sub <- sample_info[rownames(data_matrix_t), , drop = FALSE]

# ---- NMDS ----
set.seed(42)
nmds_res <- metaMDS(data_matrix_t, distance = "bray", k = 2, trymax = 100)
nmds_scores <- scores(nmds_res)         # matrix of NMDS coordinates
samples_nmds <- rownames(nmds_scores)
sample_info_nmds <- sample_info[samples_nmds, , drop = FALSE]
nmds_df <- as.data.frame(scores(nmds_scores))
nmds_df$Sample <- samples_nmds

# Subset metadata to match NMDS samples
sample_info_nmds <- sample_info[rownames(data_matrix_t), , drop = FALSE]

# Then add columns to NMDS dataframe
nmds_df$Site   <- sample_info_nmds$Site
nmds_df$Season <- sample_info_nmds$Season
nmds_df$FRic <- alpha_df$FRic

# NMDS plot grouped by Site
ggplot(nmds_df, aes(x = NMDS1, y = NMDS2, color = Site, size = FRic)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(aes(group = Site), linetype = 2, size = 1, alpha = 0.3) +
  theme_minimal(base_size = 14) +
  scale_color_brewer(palette = "Set2") +
  ggtitle("NMDS grouped by Site (point size = FRic)")

# NMDS plot grouped by Season
ggplot(nmds_df, aes(x = NMDS1, y = NMDS2, color = Season, size = FRic)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(aes(group = Season), linetype = 2, size = 1, alpha = 0.3) +
  theme_minimal(base_size = 14) +
  scale_color_brewer(palette = "Set1") +
  ggtitle("NMDS grouped by Season (point size = FRic)")

# -------------------------------
##### Heatmap: top 30 pathways #####
# -------------------------------
pheatmap(data_matrix,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         annotation_col = sample_info[, c("Site", "Season")])

# -------------------------------
##### Core pathways (≥80% of genomes) #####
# -------------------------------
core_pathways <- rownames(data_matrix)[rowSums(data_matrix > 0)/ncol(data_matrix) >= 0.8]
cat("Number of core pathways:", length(core_pathways), "\n")
print(core_pathways)
