# Load libraries
library(readxl)
library(dplyr)
library(pheatmap)

# -------------------------------
# 1️⃣ Read KO counts and metadata
# -------------------------------
ko_counts <- read_excel("Matrice_KO.xlsx")
ko_counts <- as.data.frame(ko_counts)

metadata <- read_excel("metadata.xlsx")
metadata$Barcode_ID <- make.names(metadata$Barcode_ID)               # clean names
metadata$Total_Reads <- as.numeric(gsub("[^0-9]", "", metadata$Total_Reads))
metadata$Completeness <- as.numeric(metadata$Completeness)

# --------------------------------------
# 2️⃣ Clean KO matrix and normalize data
# --------------------------------------
# KO IDs as rownames
rownames(ko_counts) <- toupper(trimws(ko_counts[[1]]))
ko_counts <- ko_counts[, -1]                 # remove KO ID column
ko_counts[is.na(ko_counts)] <- 0

# Ensure column names match metadata
colnames(ko_counts) <- make.names(colnames(ko_counts))
metadata <- metadata[match(colnames(ko_counts), metadata$Barcode_ID), ]

# Normalize: counts / total reads / completeness
norm_frac <- sweep(ko_counts, 2, metadata$Total_Reads, "/")
norm_frac <- sweep(norm_frac, 2, metadata$Completeness, "/")

# CPM --> totals counts sums up to 1 million
col_sums <- colSums(norm_frac, na.rm = TRUE)
cpm_counts <- sweep(norm_frac, 2, col_sums, "/") * 1e6

# log2 for a less chaotic heatmap
log_counts <- log2(cpm_counts + 1)

# row-wise z-score
z_counts <- t(scale(t(cpm_counts)))

# -------------------------------
# 3️⃣ Read KO -> Pathway mapping
# -------------------------------
mapping <- read.csv("KO_to_Pathway_Function.csv", stringsAsFactors = FALSE)
mapping$KO_ID <- toupper(trimws(mapping$KO_ID))
rownames(norm_frac) <- toupper(trimws(rownames(norm_frac)))

# ----------------------------------------
# 4️⃣ Merge normalized counts with mapping
# ----------------------------------------
merged <- merge(mapping, norm_frac, by.x = "KO_ID", by.y = "row.names")

# -------------------------------
# 5️⃣ Aggregate counts by pathway
# -------------------------------
agg_pathways <- merged %>%
  group_by(Pathway_Name) %>%
  summarise(across(where(is.numeric), sum))

agg_df <- as.data.frame(agg_pathways)
rownames(agg_df) <- agg_df$Pathway_Name
agg_df <- agg_df[, -1]   # remove Pathway_Name column

# Optional: top 30 variable pathways
var_pathways <- apply(agg_df, 1, var)
top_pathways <- agg_df[order(var_pathways, decreasing = TRUE)[1:30], ]

# -----------------------------------------------
# 6️⃣ Create annotation from sample names
# -----------------------------------------------
samples <- colnames(top_pathways)  
split_samples <- strsplit(samples, "_")
split_samples <- lapply(split_samples, function(x) { length(x) <- 4; x })  # pad if needed
sample_info <- do.call(rbind, split_samples)
colnames(sample_info) <- c("Strain", "Site", "Season", "Replicate")

annotation_col <- data.frame(
  Site = sample_info[, "Site"],
  Season = sample_info[, "Season"]
)
rownames(annotation_col) <- samples

# -------------------------------
# 7️⃣ Plot heatmap (all top pathways)
# -------------------------------
pheatmap(top_pathways,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways",
         cellwidth = 20,
         cellheight = 12,
         annotation_col = annotation_col)

# -------------------------------
# 8️⃣ Heatmap grouped by Site
# -------------------------------
annotation_site <- data.frame(Site = sample_info[, "Site"])
rownames(annotation_site) <- samples

ordered_cols <- order(annotation_site$Site)
top_pathways_site <- top_pathways[, ordered_cols]
annotation_site <- annotation_site[ordered_cols, , drop = FALSE]

site_colors <- c("Rigaud" = "darkorange", "SaintLazare" = "darkmagenta")
annotation_colors <- list(Site = site_colors)

pheatmap(top_pathways_site,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways (grouped by Site)",
         cellwidth = 20,
         cellheight = 12,
         cluster_cols = FALSE,
         annotation_col = annotation_site,
         annotation_colors = annotation_colors)

# -------------------------------
# 9️⃣ Heatmap grouped by Season
# -------------------------------
annotation_season <- data.frame(Season = sample_info[, "Season"])
rownames(annotation_season) <- samples

ordered_cols <- order(annotation_season$Season)
top_pathways_season <- top_pathways[, ordered_cols]
annotation_season <- annotation_season[ordered_cols, , drop = FALSE]

season_colors <- c("ete" = "gold", "hiver" = "steelblue3")
annotation_colors <- list(Season = season_colors)

pheatmap(top_pathways_season,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways (grouped by Season)",
         cellwidth = 20,
         cellheight = 12,
         cluster_cols = FALSE,
         annotation_col = annotation_season,
         annotation_colors = annotation_colors)


