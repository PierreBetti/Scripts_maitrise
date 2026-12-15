library(readxl)
library(dplyr)
library(pheatmap)

# 1. Read your KO count Excel file
ko_counts <- read_excel("Matrice_KO.xlsx")
ko_counts <- as.data.frame(ko_counts)

# Set KO IDs as row names and remove KO ID column
rownames(ko_counts) <- ko_counts[[1]]
ko_counts <- ko_counts[ , -1]

# Replace NAs with 0 if any
ko_counts[is.na(ko_counts)] <- 0

# 2. Read your KO -> Pathway mapping CSV
mapping <- read.csv("KO_to_Pathway_Function.csv", stringsAsFactors = FALSE)

# Clean KO IDs (make sure formatting matches)
mapping$KO_ID <- toupper(trimws(mapping$KO_ID))
rownames(ko_counts) <- toupper(trimws(rownames(ko_counts)))

# 3. Merge the KO counts with the mapping by KO_ID
merged <- merge(mapping, ko_counts, by.x = "KO_ID", by.y = "row.names")

# 4. Aggregate counts by pathway (sum across KOs for each pathway)
agg_pathways <- merged %>%
  group_by(Pathway_Name) %>%
  summarise(across(where(is.numeric), sum))

# 5. Prepare data frame for heatmap
agg_df <- as.data.frame(agg_pathways)
rownames(agg_df) <- agg_df$Pathway_Name
agg_df <- agg_df[ , -1]

# Optional: Keep top 30 variable pathways for clearer heatmap
var_pathways <- apply(agg_df, 1, var)
top_pathways <- agg_df[order(var_pathways, decreasing = TRUE)[1:30], ]

# 5b. Create annotation from column names (assuming format Sample_Site_Season_StrainNumber)
samples <- colnames(top_pathways)  # get sample names from your matrix
sample_info <- do.call(rbind, strsplit(samples, "_"))  # split on "_"
colnames(sample_info) <- c("Strain", "Site", "Season", "StrainNumber")

annotation_col <- data.frame(
  Site = sample_info[, "Site"],
  Season = sample_info[, "Season"]
)
rownames(annotation_col) <- samples



# Split column names and extract Site and Season (ignore strain number)
sample_info <- do.call(rbind, strsplit(samples, "_"))
annotation_col <- data.frame(
  Site = sample_info[, 2],
  Season = sample_info[, 3]
)
rownames(annotation_col) <- samples

# 6. Plot heatmap
pheatmap(top_pathways,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways",
         cellwidth = 20,
         cellheight = 12,
         annotation_col = annotation_col)



### GROUPING BY SITE ###


# Assume top_pathways is your matrix
samples <- colnames(top_pathways)

# Split sample names (Sample_Site_Season_Replicate)
split_samples <- strsplit(samples, "_")
split_samples <- lapply(split_samples, function(x) { length(x) <- 4; x })  # pad to 4 parts
sample_info <- do.call(rbind, split_samples)
colnames(sample_info) <- c("Sample", "Site", "Season", "Replicate")

# Create annotation (only Site for now)
annotation_col <- data.frame(Site = sample_info[, "Site"])
rownames(annotation_col) <- samples

# Order columns by Site
ordered_cols <- order(annotation_col$Site)
top_pathways_site <- top_pathways[, ordered_cols]
annotation_col_site <- annotation_col[ordered_cols, , drop = FALSE]

# Define custom colors for each Site
site_colors <- c(
  "Rigaud" = "darkorange",
  "SaintLazare" = "darkmagenta"
)

# Wrap in a list for annotation_colors argument
annotation_colors <- list(
  Site = site_colors
)

# Plot heatmap grouped by Site
pheatmap(top_pathways_site,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways (grouped by Site)",
         cellwidth = 20,
         cellheight = 12,
         cluster_cols = FALSE,          # disable clustering so order is preserved
         annotation_col = annotation_col_site,
         annotation_colors = annotation_colors)


  
  ### GROUPING BY SEASON ###
  
# Annotation only for Season
  annotation_col <- data.frame(Season = sample_info[, "Season"])
rownames(annotation_col) <- samples

# Order columns by Season
ordered_cols <- order(annotation_col$Season)
top_pathways_season <- top_pathways[, ordered_cols]
annotation_col_season <- annotation_col[ordered_cols, , drop = FALSE]

# Define custom colors for each Season
season_colors <- c(
  "ete" = "gold",
  "hiver" = "steelblue3"
)

# Wrap in a list for annotation_colors argument
annotation_colors <- list(
  Season = season_colors
)
# Plot heatmap grouped by Season
pheatmap(top_pathways_season,
         angle_col = 90,
         scale = "row",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Heatmap of top 30 variable pathways (grouped by Season)",
         cellwidth = 20,
         cellheight = 12,
         cluster_cols = FALSE,
         annotation_col = annotation_col_season,
         annotation_colors = annotation_colors)

  
  