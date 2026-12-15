library(vegan)
library(ggplot2)

# Assuming agg_df exists (rows=pathways, cols=strains)
df_t <- t(agg_df)  # strains as rows

# Calculate Bray-Curtis dissimilarity
dist_matrix <- vegdist(df_t, method = "bray")

# Run NMDS (try k=2 dimensions)
set.seed(42)  # for reproducibility
nmds <- metaMDS(dist_matrix, k = 2, trymax = 100)

# Prepare data frame for plotting
strain_names <- rownames(df_t)
df_nmds <- data.frame(
  NMDS1 = nmds$points[, 1],
  NMDS2 = nmds$points[, 2],
  Strain = strain_names,
  Site = ifelse(grepl("_V1$", strain_names), "Site1",
                ifelse(grepl("_V2$", strain_names), "Site2", "Other"))
)

# Plot NMDS with ggplot2
ggplot(df_nmds, aes(x = NMDS1, y = NMDS2, color = Site)) +
  geom_point(size = 3) +
  labs(title = "NMDS of Pathway Abundance",
       x = "NMDS Dimension 1",
       y = "NMDS Dimension 2",
       color = "Site") +
  theme_minimal()


# NMDS with pathway function 

library(vegan)
library(ggplot2)

# Convert counts > 0 to 1 (presence)
func_df <- agg_df
func_df[func_df > 0] <- 1

# Transpose so strains are rows
df_t <- t(func_df)

# Calculate Jaccard distance (good for presence/absence)
dist_matrix <- vegdist(df_t, method = "jaccard")

# Run NMDS
set.seed(42)
nmds <- metaMDS(dist_matrix, k = 2, trymax = 100)

# Prepare data frame for plotting
strain_names <- rownames(df_t)
df_nmds <- data.frame(
  NMDS1 = nmds$points[, 1],
  NMDS2 = nmds$points[, 2],
  Strain = strain_names,
  Site = ifelse(grepl("_V1$", strain_names), "Site1",
                ifelse(grepl("_V2$", strain_names), "Site2", "Other"))
)

# Plot
ggplot(df_nmds, aes(x = NMDS1, y = NMDS2, color = Site)) +
  geom_point(size = 3) +
  labs(title = "NMDS of Pathway Function (Presence/Absence)",
       x = "NMDS Dimension 1",
       y = "NMDS Dimension 2",
       color = "Site") +
  theme_minimal()

