if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan")

library(ggplot2)
library(ggrepel)
library(vegan)

# Assuming agg_df is your pathway abundance data frame (pathways x strains)
df_t <- t(agg_df)  # strains as rows

# Calculate Bray-Curtis distance
dist_matrix <- vegdist(df_t, method = "bray")

# Run PCoA
pcoa_res <- cmdscale(dist_matrix, eig = TRUE, k = 2)

# Prepare data frame for ggplot
strain_names <- rownames(df_t)
df_pcoa <- data.frame(
  PCoA1 = pcoa_res$points[, 1],
  PCoA2 = pcoa_res$points[, 2],
  Strain = strain_names,
  Group = ifelse(grepl("_V1$", strain_names), "_V1",
                 ifelse(grepl("_V2$", strain_names), "_V2", "Other"))
)

# Define colors for groups
colors <- c("_V1" = "orange", "_V2" = "purple", "Other" = "grey")

# Plot with ggplot2 + ggrepel
ggplot(df_pcoa, aes(x = PCoA1, y = PCoA2, color = Group)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Strain),
                  size = 3,
                  max.overlaps = 20,
                  box.padding = 0.5,
                  point.padding = 0.5,
                  segment.size = 0.5) +
  scale_color_manual(values = colors) +
  labs(title = "PCoA of Pathway Abundance Across Strains",
       x = paste0("PCoA1 (", round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1), "%)"),
       y = paste0("PCoA2 (", round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1), "%)"),
       color = "Group") +
  theme_minimal() +
  theme(legend.position = "top")

