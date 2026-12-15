##### NORMALIZATION #####

library(readxl)
library(dplyr)
library(tidyr)

# --- Import data ---
# --- 1. Load files ---
mat_ko   <- read_excel("Matrice_KO.xlsx")        # KO × samples
meta     <- read_excel("metadata.xlsx")          # sample info
ko_anno  <- read_excel("GENOME_MATRIX.xlsx")     # KO annotation

# --- 2. Reshape KO matrix (wide → long) ---
mat_ko_long <- mat_ko %>%
  rename(KO = 1) %>%   # rename first column as "KO"
  pivot_longer(-KO, names_to = "Sample", values_to = "Count")

# --- 3. Join with metadata (Sample ↔ Barcode_ID) ---
mat_ko_long <- mat_ko_long %>%
  left_join(meta, by = c("Sample" = "Barcode_ID"))

# --- 4. Normalize counts to relative abundance ---
mat_ko_long <- mat_ko_long %>%
  group_by(Sample) %>%
  mutate(RelAbundance = Count / sum(Count, na.rm = TRUE)) %>%
  ungroup()

# --- 5. Add KO → Pathway / Function annotations ---
# Collapse multiple pathway annotations per KO
ko_anno_unique <- ko_anno %>%
  group_by(KO) %>%
  summarise(
    Pathway = paste(unique(Pathway), collapse = "; "),
    Function = paste(unique(Function), collapse = "; "),
    Category = paste(unique(Category), collapse = "; "),
    Subcategory_I = paste(unique(Subcategory_I), collapse = "; "),
    Subcategory_II = paste(unique(Subcategory_II), collapse = "; "),
    .groups = "drop"
  )

# Join safely
mat_ko_long <- mat_ko_long %>%
  left_join(ko_anno_unique, by = "KO")


# --- 6. Export KO-level normalized table ---
write.csv(mat_ko_long, "Normalized_KO_table.csv", row.names = FALSE)

# --- 7. Collapse to Pathway-level ---
pathway_mat <- mat_ko_long %>%
  group_by(Sample, Pathway) %>%
  summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = RelAbundance, values_fill = 0)

# --- 8. Export pathway-level normalized matrix ---
write.csv(pathway_mat, "Normalized_Pathway_matrix.csv", row.names = FALSE)

cat("✅ Normalization complete:\n - Normalized_KO_table.csv (KO level)\n - Normalized_Pathway_matrix.csv (Pathway level)\n")


##### DATA ANALYSIS #####

library(vegan)
library(ggplot2)
library(ggrepel)
library(tibble)
library(dplyr)
library(tidyr)
library(ggpubr)
library(tidyverse)
library(pheatmap)
library(stringr)
library(RColorBrewer)
library(readxl)
library(DESeq2)
library(apeglm)


##### ALPHA DIVERSITY ######

# --- 1. Strain-level functional diversity ---
# Pivot KO matrix to have samples as rows and KOs as columns
ko_matrix <- mat_ko_long %>%
  select(Sample, KO, RelAbundance) %>%
  pivot_wider(names_from = KO, values_from = RelAbundance, values_fill = 0)

# Extract metadata from Sample names (assuming format: Strain_Site_Season_#)
ko_matrix <- ko_matrix %>%
  separate(Sample, into = c("Strain", "Site", "Season", "Number"), sep = "_", remove = FALSE)

# Keep only numeric KO columns
ko_counts <- ko_matrix %>% select(-Strain, -Site, -Season, -Number, -Sample) %>%
  mutate(across(everything(), as.numeric)) %>% select(where(is.numeric))

# --- Strain-level functional richness ---
# Count of non-zero KOs per strain
ko_matrix$Functional_Richness <- rowSums(ko_counts > 0)

# Save strain-level functional richness
write.csv(ko_matrix %>% select(Sample, Strain, Site, Season, Functional_Richness),
          "Strain_Level_Functional_Richness.csv", row.names = FALSE)


# --- 2.a Community-level alpha diversity ---
mat_ko_long <- mat_ko_long %>%
  separate(Sample, into = c("Strain", "Site", "Season", "Number"), sep = "_", remove = FALSE)

# Aggregate relative abundances for each Site × Season

community_summary <- mat_ko_long %>%
  # Extract Site and Season 
  tidyr::separate(Sample, into = c("Strain", "Site", "Season", "Number"), sep = "_", remove = FALSE) %>%
  group_by(Site, Season, KO) %>%
  summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Site, Season) %>%
  summarise(
    Shannon = diversity(RelAbundance, index = "shannon"),
    Simpson = diversity(RelAbundance, index = "simpson"),
    Richness = sum(RelAbundance > 0),
    .groups = "drop"
  )

write.csv(community_summary, "Community_Level_Diversity_Simple.csv", row.names = FALSE)


# Community diversity based on Pathways

community_pathway <- mat_ko_long %>%
  tidyr::separate(Sample, into = c("Strain", "Site", "Season", "Number"), sep = "_", remove = FALSE) %>%
  group_by(Site, Season, Pathway) %>%
  summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Site, Season) %>%
  summarise(
    Shannon = diversity(RelAbundance, index = "shannon"),
    Simpson = diversity(RelAbundance, index = "simpson"),
    Richness = sum(RelAbundance > 0),
    .groups = "drop"
  )

write.csv(community_pathway, "Community_Diversity_Pathway.csv", row.names = FALSE)

# Community diversity based on Function

community_function <- mat_ko_long %>%
  tidyr::separate(Sample, into = c("Strain", "Site", "Season", "Number"), sep = "_", remove = FALSE) %>%
  group_by(Site, Season, Function) %>%
  summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Site, Season) %>%
  summarise(
    Shannon = diversity(RelAbundance, index = "shannon"),
    Simpson = diversity(RelAbundance, index = "simpson"),
    Richness = sum(RelAbundance > 0),
    .groups = "drop"
  )

write.csv(community_function, "Community_Diversity_Function.csv", row.names = FALSE)

# Combining the three CSVs
# Read in your three CSVs
ko_div <- read_csv("Community_Diversity_KO.csv")
pathway_div <- read_csv("Community_Diversity_Pathway.csv")
function_div <- read_csv("Community_Diversity_Function.csv")

# Rename index columns to keep track of levels
ko_div <- ko_div %>%
  rename_with(~ paste0(., "_KO"), c(Shannon, Simpson, Richness))

pathway_div <- pathway_div %>%
  rename_with(~ paste0(., "_Pathway"), c(Shannon, Simpson, Richness))

function_div <- function_div %>%
  rename_with(~ paste0(., "_Function"), c(Shannon, Simpson, Richness))

# Merge all three by Site and Season
combined_div <- ko_div %>%
  select(Site, Season, ends_with("_KO")) %>%
  left_join(pathway_div %>% select(Site, Season, ends_with("_Pathway")), by = c("Site", "Season")) %>%
  left_join(function_div %>% select(Site, Season, ends_with("_Function")), by = c("Site", "Season"))

# Save combined table
write_csv(combined_div, "Community_Diversity_Combined.csv")

# --- 2.b Reshape for plotting ---
plot_data <- combined_div %>%
  pivot_longer(
    cols = -c(Site, Season),
    names_to = c("Index", "Level"),
    names_sep = "_",
    values_to = "Value"
  ) %>%
  mutate(
    Index = recode(Index,
                   "Shannon" = "Shannon",
                   "Simpson" = "Simpson",
                   "Richness" = "Richness"),
    Level = recode(Level,
                   "KO" = "KO",
                   "Pathway" = "Pathway",
                   "Function" = "Function")
  )

# --- 2.c Define custom y positions for significance labels ---
label_positions <- data.frame(
  Index = c("Simpson", "Shannon", "Richness"),
  label.y = c(1, 10, 6000)
)

# --- 2.d Plot ---
p <- ggplot(plot_data, aes(x = Site, y = Value, fill = Season)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.05, dodge.width = 0.8), size = 3) +
  facet_grid(Index ~ Level, scales = "free_y") +
  theme_minimal(base_size = 14) +
  labs(title = "Alpha Diversity by Site, Season, and Functional Level",
       y = "Index value",
       x = "Site") +
  scale_fill_brewer(palette = "Set2") +
  stat_compare_means(
    aes(group = Site),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE
  )

# --- 2.e Adjust labels manually ---
p <- p + geom_text(
  data = label_positions %>%
    crossing(Level = unique(plot_data$Level)),
  aes(x = 1.5, y = label.y, label = ""), inherit.aes = FALSE
)

print(p)

##### BETA DIVERSITY #####

#### Heatmap ####

# --- Load normalized KO table with annotations ---
mat_ko_long <- read.csv("Normalized_KO_table.csv")


### ATTENTION --> Change "Pathway" to "Function" to have different level analysis ###


# -------------------------------
# Clean Pathway names
# -------------------------------
mat_ko_long <- mat_ko_long %>%
  filter(!is.na(Function)) %>%                     # remove NAs
  mutate(Function = str_replace(Function, "=>.*", ""))  # keep text before "=>"

# -------------------------------
# Aggregate by Pathway
# -------------------------------
agg_functions <- mat_ko_long %>%
  group_by(Sample, Function) %>%
  summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = RelAbundance, values_fill = 0)

# -------------------------------
# Select top 30 variable pathways
# -------------------------------
var_functions <- apply(agg_functions[-1], 1, var)
top_functions <- agg_functions[order(var_functions, decreasing = TRUE)[1:30], ]

# -------------------------------
# Convert to numeric matrix
# -------------------------------
top_functions_df <- as.data.frame(top_functions)
rownames(top_functions_df) <- top_functions_df$Function
top_functions_df <- top_functions_df[, -1]            
top_functions_matrix <- as.matrix(top_functions_df)   

# -------------------------------
# Create sample annotation
# -------------------------------
samples <- colnames(top_functions_matrix)
split_samples <- strsplit(samples, "_")
split_samples <- lapply(split_samples, function(x) { length(x) <- 4; x })
sample_info <- do.call(rbind, split_samples)
colnames(sample_info) <- c("Strain", "Site", "Season", "Replicate")
annotation_col <- data.frame(
  Site = sample_info[, "Site"],
  Season = sample_info[, "Season"]
)
rownames(annotation_col) <- samples

# Optional: define colors
annotation_colors <- list(
  Site = c("Rigaud" = "darkorange", "SaintLazare" = "darkmagenta"),
  Season = c("ete" = "gold", "hiver" = "steelblue3")
)

# -------------------------------
#  Heatmap grouped by Season only
# -------------------------------
# Order columns by Season
season_order <- order(annotation_col$Season)
top_functions_season <- top_functions_matrix[, season_order]

# Annotation with only Season
annotation_season <- data.frame(Season = annotation_col$Season[season_order])
rownames(annotation_season) <- colnames(top_functions_season)

# Define colors
season_colors <- list(Season = c("ete" = "gold", "hiver" = "steelblue3"))

pheatmap(
  top_functions_season,
  angle_col = 90,
  scale = "row",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  main = "Heatmap of Top 30 Functions (Grouped by Season)",
  cellwidth = 20,
  cellheight = 12,
  cluster_cols = FALSE,
  annotation_col = annotation_season,
  annotation_colors = season_colors
)

# -------------------------------
# Heatmap grouped by Site only
# -------------------------------
# Order columns by Site
site_order <- order(annotation_col$Site)
top_functions_site <- top_functions_matrix[, site_order]

# Annotation with only Site
annotation_site <- data.frame(Site = annotation_col$Site[site_order])
rownames(annotation_site) <- colnames(top_functions_site)

# Define colors
site_colors <- list(Site = c("Rigaud" = "darkorange", "SaintLazare" = "darkmagenta"))

pheatmap(
  top_functions_site,
  angle_col = 90,
  scale = "row",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  main = "Heatmap of Top 30 Functions (Grouped by Site)",
  cellwidth = 20,
  cellheight = 12,
  cluster_cols = FALSE,
  annotation_col = annotation_site,
  annotation_colors = site_colors
)


#### NMDS ####


# -------------------------------
# 1️⃣ Prepare abundance matrix
# -------------------------------
prepare_matrix <- function(data, level = c("KO", "Pathway", "Function")) {
  level <- match.arg(level)
  
  mat <- data %>%
    group_by(Sample, !!sym(level)) %>%
    summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = !!sym(level), values_from = RelAbundance, values_fill = 0) %>%
    column_to_rownames("Sample") %>%
    mutate(across(everything(), as.numeric))
  
  # Remove rows with all zeros
  mat <- mat[rowSums(mat) > 0, ]
  return(mat)
}

# -------------------------------
# 2️⃣ NMDS plotting function
# -------------------------------
plot_nmds <- function(abundance_matrix, color_by = c("Site", "Season"), title = "NMDS") {
  color_by <- match.arg(color_by)
  
  # Extract Strain, Site, Season, Replicate from rownames
  split_names <- strsplit(rownames(abundance_matrix), "_")
  split_names <- lapply(split_names, function(x) { length(x) <- 4; x })  # pad if needed
  split_names <- do.call(rbind, split_names)
  colnames(split_names) <- c("Strain", "Site", "Season", "Replicate")
  
  # Bray-Curtis distance
  bray_dist <- vegdist(abundance_matrix, method = "bray")
  
  # NMDS
  set.seed(42)
  nmds <- metaMDS(bray_dist, k = 2, trymax = 100)
  
  # Prepare plotting dataframe
  nmds_points <- as.data.frame(nmds$points)
  colnames(nmds_points) <- c("NMDS1", "NMDS2")  # ensure correct names
  nmds_df <- nmds_points %>%
    rownames_to_column("Sample") %>%
    cbind(split_names)
  
  # Plot NMDS
  p <- ggplot(nmds_df, aes_string(x = "NMDS1", y = "NMDS2", color = color_by)) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = Strain), size = 3, max.overlaps = 10) +
    stat_ellipse(aes_string(group = color_by), level = 0.95, linetype = 2) +
    theme_minimal() +
    labs(title = title)
  
  print(p)
  
  # -------------------------------
  # Run PERMANOVA
  # -------------------------------
  cat("\nPERMANOVA Results:\n")
  
  cat("\n1️⃣ Site only:\n")
  print(adonis2(bray_dist ~ Site, data = nmds_df))
  
  cat("\n2️⃣ Season only:\n")
  print(adonis2(bray_dist ~ Season, data = nmds_df))
  
  cat("\n3️⃣ Site + Season:\n")
  print(adonis2(bray_dist ~ Site + Season, data = nmds_df))
}

# -------------------------------
# 3️⃣ Example: NMDS for KOs
# -------------------------------
ko_matrix <- prepare_matrix(mat_ko_long, level = "KO")
plot_nmds(ko_matrix, color_by = "Site", title = "NMDS by Site (KOs)")
plot_nmds(ko_matrix, color_by = "Season", title = "NMDS by Season (KOs)")

# -------------------------------
# 4️⃣ Example: NMDS for Pathways
# -------------------------------
pathway_matrix <- prepare_matrix(mat_ko_long, level = "Pathway")
plot_nmds(pathway_matrix, color_by = "Site", title = "NMDS by Site (Pathways)")
plot_nmds(pathway_matrix, color_by = "Season", title = "NMDS by Season (Pathways)")

# -------------------------------
# 5️⃣ Example: NMDS for Functions
# -------------------------------
function_matrix <- prepare_matrix(mat_ko_long, level = "Function")
plot_nmds(function_matrix, color_by = "Site", title = "NMDS by Site (Functions)")
plot_nmds(function_matrix, color_by = "Season", title = "NMDS by Season (Functions)")


### NMDS PERMANOVA ###

get_permanova <- function(abundance_matrix, level_name = "KO") {
  # Extract metadata from rownames
  split_names <- strsplit(rownames(abundance_matrix), "_")
  split_names <- lapply(split_names, function(x) { length(x) <- 4; x })
  split_names <- do.call(rbind, split_names)
  colnames(split_names) <- c("Strain", "Site", "Season", "Replicate")
  meta_df <- as.data.frame(split_names)
  
  # Bray-Curtis distance
  bray_dist <- vegdist(abundance_matrix, method = "bray")
  
  # Run PERMANOVA
  res_site <- adonis2(bray_dist ~ Site, data = meta_df)
  res_season <- adonis2(bray_dist ~ Season, data = meta_df)
  res_both <- adonis2(bray_dist ~ Site + Season, data = meta_df)
  
  # Convert to tidy table
  df <- data.frame(
    Level = level_name,
    Test = c("Site", "Season", "Site+Season"),
    DF = c(res_site$Df[1], res_season$Df[1], res_both$Df[1]),
    SumOfSqs = c(res_site$SumOfSqs[1], res_season$SumOfSqs[1], res_both$SumOfSqs[1]),
    R2 = c(res_site$R2[1], res_season$R2[1], res_both$R2[1]),
    F = c(res_site$F[1], res_season$F[1], res_both$F[1]),
    p = c(res_site$`Pr(>F)`[1], res_season$`Pr(>F)`[1], res_both$`Pr(>F)`[1])
  )
  
  return(df)
}

# Prepare matrices
ko_matrix <- prepare_matrix(mat_ko_long, level = "KO")
pathway_matrix <- prepare_matrix(mat_ko_long, level = "Pathway")
function_matrix <- prepare_matrix(mat_ko_long, level = "Function")

# Run PERMANOVA for each
perm_ko <- get_permanova(ko_matrix, level_name = "KO")
perm_pathway <- get_permanova(pathway_matrix, level_name = "Pathway")
perm_function <- get_permanova(function_matrix, level_name = "Function")

# Combine all results
all_permanova <- bind_rows(perm_ko, perm_pathway, perm_function)

# Optionally, filter only significant results
all_permanova_sig <- all_permanova %>% filter(p < 0.05)

# Save to CSV
write.csv(all_permanova, "PERMANOVA_AllLevels.csv", row.names = FALSE)
write.csv(all_permanova_sig, "PERMANOVA_Significant.csv", row.names = FALSE)


#### PCOA ####

run_pcoa <- function(abundance_matrix, level_name = "KO") {
  # --- Build metadata from rownames ---
  split_names <- strsplit(rownames(abundance_matrix), "_")
  split_names <- lapply(split_names, function(x) { length(x) <- 4; x }) # pad to 4 fields
  split_names <- do.call(rbind, split_names)
  colnames(split_names) <- c("Strain", "Site", "Season", "Replicate")
  
  sample_info <- as.data.frame(split_names, stringsAsFactors = FALSE)
  sample_info$Sample <- rownames(abundance_matrix)
  
  # --- Bray-Curtis distance ---
  bray_dist <- vegdist(abundance_matrix, method = "bray")
  
  # --- Run PCoA ---
  pcoa_res <- cmdscale(bray_dist, eig = TRUE, k = 2)
  
  # --- Format dataframe ---
  pcoa_df <- as.data.frame(pcoa_res$points)
  colnames(pcoa_df) <- c("PC1", "PC2")
  pcoa_df$Sample <- rownames(pcoa_df)
  
  # Merge metadata
  pcoa_df <- dplyr::left_join(pcoa_df, sample_info, by = "Sample")
  
  # Short label (Strain_Replicate)
  split_names2 <- str_split(pcoa_df$Sample, "_", simplify = TRUE)
  if (ncol(split_names2) >= 4) {
    pcoa_df$Sample_short <- paste0(split_names2[,1], "_", split_names2[,4])
  } else {
    pcoa_df$Sample_short <- split_names2[,1]
  }
  
  # --- Variance explained ---
  eig <- pcoa_res$eig
  var_PC1 <- round(100 * eig[1] / sum(eig), 1)
  var_PC2 <- round(100 * eig[2] / sum(eig), 1)
  
  # Store attributes
  attr(pcoa_df, "var_PC1") <- var_PC1
  attr(pcoa_df, "var_PC2") <- var_PC2
  attr(pcoa_df, "level")   <- level_name
  
  return(pcoa_df)
}

plot_pcoa_clean <- function(pcoa_df, group_var, label_var="Sample_short", palette="Set2", point_size=3, title=NULL) {
  var_PC1 <- attr(pcoa_df, "var_PC1")
  var_PC2 <- attr(pcoa_df, "var_PC2")
  
  ggplot(pcoa_df, aes(x = PC1, y = PC2, color = .data[[group_var]])) +
    geom_text_repel(aes(label = .data[[label_var]]),
                    size = 3,
                    max.overlaps = Inf,
                    box.padding = 0.5,
                    point.padding = 0.5,
                    segment.color = 'grey50',
                    segment.size = 0.3,
                    show.legend = FALSE) +
    geom_point(size = point_size, alpha = 0.8) +
    stat_ellipse(aes(group = .data[[group_var]]), linetype = 2, size = 1, alpha = 0.5, show.legend = FALSE) +
    scale_color_brewer(palette = palette) +
    xlab(paste0("PC1 (", var_PC1, "%)")) +
    ylab(paste0("PC2 (", var_PC2, "%)")) +
    ggtitle(title) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom") +
    coord_cartesian(expand = TRUE)
}

# Build matrices
ko_matrix       <- prepare_matrix(mat_ko_long, level = "KO")
pathway_matrix  <- prepare_matrix(mat_ko_long, level = "Pathway")
function_matrix <- prepare_matrix(mat_ko_long, level = "Function")

# Run PCoAs (no sample_info_full needed anymore!)
pcoa_ko       <- run_pcoa(ko_matrix, "KO")
pcoa_pathway  <- run_pcoa(pathway_matrix, "Pathway")
pcoa_function <- run_pcoa(function_matrix, "Function")

# Plot examples
plot_pcoa_clean(pcoa_ko, group_var = "Site",   title="KO-level PCoA by Site")
plot_pcoa_clean(pcoa_ko, group_var = "Season", title="KO-level PCoA by Season")

plot_pcoa_clean(pcoa_pathway, group_var = "Site",   title="Pathway-level PCoA by Site")
plot_pcoa_clean(pcoa_pathway, group_var = "Season",   title="Pathway-level PCoA by Season")

plot_pcoa_clean(pcoa_function, group_var = "Site", title="Function-level PCoA by Site")
plot_pcoa_clean(pcoa_function, group_var = "Season", title="Function-level PCoA by Season")



##### STRAIN-SPECIFIC ANALYSIS #####
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggplot2)
library(ggrepel)
library(vegan)
library(RColorBrewer)
library(stringr)
library(gridExtra)
library(grid)

# -------------------------------
# Helper functions
# -------------------------------
prepare_top30 <- function(mat, strain_name, level=c("Pathway","Function")) {
  level <- match.arg(level)
  mat_strain <- mat %>% filter(Strain == strain_name)
  
  if(level == "Pathway") {
    mat_strain <- mat_strain %>% mutate(Pathway = str_replace(Pathway, "=>.*", "") )
  }
  
  agg <- mat_strain %>%
    group_by(Sample, !!sym(level)) %>%
    summarise(RelAbundance = sum(RelAbundance, na.rm = TRUE), .groups="drop") %>%
    pivot_wider(names_from = Sample, values_from = RelAbundance, values_fill = 0)
  
  var_vals <- apply(agg[,-1], 1, var)
  top_30 <- agg[order(var_vals, decreasing = TRUE)[1:min(30, nrow(agg))], ]
  top_30[[level]][is.na(top_30[[level]])] <- paste0("Unknown_", level)
  mat_top <- as.data.frame(top_30)
  rownames(mat_top) <- mat_top[[level]]
  mat_top <- as.matrix(mat_top[,-1])
  
  return(mat_top)
}

# Heatmap saving function
save_heatmap <- function(mat_top, strain, level, group_by="Season") {
  split_samples <- strsplit(colnames(mat_top), "_")
  split_samples <- lapply(split_samples, function(x){ length(x) <- 4; x })
  sample_info <- as.data.frame(do.call(rbind, split_samples))
  colnames(sample_info) <- c("Strain","Site","Season","Replicate")
  rownames(sample_info) <- colnames(mat_top)
  annotation <- sample_info[, group_by, drop=FALSE]
  
  colors <- list(
    Site = c("Rigaud"="darkorange", "SaintLazare"="darkmagenta"),
    Season = c("ete"="gold", "hiver"="steelblue3")
  )
  
  filename <- paste0(strain,"_",level,"_Heatmap_",group_by,".png")
  png(filename, width=1200, height=800, res=150)
  pheatmap(mat_top,
           scale="row",
           color=colorRampPalette(c("navy","white","firebrick3"))(50),
           annotation_col=annotation,
           annotation_colors=colors,
           cluster_cols=FALSE,
           main=paste(strain, "Top30", level, "Heatmap (", group_by,")"))
  dev.off()
}

# NMDS + PERMANOVA saving
save_nmds <- function(mat_top, strain, level, group_by="Season") {
  split_samples <- strsplit(colnames(mat_top), "_")
  split_samples <- lapply(split_samples, function(x){ length(x) <- 4; x })
  meta_df <- as.data.frame(do.call(rbind, split_samples))
  colnames(meta_df) <- c("Strain","Site","Season","Replicate")
  rownames(meta_df) <- colnames(mat_top)
  
  bray <- vegdist(t(mat_top), method="bray")
  set.seed(42)
  nmds <- metaMDS(bray, k=2, trymax=100)
  nmds_df <- as.data.frame(nmds$points)
  colnames(nmds_df) <- c("NMDS1","NMDS2")
  nmds_df$Strain <- meta_df$Strain
  nmds_df[[group_by]] <- meta_df[[group_by]]
  
  p <- ggplot(nmds_df, aes(x=NMDS1, y=NMDS2, color=.data[[group_by]])) +
    geom_point(size=3) +
    geom_text_repel(aes(label=Strain), size=3) +
    stat_ellipse(aes(group=.data[[group_by]]), linetype=2) +
    theme_minimal() +
    labs(title=paste(strain, level,"NMDS (",group_by,")"))
  
  filename <- paste0(strain,"_",level,"_NMDS_",group_by,".png")
  ggsave(filename, p, width=10, height=7, dpi=150)
  
  # PERMANOVA
  perm_res <- adonis2(bray ~ meta_df[[group_by]])
  cat("\nPERMANOVA for", strain, "-", level, "by", group_by, ":\n")
  print(perm_res)
}

# PCoA saving
save_pcoa <- function(mat_top, strain, level, group_by="Season") {
  split_samples <- strsplit(colnames(mat_top), "_")
  split_samples <- lapply(split_samples, function(x){ length(x) <- 4; x })
  meta_df <- as.data.frame(do.call(rbind, split_samples))
  colnames(meta_df) <- c("Strain","Site","Season","Replicate")
  rownames(meta_df) <- colnames(mat_top)
  
  bray <- vegdist(t(mat_top), method="bray")
  pcoa_res <- cmdscale(bray, eig=TRUE, k=2)
  
  pcoa_df <- as.data.frame(pcoa_res$points)
  colnames(pcoa_df) <- c("PC1","PC2")
  pcoa_df$Strain <- meta_df$Strain
  pcoa_df[[group_by]] <- meta_df[[group_by]]
  
  eig <- pcoa_res$eig
  var_PC1 <- round(100*eig[1]/sum(eig),1)
  var_PC2 <- round(100*eig[2]/sum(eig),1)
  
  p <- ggplot(pcoa_df, aes(x=PC1, y=PC2, color=.data[[group_by]])) +
    geom_point(size=3) +
    geom_text_repel(aes(label=Strain), size=3) +
    stat_ellipse(aes(group=.data[[group_by]]), linetype=2) +
    theme_minimal() +
    labs(title=paste(strain, level,"PCoA (",group_by,")"),
         x=paste0("PC1 (",var_PC1,"%)"),
         y=paste0("PC2 (",var_PC2,"%)"))
  
  filename <- paste0(strain,"_",level,"_PCoA_",group_by,".png")
  ggsave(filename, p, width=10, height=7, dpi=150)
}

# -------------------------------
# Run for all strains & levels
# -------------------------------
strain_list <- c("Pseudomonas","Bacillus","Actinomycetales","Micrococcaceae")
level_list  <- c("Pathway","Function")

for(strain in strain_list){
  for(level in level_list){
    mat_top <- prepare_top30(mat_ko_long, strain, level)
    
    save_heatmap(mat_top, strain, level, "Season")
    save_heatmap(mat_top, strain, level, "Site")
    
    save_nmds(mat_top, strain, level, "Season")
    save_nmds(mat_top, strain, level, "Site")
    
    save_pcoa(mat_top, strain, level, "Season")
    save_pcoa(mat_top, strain, level, "Site")
  }
}
cat("\n✅ All plots saved as PNGs. PERMANOVA printed in console.\n")




