# -------------------------------
##### Full PCoA, NMDS, dbRDA & DESeq2 workflow (with trimmed sample names) #####
# -------------------------------

library(vegan)
library(ggplot2)
library(RColorBrewer)
library(readxl)
library(ggrepel)
library(stringr)
library(DESeq2)
library(apeglm)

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

# Use your normalized matrix (samples as rows, pathways as columns)
full_matrix <- t(agg_df)

# Subset metadata to match matrix rows
sample_info_full <- sample_info[rownames(full_matrix), , drop = FALSE]

# ---- Bray-Curtis distance ----
bray_full <- vegdist(full_matrix, method = "bray")

# ---- PERMANOVA ----
adonis_full <- adonis2(bray_full ~ Site + Season, data = sample_info_full)
print(adonis_full)

# -------------------------------
# PCoA 
# -------------------------------
bray_dist <- vegdist(full_matrix, method = "bray")

pcoa_res <- cmdscale(bray_dist, eig = TRUE, k = 2)
pcoa_df <- as.data.frame(pcoa_res$points)
colnames(pcoa_df) <- c("PC1", "PC2")
pcoa_df$Sample <- rownames(pcoa_df)
pcoa_df$Site   <- sample_info_full$Site
pcoa_df$Season <- sample_info_full$Season

# Trim sample names to Strain_Replicate
pcoa_df$Sample_short <- str_split(pcoa_df$Sample, "_", simplify = TRUE)
pcoa_df$Sample_short <- paste0(pcoa_df$Sample_short[,1], "_", pcoa_df$Sample_short[,4])

# Calculate % variance for axes
eig <- pcoa_res$eig
var_PC1 <- round(100 * eig[1] / sum(eig), 1)
var_PC2 <- round(100 * eig[2] / sum(eig), 1)

# Function to plot PCoA
plot_pcoa_clean <- function(pcoa_df, group_var, label_var="Sample_short", palette="Set2", point_size=3, title=NULL) {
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

# PCoA plots
plot_pcoa_clean(pcoa_df, group_var = "Site", title="PCoA grouped by Site")
plot_pcoa_clean(pcoa_df, group_var = "Season", palette="Set1", title="PCoA grouped by Season")

# -------------------------------
# NMDS
# -------------------------------
set.seed(42)
nmds_res <- metaMDS(full_matrix, distance = "bray", k = 2, trymax = 100)
nmds_df <- as.data.frame(scores(nmds_res, display = "sites"))
nmds_df$Sample <- rownames(nmds_df)
nmds_df$Site <- sample_info_full$Site
nmds_df$Season <- sample_info_full$Season

# Trim NMDS sample names to Strain_Replicate
nmds_df$Sample_short <- str_split(nmds_df$Sample, "_", simplify = TRUE)
nmds_df$Sample_short <- paste0(nmds_df$Sample_short[,1], "_", nmds_df$Sample_short[,4])

# Function to plot NMDS
plot_nmds_clean <- function(nmds_df, group_var, label_var="Sample_short", palette="Set2", point_size=3, title=NULL) {
  ggplot(nmds_df, aes(x = NMDS1, y = NMDS2, color = .data[[group_var]])) +
    geom_text_repel(aes(label = .data[[label_var]]),
                    size = 3,
                    max.overlaps = Inf,
                    box.padding = 0.5,
                    point.padding = 0.5,
                    segment.color = 'grey50',
                    segment.size = 0.3,
                    show.legend = FALSE) +
    geom_point(size = point_size, alpha = 0.8) +
    stat_ellipse(aes(group = .data[[group_var]]), linetype = 4, size = 1, alpha = 0.5, show.legend = FALSE) +
    scale_color_brewer(palette = palette) +
    ggtitle(title) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom") +
    coord_cartesian(expand = TRUE)
}

# NMDS plots
plot_nmds_clean(nmds_df, group_var = "Site", title="NMDS grouped by Site")
plot_nmds_clean(nmds_df, group_var = "Season", palette="Set1", title="NMDS grouped by Season")


# -------------------------------
##### dbRDA (distance-based Redundancy Analysis) #####
# -------------------------------

# Constrained ordination: pathways explained by Site and Season
db_rda <- capscale(bray_dist ~ Site + Season, data = sample_info_full)

# Summary of axes and variance explained
summary(db_rda)

# Test significance of each term
anova(db_rda, by="terms")   # tests Site, Season separately
anova(db_rda, by="axis")    # tests significance of each axis

# Visualization of dbRDA
plot(db_rda, display=c("sites","bp"), main="dbRDA: Pathway composition constrained by Site + Season")

# Optional: ordination with ggplot2
db_rda_scores <- as.data.frame(scores(db_rda, display="sites"))
db_rda_scores$Site <- sample_info_full$Site
db_rda_scores$Season <- sample_info_full$Season

ggplot(db_rda_scores, aes(x=CAP1, y=CAP2, color=Site, shape=Season)) +
  geom_point(size=3, alpha=0.8) +
  theme_minimal() +
  ggtitle("dbRDA of pathway composition") +
  scale_color_brewer(palette="Set2") +
  theme(legend.position="bottom")


# -------------------------------
##### DESeq2: Differential pathway abundance #####
# -------------------------------

Matrice_KO <- read_excel("Matrice_KO.xlsx") |> as.data.frame()

# First column = KO IDs
rownames(Matrice_KO) <- Matrice_KO[[1]]
Matrice_KO <- Matrice_KO[, -1]

# Make sure all values are numeric
Matrice_KO[] <- lapply(Matrice_KO, function(x) as.numeric(as.character(x)))

# Check if all integers (DESeq2 requirement)
stopifnot(all(Matrice_KO == round(Matrice_KO)))

# --- Build metadata from sample names ---
sample_info <- data.frame(
  Sample = colnames(Matrice_KO)
)

# Split the sample names: assuming format Sample_Site_Season_Replicate
sample_info <- tidyr::separate(sample_info, col = Sample,
                               into = c("SampleID", "Site", "Season", "Replicate"),
                               sep = "_",
                               remove = FALSE)

# Ensure factors
sample_info$Site <- factor(sample_info$Site)
sample_info$Season <- factor(sample_info$Season)
rownames(sample_info) <- sample_info$Sample

# --- Create DESeq2 dataset ---
dds <- DESeqDataSetFromMatrix(countData = Matrice_KO,
                              colData = sample_info,
                              design = ~ Site + Season)   # combined effect

# Run DESeq2
dds <- DESeq(dds)

# --- Site effect only ---
res_site <- results(dds, contrast = c("Site", "Rigaud", "SaintLazare"))

# --- Season effect only ---
res_season <- results(dds, contrast = c("Season", "ete", "hiver"))

# --- Combined model (already included in design) ---
res_combined <- results(dds)

# Check summaries
summary(res_site)
summary(res_season)
summary(res_combined)

# If you want to extract significant KO IDs:
sig_site <- subset(res_site, padj < 0.05)
sig_season <- subset(res_season, padj < 0.05)

# --- Optional: shrink LFC for cleaner plots ---
if (requireNamespace("apeglm", quietly = TRUE)) {
  res_site <- lfcShrink(dds, contrast = c("Site","Rigaud","SaintLazare"), type="apeglm")
  res_season <- lfcShrink(dds, contrast = c("Season","ete","hiver"), type="apeglm")
}

# --- Function to make MA + top hits bar plot ---
plot_DESeq_results <- function(res, label="Contrast") {
  res_df <- as.data.frame(res)
  res_df$KO <- rownames(res_df)
  
  # MA plot
  p_ma <- ggplot(res_df, aes(x = baseMean, y = log2FoldChange)) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = 0, linetype=2) +
    scale_x_log10() +
    xlab("Mean of normalized counts") +
    ylab("log2 Fold Change") +
    ggtitle(paste("MA plot -", label)) +
    theme_minimal()
  print(p_ma)
  
  # Top significant hits
  res_sig <- subset(res_df, padj < 0.05)
  if (nrow(res_sig) > 0) {
    topn <- head(res_sig[order(abs(res_sig$log2FoldChange), decreasing = TRUE), "KO"], 10)
    df_top <- res_sig[topn, ]
    df_top$KO <- rownames(df_top)
    
    p_bar <- ggplot(df_top, aes(x = log2FoldChange, y = reorder(KO, log2FoldChange))) +
      geom_col() +
      xlab("log2 Fold Change") + ylab("KO / Pathway") +
      ggtitle(paste("Top significant hits -", label)) +
      theme_minimal()
    print(p_bar)
  } else {
    message("No significant hits for ", label)
  }
}

# --- Generate plots ---
plot_DESeq_results(res_site, "Site Rigaud vs SaintLazare")
plot_DESeq_results(res_season, "Saison ete vs hiver")






