# -------------------------------
# MetagenomeSeq workflow for KO counts
# -------------------------------
library(metagenomeSeq)
library(readxl)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(dplyr)
# --- Load KO counts from Excel ---
Matrice_KO <- read_excel("Matrice_KO.xlsx") |> as.data.frame()
rownames(Matrice_KO) <- Matrice_KO[[1]]
Matrice_KO <- Matrice_KO[, -1, drop = FALSE]
Matrice_KO[] <- lapply(Matrice_KO, function(x) as.numeric(as.character(x)))

# --- Build metadata from sample names ---
sample_info <- data.frame(Sample = colnames(Matrice_KO))
sample_info <- tidyr::separate(sample_info, col = Sample,
                               into = c("SampleID", "Site", "Season", "Replicate"),
                               sep = "_", remove = FALSE)
rownames(sample_info) <- sample_info$Sample
sample_info$Site <- factor(sample_info$Site)
sample_info$Season <- factor(sample_info$Season)

# --- Convert to MRexperiment ---
obj <- newMRexperiment(counts = as.matrix(Matrice_KO), phenoData = AnnotatedDataFrame(sample_info))

# --- Normalize with cumulative sum scaling (CSS) ---
obj <- cumNorm(obj)

# --- Fit models for Site, Season, and combined ---
# Create a model matrix
mod_site   <- model.matrix(~ Site, data = pData(obj))
mod_season <- model.matrix(~ Season, data = pData(obj))
mod_comb   <- model.matrix(~ Site + Season, data = pData(obj))

# --- Fit zero-inflated Gaussian (ZIG) models ---
fit_site   <- fitZig(obj, mod_site)
fit_season <- fitZig(obj, mod_season)
fit_comb   <- fitZig(obj, mod_comb)

# --- Extract results ---
res_site   <- MRcoefs(fit_site)
res_season <- MRcoefs(fit_season)
res_comb   <- MRcoefs(fit_comb)

# --- Filter significant hits ---
sig_site   <- res_site[res_site$adjPvalues < 0.05, ]
sig_season <- res_season[res_season$adjPvalues < 0.05, ]
sig_comb   <- res_comb[res_comb$adjPvalues < 0.05, ]

# --- Quick look ---
head(sig_site)
head(sig_season)
head(sig_comb)

# --- Optional: Plot top hits for Site ---

plot_MSeq_topHits <- function(sig_res, top_n = 10, title = "Top hits") {
  if (nrow(sig_res) == 0) {
    message("No significant hits for ", title)
    return(NULL)
  }
  
  sig_res$KO <- rownames(sig_res)
  
  # Identify effect size column (skip Intercept, scalingFactor, pvalues)
  effect_cols <- setdiff(colnames(sig_res), c("(Intercept)", "scalingFactor", "pvalues", "adjPvalues", "KO"))
  if (length(effect_cols) == 0) {
    message("No numeric effect size column found for ", title)
    return(NULL)
  }
  effect_col <- effect_cols[1]  # take the first contrast column
  
  sig_res$Effect <- sig_res[[effect_col]]
  
  # Take top N hits by absolute effect size
  sig_res <- sig_res[order(abs(sig_res$Effect), decreasing = TRUE), ]
  topn <- head(sig_res$KO, top_n)
  df_top <- sig_res[topn, , drop = FALSE]
  
  ggplot(df_top, aes(x = Effect, y = reorder(KO, Effect))) +
    geom_col(fill = "green4") +
    xlab(paste0("Effect size (", effect_col, ")")) +
    ylab("KO / Pathway") +
    ggtitle(title) +
    theme_minimal(base_size = 11)
}


# --- Example usage ---
plot_MSeq_topHits(sig_site, top_n = 10, title = "Top significant KOs - Site")
plot_MSeq_topHits(sig_season, top_n = 10, title = "Top significant KOs - Season")
plot_MSeq_topHits(sig_comb, top_n = 10, title = "Top significant KOs - Site + Season")





#########################################################################################################################

# --- Getting the function instead of the KO ID (à refaire avec la matrice de Cassandre car pour l'instant c'est IMMONDE) ---

# Read your KO → Pathway mapping file
ko_map <- read.delim("KO_to_Pathway_Function.csv", sep = ",")

# Check structure
head(ko_map)
colnames(ko_map)
# should show columns: KO_ID, Pathway_ID, Pathway, Function

# Merge with your sig_site table
sig_site$KO_ID <- rownames(sig_site)   # add KO as a column
sig_site_annot <- merge(sig_site, ko_map, by = "KO_ID", all.x = TRUE)
colnames(sig_site_annot)

# Collapse to one row per function
collapsed_functions <- sig_site_annot %>%
  # Keep only the columns we care about
  select(KO_ID, Function, adjPvalues, SiteSaintLazare) %>%
  # Drop duplicate KOs (if any)
  distinct(KO_ID, .keep_all = TRUE) %>%
  # Group by function
  group_by(Function) %>%
  summarise(
    mean_adjP = mean(adjPvalues, na.rm = TRUE),          # average adjP across KOs
    min_adjP = min(adjPvalues, na.rm = TRUE),            # best (most significant) adjP
    mean_effect = mean(SiteSaintLazare, na.rm = TRUE),   # average effect size across KOs
    n_KOs = n()                                          # number of KOs per function
  ) %>%
  ungroup()

# Filter for significance (using the most significant KO per function)
sig_functions <- collapsed_functions %>%
  filter(min_adjP < 0.05)

# Plot
ggplot(sig_functions, aes(
  x = mean_effect,
  y = reorder(Function, -log10(min_adjP)),
  size = -log10(min_adjP),
  color = n_KOs
)) +
  geom_point(alpha = 0.8) +
  scale_size_continuous(name = "-log10(adjP)") +
  scale_color_continuous(name = "KO count") +
  theme_minimal() +
  xlab("Effect size (mean across KOs)") +
  ylab("Function") +
  theme(axis.text.y = element_text(size = 6))


# ---- Bubble plot KO -> Function ----- #

# Read your KO → Pathway mapping file
ko_map <- read.delim("KO_to_Pathway_Function.csv", sep = ",")

# Check structure
head(ko_map)
colnames(ko_map)
# should show columns: KO_ID, Pathway_ID, Pathway, Function

# Merge with your sig_site table
sig_site$KO_ID <- rownames(sig_site)   # add KO as a column
sig_site_annot <- merge(sig_site, ko_map, by = "KO_ID", all.x = TRUE)
colnames(sig_site_annot)

# Collapse KO-level significance to Function-level
collapsed <- sig_site_annot %>%
  group_by(Function) %>%
  summarise(mean_logFC = mean(`SiteSaintLazare`, na.rm = TRUE),
            min_pval = min(adjPvalues, na.rm = TRUE),
            n_KO = n())

# Bubble plot at Function level
ggplot(collapsed, aes(x = mean_logFC, y = Function, size = n_KO, color = -log10(min_pval))) +
  geom_point(alpha = 0.7) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(x = "Mean logFC (Saint-Lazare vs ref)",
       y = "Function",
       size = "Number of KOs",
       color = "-log10(adjP)") +
  theme_minimal(base_size = 12)
