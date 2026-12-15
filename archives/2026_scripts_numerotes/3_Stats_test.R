# Statistical Analysis Script
# Q1: Are there metabolic differences between Season/Aquifer? (PERMANOVA)
# Q2: Are differences due to taxonomy or true metabolic signal? (Partial PERMANOVA)
# Q3: Pure vs co differences within Pseudomonas
# Q4: Metabolic complementarity in co-occurring pairs
#
# Each PERMANOVA is preceded by betadisper (homogeneity of dispersions test)
# SIMPER analysis identifies which features drive significant differences

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)

# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════
mat <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category",
                     "Subcategory_I", "Subcategory_II")
all_sample_cols <- setdiff(names(mat), meta_cols)
sample_cols     <- all_sample_cols[grepl("^[A-Z]", all_sample_cols)]

parse_sample_meta <- function(s) {
  parts        <- str_split(s, "_")[[1]]
  barcode      <- parts[4]
  version      <- parts[5]
  is_co        <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  source       <- ifelse(is_co, "co", "pure")
  barcode_base <- sub("\\..*$", "", barcode)
  data.frame(sample = s, Genus = parts[1], Aquifer = parts[2],
             Season = parts[3], Source = source,
             Barcode_base = barcode_base, stringsAsFactors = FALSE)
}

meta_df <- bind_rows(lapply(sample_cols, parse_sample_meta))
rownames(meta_df) <- meta_df$sample

count_mat <- t(as.matrix(mat[, sample_cols]))
rownames(count_mat) <- sample_cols
colnames(count_mat) <- mat$ko
meta_ko <- mat[, meta_cols]

meta_ko$Pathway <- sub("\\s*-->.*$", "", meta_ko$Pathway)
meta_ko$Pathway <- sub("\\s*=>.*$",  "", meta_ko$Pathway)
meta_ko$Pathway <- trimws(meta_ko$Pathway)

cat("Loaded", nrow(meta_df), "samples\n")

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
aggregate_by <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}

get_dist <- function(mat) dist(mat, method = "euclidean")

# Test homogeneity of dispersions (assumption for PERMANOVA)
# Now also saves individual sample distances from group centroid
test_dispersion <- function(d, grouping, label, level_name = "") {
  cat("  [Betadisper]", label, "\n")
  bd    <- betadisper(d, grouping)
  pt    <- permutest(bd, permutations = 999)
  p_val <- pt$tab$`Pr(>F)`[1]
  cat("    p-value:", round(p_val, 4),
      ifelse(p_val > 0.05,
             "-> Dispersions homogeneous (assumption met)",
             "-> WARNING: Dispersions heterogeneous (interpret PERMANOVA with caution)"), "\n")
  
  # Store summary result
  betadisper_results[[paste(label, level_name, sep = "_")]] <<- data.frame(
    test       = label,
    level      = level_name,
    F_value    = round(pt$tab$F[1], 4),
    p_value    = round(p_val, 4),
    assumption = ifelse(p_val > 0.05, "met", "VIOLATED"),
    stringsAsFactors = FALSE
  )
  
  # Store individual sample distances from group centroid
  # bd$distances preserves the same sample order as the input matrix,
  # which matches the grouping vector directly — no match() needed
  dist_df <- data.frame(
    sample      = names(bd$distances),
    distance    = as.numeric(bd$distances),
    group       = as.character(grouping),
    factor      = label,
    level       = level_name,
    stringsAsFactors = FALSE
  )
  # Merge with metadata for richer export
  dist_df <- merge(dist_df, meta_df[, c("sample","Aquifer","Season","Genus","Source")],
                   by = "sample", all.x = TRUE)
  
  betadisper_distances[[paste(label, level_name, sep = "_")]] <<- dist_df
  
  # Print group means for quick inspection
  cat("    Mean distance by group:\n")
  gm <- tapply(dist_df$distance, dist_df$group, mean)
  for (g in names(gm)) cat("     ", g, ":", round(gm[g], 3), "\n")
  
  return(invisible(pt))
}

# Run PERMANOVA with dispersion test first
# Now accepts a vector of simper_groups to run SIMPER for multiple factors
run_permanova <- function(mat, formula_rhs, data, label,
                          run_simper = FALSE,
                          simper_groups = NULL,
                          level_name = "") {
  cat("\n\u2500\u2500 PERMANOVA:", label, "\u2500\u2500\n")
  d <- get_dist(mat)
  
  # Betadisper for each main factor
  factors <- trimws(unlist(strsplit(gsub("\\+|\\*|\\|.*|:", " ", formula_rhs), " +")))
  factors <- factors[factors %in% names(data) & factors != ""]
  for (f in unique(factors)) {
    if (length(unique(data[[f]])) >= 2)
      test_dispersion(d, data[[f]], f, level_name)
  }
  
  # PERMANOVA
  f      <- as.formula(paste("d ~", formula_rhs))
  result <- adonis2(f, data = data, permutations = 999, by = "margin")
  print(result)
  
  # Store PERMANOVA result
  perm_df <- as.data.frame(result)
  perm_df$term  <- rownames(perm_df)
  perm_df$test  <- label
  perm_df$level <- level_name
  perm_df$significant <- ifelse(!is.na(perm_df$`Pr(>F)`) &
                                  perm_df$`Pr(>F)` < 0.05, "YES", "no")
  permanova_results[[paste(label, level_name, sep = "_")]] <<- perm_df
  
  # SIMPER — run for each requested grouping variable
  if (run_simper && !is.null(simper_groups)) {
    for (sg in simper_groups) {
      if (!sg %in% names(data)) next
      if (length(unique(data[[sg]])) < 2) next
      cat("\n  [SIMPER] Top features driving differences by", sg, ":\n")
      sim         <- simper(mat, data[[sg]], permutations = 999)
      sim_summary <- summary(sim)
      for (comp in names(sim_summary)) {
        cat("    Comparison:", comp, "\n")
        top15 <- head(sim_summary[[comp]], 15)
        # Annotate with pathway/function names if possible
        if (all(rownames(top15) %in% meta_ko$ko)) {
          top15$Function <- meta_ko$Function[match(rownames(top15), meta_ko$ko)]
          top15$Pathway  <- meta_ko$Pathway[match(rownames(top15),  meta_ko$ko)]
        }
        print(top15[, intersect(c("average","sd","ratio","cumsum","p",
                                  "Function","Pathway"),
                                colnames(top15)), drop = FALSE])
        # Store SIMPER result
        sim_df <- as.data.frame(top15)
        sim_df$feature     <- rownames(sim_df)
        sim_df$comparison  <- comp
        sim_df$factor      <- sg
        sim_df$test        <- label
        sim_df$level       <- level_name
        sim_df$significant <- ifelse(!is.na(sim_df$p) & sim_df$p < 0.05,
                                     "YES", "no")
        simper_results[[paste(label, sg, comp, level_name, sep = "_")]] <<- sim_df
      }
    }
  }
  
  return(invisible(result))
}

# ══════════════════════════════════════════════════════════════════════════════
# RESULTS STORAGE
# ══════════════════════════════════════════════════════════════════════════════
permanova_results    <- list()   # PERMANOVA tables
betadisper_results   <- list()   # Dispersion test summary (F, p)
betadisper_distances <- list()   # Individual sample distances from centroid
simper_results       <- list()   # SIMPER top contributors

# ══════════════════════════════════════════════════════════════════════════════
# PRECOMPUTE AGGREGATED MATRICES
# ══════════════════════════════════════════════════════════════════════════════
cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

levels_list <- list(
  Category = cat_mat,
  Pathway  = path_mat,
  KO       = count_mat
)

# ══════════════════════════════════════════════════════════════════════════════
# Q1: SEASON + AQUIFER DIFFERENCES — ALL SAMPLES
# SIMPER now run for BOTH Season AND Aquifer
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n══ Q1: Season + Aquifer effects — all samples ══\n")
cat("Group sizes:\n")
print(table(meta_df$Season, meta_df$Aquifer))

for (lvl in names(levels_list)) {
  cat("\n=== Level:", lvl, "===\n")
  run_permanova(
    mat          = levels_list[[lvl]],
    formula_rhs  = "Season + Aquifer + Season:Aquifer",
    data         = meta_df,
    label        = "Q1",
    run_simper   = TRUE,
    simper_groups = c("Season", "Aquifer"),   # <-- BOTH factors now
    level_name   = lvl
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# Q2a: PARTIAL PERMANOVA — CONTROLLING FOR GENUS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n══ Q2a: Partial PERMANOVA controlling for Genus ══\n")
cat("Interpretation: if Season/Aquifer remain significant after\n")
cat("controlling for Genus, differences are not just taxonomic\n")

for (lvl in names(levels_list)) {
  cat("\n=== Level:", lvl, "===\n")
  run_permanova(
    mat         = levels_list[[lvl]],
    formula_rhs = "Genus + Season + Aquifer",
    data        = meta_df,
    label       = "Q2a",
    level_name  = lvl
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# Q2b: WITHIN-PSEUDOMONAS SEASON + AQUIFER
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n══ Q2b: Within-Pseudomonas Season + Aquifer ══\n")

ps_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]
meta_ps    <- meta_df[ps_samples, ]
cat("Group sizes (Pseudomonas only):\n")
print(table(meta_ps$Season, meta_ps$Aquifer))

for (lvl in names(levels_list)) {
  cat("\n=== Level:", lvl, "===\n")
  sub_mat <- levels_list[[lvl]][ps_samples, ]
  run_permanova(
    mat           = sub_mat,
    formula_rhs   = "Season + Aquifer + Season:Aquifer",
    data          = meta_ps,
    label         = "Q2b",
    run_simper    = TRUE,
    simper_groups = c("Season", "Aquifer"),
    level_name    = lvl
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# Q3: PURE VS CO WITHIN PSEUDOMONAS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n══ Q3: Pure vs co-occurring within Pseudomonas ══\n")
cat("Group sizes:\n")
print(table(meta_ps$Source, meta_ps$Aquifer))

for (lvl in names(levels_list)) {
  cat("\n=== Level:", lvl, "===\n")
  sub_mat <- levels_list[[lvl]][ps_samples, ]
  run_permanova(
    mat           = sub_mat,
    formula_rhs   = "Season + Aquifer + Source",
    data          = meta_ps,
    label         = "Q3",
    run_simper    = TRUE,
    simper_groups = c("Source"),
    level_name    = lvl
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# Q4: METABOLIC COMPLEMENTARITY IN CO-OCCURRING PAIRS
# Uses RAW (pre-CLR) counts for presence/absence — CLR values > 0 do not mean
# "present", they mean "above sample geometric mean", so we need raw counts here
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n══ Q4: Metabolic complementarity in co-occurring pairs ══\n")

# Load raw KO matrix
raw_meta_cols   <- c("ko", "Gene", "Function", "Pathway", "Category",
                     "Subcategory_I", "Subcategory_II")
raw_mat_full    <- read_excel("KO_matrix_full.xlsx")
raw_sample_cols <- setdiff(names(raw_mat_full), raw_meta_cols)

get_raw_col <- function(renamed, raw_cols) {
  parts   <- str_split(renamed, "_")[[1]]
  barcode <- parts[4]
  version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  if (is_co) {
    candidate <- paste0(barcode, "_", version)
  } else if (grepl("\\.assembly", barcode)) {
    base      <- sub("\\.assembly$", "", barcode)
    candidate <- paste0(base, "_", version)
  } else {
    candidate <- paste0(barcode, "_", version)
  }
  if (candidate %in% raw_cols) return(candidate)
  return(NA)
}

co_samples  <- rownames(meta_df)[meta_df$Source == "co"]
meta_co     <- meta_df[co_samples, ]
raw_col_map <- sapply(co_samples, get_raw_col, raw_cols = raw_sample_cols)

matched     <- !is.na(raw_col_map)
co_samples  <- co_samples[matched]
meta_co     <- meta_co[matched, ]
raw_col_map <- raw_col_map[matched]

cat("Co samples matched to raw matrix:", length(co_samples), "\n")

raw_co  <- t(as.matrix(raw_mat_full[, raw_col_map]))
rownames(raw_co) <- co_samples
colnames(raw_co) <- raw_mat_full$ko
pa_co   <- (raw_co > 0) * 1

co_groups <- split(co_samples, meta_co$Barcode_base)
co_groups <- co_groups[sapply(co_groups, length) >= 2]
cat("Co-occurrence groups with >= 2 members:", length(co_groups), "\n")

jaccard_sim <- function(v1, v2) {
  shared <- sum(v1 == 1 & v2 == 1)
  union  <- sum(v1 == 1 | v2 == 1)
  if (union == 0) return(NA)
  return(shared / union)
}

within_jaccard <- c()
pair_info      <- list()

for (grp in names(co_groups)) {
  members <- co_groups[[grp]]
  pairs   <- combn(members, 2, simplify = FALSE)
  for (p in pairs) {
    j <- jaccard_sim(pa_co[p[1], ], pa_co[p[2], ])
    within_jaccard <- c(within_jaccard, j)
    pair_info[[length(pair_info) + 1]] <- data.frame(
      group   = grp,
      sample1 = p[1],
      sample2 = p[2],
      jaccard = j,
      genus1  = meta_co[p[1], "Genus"],
      genus2  = meta_co[p[2], "Genus"],
      aquifer = meta_co[p[1], "Aquifer"],
      season  = meta_co[p[1], "Season"]
    )
  }
}

set.seed(42)
random_jaccard <- replicate(1000, {
  pair <- sample(co_samples, 2)
  jaccard_sim(pa_co[pair[1], ], pa_co[pair[2], ])
})

wt <- wilcox.test(within_jaccard, random_jaccard,
                  alternative = "less", exact = FALSE)

cat("\nWithin co-occurrence group Jaccard:\n")
cat("  Mean:",   round(mean(within_jaccard, na.rm = TRUE), 3),
    "| Median:", round(median(within_jaccard, na.rm = TRUE), 3), "\n")
cat("Random pair Jaccard (null):\n")
cat("  Mean:",   round(mean(random_jaccard, na.rm = TRUE), 3),
    "| Median:", round(median(random_jaccard, na.rm = TRUE), 3), "\n")
cat("\nWilcoxon test (within < random = complementarity):\n")
cat("  W =", wt$statistic, "| p-value =", round(wt$p.value, 4), "\n")
if (wt$p.value < 0.05) {
  cat("  >> Significant complementarity detected!\n")
} else {
  cat("  >> No significant complementarity detected.\n")
}

pair_df <- bind_rows(pair_info)
write.csv(pair_df, "complementarity_pairs.csv", row.names = FALSE)

cat("\nPer-group summary (top 10 most complementary):\n")
group_summary <- pair_df %>%
  group_by(group) %>%
  summarise(n_pairs      = n(),
            mean_jaccard = round(mean(jaccard, na.rm = TRUE), 3),
            genera       = paste(unique(c(genus1, genus2)), collapse = " / "),
            aquifer      = first(aquifer),
            season       = first(season),
            .groups = "drop") %>%
  arrange(mean_jaccard)

print(head(group_summary, 10))
write.csv(group_summary, "complementarity_groups.csv", row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SAVE ALL RESULTS
# ══════════════════════════════════════════════════════════════════════════════

# PERMANOVA results
perm_all <- bind_rows(permanova_results)
write.csv(perm_all, "permanova_results.csv", row.names = FALSE)
cat("Saved permanova_results.csv\n")

perm_sig <- perm_all[!is.na(perm_all$significant) & perm_all$significant == "YES", ]
write.csv(perm_sig, "permanova_significant.csv", row.names = FALSE)
cat("Saved permanova_significant.csv (", nrow(perm_sig), "significant terms)\n")

# Betadisper summary
bd_all <- bind_rows(betadisper_results)
write.csv(bd_all, "betadisper_results.csv", row.names = FALSE)
cat("Saved betadisper_results.csv\n")

bd_violated <- bd_all[bd_all$assumption == "VIOLATED", ]
if (nrow(bd_violated) > 0) {
  write.csv(bd_violated, "betadisper_violations.csv", row.names = FALSE)
  cat("WARNING:", nrow(bd_violated),
      "dispersion assumption violations saved to betadisper_violations.csv\n")
} else {
  cat("All dispersion assumptions met.\n")
}

# Betadisper individual distances — one CSV per factor × level
cat("\nSaving betadisper individual distances...\n")
bd_dist_all <- bind_rows(betadisper_distances)
write.csv(bd_dist_all, "betadisper_distances_all.csv", row.names = FALSE)
cat("Saved betadisper_distances_all.csv (", nrow(bd_dist_all), "rows)\n")

# Convenience: summary table of mean distance by group, factor, and level
bd_dist_summary <- bd_dist_all %>%
  group_by(factor, level, group) %>%
  summarise(n          = n(),
            mean_dist  = round(mean(distance, na.rm = TRUE), 4),
            sd_dist    = round(sd(distance,   na.rm = TRUE), 4),
            .groups    = "drop") %>%
  arrange(factor, level, group)
write.csv(bd_dist_summary, "betadisper_distances_summary.csv", row.names = FALSE)
cat("Saved betadisper_distances_summary.csv\n")

cat("\nAquifer dispersion summary (Pathway level):\n")
aq_path <- bd_dist_summary[bd_dist_summary$factor == "Aquifer" &
                             bd_dist_summary$level == "Pathway", ]
print(aq_path)

cat("\nSeason dispersion summary (Pathway level):\n")
se_path <- bd_dist_summary[bd_dist_summary$factor == "Season" &
                             bd_dist_summary$level == "Pathway", ]
print(se_path)

# SIMPER results
simper_all <- bind_rows(simper_results)
write.csv(simper_all, "simper_results.csv", row.names = FALSE)
cat("Saved simper_results.csv\n")

simper_sig <- simper_all[!is.na(simper_all$significant) &
                           simper_all$significant == "YES", ]
write.csv(simper_sig, "simper_significant.csv", row.names = FALSE)
cat("Saved simper_significant.csv (", nrow(simper_sig), "significant features)\n")

# Convenience: SIMPER results split by factor
for (fac in unique(simper_all$factor)) {
  sub <- simper_all[simper_all$factor == fac, ]
  fname <- paste0("simper_", tolower(fac), "_results.csv")
  write.csv(sub, fname, row.names = FALSE)
  cat("Saved", fname, "\n")
}

cat("\n=== Statistical analysis complete ===\n")
cat("Output files:\n")
cat("  permanova_results.csv             — all PERMANOVA results\n")
cat("  permanova_significant.csv         — significant terms only\n")
cat("  betadisper_results.csv            — dispersion test summary (F, p)\n")
cat("  betadisper_violations.csv         — violated assumptions (if any)\n")
cat("  betadisper_distances_all.csv      — individual sample distances from centroid\n")
cat("  betadisper_distances_summary.csv  — mean distance per group/factor/level\n")
cat("  simper_results.csv                — all SIMPER features (Season + Aquifer)\n")
cat("  simper_significant.csv            — significant SIMPER features only\n")
cat("  simper_season_results.csv         — SIMPER for Season only\n")
cat("  simper_aquifer_results.csv        — SIMPER for Aquifer only\n")
cat("  complementarity_pairs.csv         — co-occurring pairs with Jaccard\n")
cat("  complementarity_groups.csv        — per-group complementarity summary\n")
