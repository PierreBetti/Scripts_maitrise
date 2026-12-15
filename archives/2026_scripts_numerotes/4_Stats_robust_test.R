# Confound & Complementarity Analysis Script
# Addresses two key concerns:
#
# PART 1 — Sampling bias check
#   Are Season/Aquifer PERMANOVA results driven by unequal genus representation?
#   Approach: permutation-based rarefaction — randomly subsample to equal group
#   sizes N times and check if Season/Aquifer significance holds consistently
#
# PART 2 — Linear model on Jaccard
#   Does genus combination, Season, Aquifer, or Source (pure/co) predict
#   functional complementarity (Jaccard score)?
#   Formula: Jaccard ~ genus_combo + Season + Aquifer + Source
#
# PART 3 — Pure vs co Jaccard comparison within same genus
#   Are co-occurring Pseudomonas pairs more functionally differentiated
#   than pure Pseudomonas pairs from the same site/season?

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(data.table)

# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════
mat <- read_excel("KO_matrix_normalized_renamed.xlsx")

meta_cols       <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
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

# Aggregated matrices
aggregate_by <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}

cat_mat  <- aggregate_by(count_mat, "Category", meta_ko)
path_mat <- aggregate_by(count_mat, "Pathway",  meta_ko)

levels <- list(Category = cat_mat, Pathway = path_mat, KO = count_mat)

# Raw matrix for presence/absence
raw_mat_full    <- read_excel("KO_matrix_full.xlsx")
raw_meta_cols   <- c("ko", "Gene", "Function", "Pathway", "Category", "Subcategory_I", "Subcategory_II")
raw_sample_cols <- setdiff(names(raw_mat_full), raw_meta_cols)

get_raw_col <- function(renamed, raw_cols) {
  parts   <- str_split(renamed, "_")[[1]]
  barcode <- parts[4]; version <- parts[5]
  is_co   <- grepl("\\.", barcode) & !grepl("\\.assembly", barcode)
  if (is_co) { candidate <- paste0(barcode, "_", version)
  } else if (grepl("\\.assembly", barcode)) {
    candidate <- paste0(sub("\\.assembly$", "", barcode), "_", version)
  } else { candidate <- paste0(barcode, "_", version) }
  if (candidate %in% raw_cols) return(candidate)
  return(NA)
}

raw_map     <- sapply(sample_cols, get_raw_col, raw_cols = raw_sample_cols)
matched     <- !is.na(raw_map)
raw_samples <- sample_cols[matched]
raw_mat     <- t(as.matrix(raw_mat_full[, raw_map[matched]]))
rownames(raw_mat) <- raw_samples
colnames(raw_mat) <- raw_mat_full$ko
pa_mat      <- (raw_mat > 0) * 1

cat("Data loaded:", nrow(meta_df), "samples\n")

# ══════════════════════════════════════════════════════════════════════════════
# PART 1 — SAMPLING BIAS CHECK VIA PERMUTATION RAREFACTION
# Repeatedly subsample to equal group sizes and rerun PERMANOVA
# If Season/Aquifer remain significant in >95% of iterations -> robust signal
# ══════════════════════════════════════════════════════════════════════════════

n_iter <- 999   # number of rarefaction iterations
set.seed(42)

# Print current group sizes
cat("Current group sizes (Season x Aquifer):\n")
print(table(meta_df$Season, meta_df$Aquifer))
min_n <- min(table(meta_df$Season, meta_df$Aquifer))
cat("Subsampling to n =", min_n, "per group\n\n")

rarefaction_results <- list()

for (lvl in names(levels)) {
  cat("Level:", lvl, "\n")
  season_p  <- numeric(n_iter)
  aquifer_p <- numeric(n_iter)
  
  for (i in seq_len(n_iter)) {
    # Subsample to equal group sizes
    sub_idx <- meta_df %>%
      mutate(idx = row_number()) %>%
      group_by(Season, Aquifer) %>%
      slice_sample(n = min_n) %>%
      pull(idx)
    
    sub_meta <- meta_df[sub_idx, ]
    sub_mat  <- levels[[lvl]][sub_idx, ]
    d        <- dist(sub_mat, method = "euclidean")
    
    res <- adonis2(d ~ Season + Aquifer, data = sub_meta,
                   permutations = 99, by = "margin")
    season_p[i]  <- res$`Pr(>F)`[1]
    aquifer_p[i] <- res$`Pr(>F)`[2]
  }
  
  season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
  aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)
  
  cat("  Season significant in",  season_sig,  "% of iterations\n")
  cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")
  
  rarefaction_results[[lvl]] <- data.frame(
    level              = lvl,
    factor             = c("Season", "Aquifer"),
    pct_significant    = c(season_sig, aquifer_sig),
    robust             = c(season_sig  > 95, aquifer_sig > 95),
    n_iter             = n_iter,
    subsample_per_group = min_n
  )
}

rarefaction_df <- bind_rows(rarefaction_results)
print(rarefaction_df)
write.csv(rarefaction_df, "rarefaction_robustness.csv", row.names = FALSE)
cat("\nSaved rarefaction_robustness.csv\n")
cat("Interpretation: >95% = signal robust to unequal sampling\n")

# ══════════════════════════════════════════════════════════════════════════════
# PART 2 — LINEAR MODEL ON JACCARD
# Jaccard ~ genus_combo + Season + Aquifer + Source
# Tests which factors predict functional complementarity
# Only pairs where both samples have metadata available
# ══════════════════════════════════════════════════════════════════════════════

# Build all pairwise Jaccard for all samples (pure + co)
all_samples_pa <- pa_mat[rownames(pa_mat) %in% rownames(meta_df), ]
all_meta       <- meta_df[rownames(all_samples_pa), ]

jaccard_sim <- function(v1, v2) {
  shared <- sum(v1 == 1 & v2 == 1)
  union  <- sum(v1 == 1 | v2 == 1)
  if (union == 0) return(NA)
  shared / union
}

all_pairs <- list()
snames    <- rownames(all_samples_pa)

for (i in seq_len(length(snames) - 1)) {
  for (j in seq(i + 1, length(snames))) {
    s1 <- snames[i]; s2 <- snames[j]
    m1 <- all_meta[s1, ]; m2 <- all_meta[s2, ]
    # Only keep pairs from the same Aquifer and Season
    if (m1$Aquifer != m2$Aquifer || m1$Season != m2$Season) next
    j_score <- jaccard_sim(all_samples_pa[s1, ], all_samples_pa[s2, ])
    all_pairs[[length(all_pairs) + 1]] <- data.frame(
      sample1     = s1, sample2 = s2,
      jaccard     = j_score,
      genus_combo = paste(pmin(m1$Genus, m2$Genus),
                          pmax(m1$Genus, m2$Genus), sep = " + "),
      Season      = m1$Season,
      Aquifer     = m1$Aquifer,
      Source      = paste(sort(c(m1$Source, m2$Source)), collapse = "_"),
      stringsAsFactors = FALSE
    )
  }
}

lm_df <- bind_rows(all_pairs) %>% filter(!is.na(jaccard))

# Simplify Source to: pure_pure, co_co, mixed (one pure one co)
lm_df$Source_type <- case_when(
  lm_df$Source == "co_co"     ~ "co_co",
  lm_df$Source == "pure_pure" ~ "pure_pure",
  TRUE                        ~ "mixed"
)

cat("Pairs for linear model:", nrow(lm_df), "\n")
cat("Source type breakdown:\n")
print(table(lm_df$Source_type))

# Only keep genus combos with >= 3 pairs for the model
combo_counts <- lm_df %>% count(genus_combo) %>% filter(n >= 3)
lm_df_filtered <- lm_df %>% filter(genus_combo %in% combo_counts$genus_combo)

cat("\nGenus combos with >= 3 pairs:", nrow(combo_counts), "\n")

# Fit linear model
lm_df_filtered$genus_combo  <- as.factor(lm_df_filtered$genus_combo)
lm_df_filtered$Season       <- as.factor(lm_df_filtered$Season)
lm_df_filtered$Aquifer      <- as.factor(lm_df_filtered$Aquifer)
lm_df_filtered$Source_type  <- as.factor(lm_df_filtered$Source_type)

lm_fit <- lm(jaccard ~ genus_combo + Season + Aquifer + Source_type,
             data = lm_df_filtered)

cat("\nLinear model results:\n")
lm_summary <- summary(lm_fit)
print(lm_summary)

# Extract and save significant predictors
lm_coef <- as.data.frame(lm_summary$coefficients)
lm_coef$term        <- rownames(lm_coef)
lm_coef$significant <- ifelse(lm_coef$`Pr(>|t|)` < 0.05,  "YES ***",
                              ifelse(lm_coef$`Pr(>|t|)` < 0.10,  "trend ~", "no"))
lm_coef <- lm_coef %>% arrange(`Pr(>|t|)`)

write.csv(lm_coef, "lm_complementarity_results.csv", row.names = FALSE)
cat("\nSaved lm_complementarity_results.csv\n")

cat("\nModel R² =", round(lm_summary$r.squared, 3),
    "| Adjusted R² =", round(lm_summary$adj.r.squared, 3), "\n")

# ANOVA on model terms to get overall factor significance
cat("\nANOVA on model terms:\n")
lm_anova <- anova(lm_fit)
print(lm_anova)
lm_anova_df <- as.data.frame(lm_anova)
lm_anova_df$term <- rownames(lm_anova_df)
lm_anova_df$significant <- ifelse(!is.na(lm_anova_df$`Pr(>F)`) &
                                    lm_anova_df$`Pr(>F)` < 0.05, "YES ***",
                                  ifelse(!is.na(lm_anova_df$`Pr(>F)`) &
                                           lm_anova_df$`Pr(>F)` < 0.10, "trend ~", "no"))
write.csv(lm_anova_df, "lm_anova_terms.csv", row.names = FALSE)
cat("Saved lm_anova_terms.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# PART 3 — PURE VS CO JACCARD WITHIN SAME GENUS + SITE + SEASON
# Are co-occurring pairs more functionally differentiated than pure pairs?
# Compare: Jaccard(co1, co2) vs Jaccard(pure1, pure2) for same genus/site/season
# ══════════════════════════════════════════════════════════════════════════════

# Split lm_df into pure_pure and co_co pairs
pure_pairs <- lm_df %>% filter(Source_type == "pure_pure")
co_pairs   <- lm_df %>% filter(Source_type == "co_co")

cat("Pure-pure pairs:", nrow(pure_pairs), "\n")
cat("Co-co pairs:    ", nrow(co_pairs),   "\n")

# Overall test: do co pairs have lower Jaccard than pure pairs?
wt_overall <- wilcox.test(co_pairs$jaccard, pure_pairs$jaccard,
                          alternative = "less", exact = FALSE)
cat("\nOverall: co_co Jaccard < pure_pure Jaccard?\n")
cat("  W =", wt_overall$statistic,
    "| p =", round(wt_overall$p.value, 4),
    ifelse(wt_overall$p.value < 0.05,
           "-> YES: co pairs significantly more complementary",
           "-> not significant"), "\n")

# Per-genus test for genera with enough pairs in both groups
genera_both <- intersect(
  unique(sub(" \\+ .*", "", pure_pairs$genus_combo[pure_pairs$genus_combo %like% "Pseudomonas"])),
  unique(sub(" \\+ .*", "", co_pairs$genus_combo[co_pairs$genus_combo %like% "Pseudomonas"]))
)

# Focus on Pseudomonas specifically as main genus of interest
ps_pure_pairs <- pure_pairs %>%
  filter(grepl("Pseudomonas", genus_combo))
ps_co_pairs   <- co_pairs %>%
  filter(grepl("Pseudomonas", genus_combo))

cat("\nPseudomonas-containing pairs:\n")
cat("  Pure-pure:", nrow(ps_pure_pairs), "| mean Jaccard:",
    round(mean(ps_pure_pairs$jaccard, na.rm = TRUE), 3), "\n")
cat("  Co-co:    ", nrow(ps_co_pairs),  "| mean Jaccard:",
    round(mean(ps_co_pairs$jaccard,  na.rm = TRUE), 3), "\n")

if (nrow(ps_pure_pairs) >= 3 && nrow(ps_co_pairs) >= 3) {
  wt_ps <- wilcox.test(ps_co_pairs$jaccard, ps_pure_pairs$jaccard,
                       alternative = "less", exact = FALSE)
  cat("  Wilcoxon (co < pure): W =", wt_ps$statistic,
      "| p =", round(wt_ps$p.value, 4),
      ifelse(wt_ps$p.value < 0.05,
             "-> significant complementarity in Pseudomonas co-cultures",
             "-> not significant"), "\n")
} else {
  cat("  Not enough pairs for Wilcoxon test\n")
}

# Summary table comparing pure vs co Jaccard by genus combo
comparison_df <- bind_rows(
  pure_pairs %>% group_by(genus_combo) %>%
    summarise(n = n(), mean_jaccard = round(mean(jaccard, na.rm=TRUE), 3),
              source_type = "pure_pure", .groups = "drop"),
  co_pairs %>% group_by(genus_combo) %>%
    summarise(n = n(), mean_jaccard = round(mean(jaccard, na.rm=TRUE), 3),
              source_type = "co_co", .groups = "drop")
) %>%
  pivot_wider(names_from = source_type,
              values_from = c(n, mean_jaccard)) %>%
  filter(!is.na(mean_jaccard_pure_pure) & !is.na(mean_jaccard_co_co)) %>%
  mutate(delta_jaccard = round(mean_jaccard_co_co - mean_jaccard_pure_pure, 3),
         more_complementary = ifelse(delta_jaccard < 0, "co more complementary",
                                     "pure more complementary")) %>%
  arrange(delta_jaccard)

cat("\nPure vs co Jaccard comparison by genus combo:\n")
print(comparison_df)
write.csv(comparison_df, "pure_vs_co_jaccard.csv", row.names = FALSE)
cat("Saved pure_vs_co_jaccard.csv\n")

cat("Output files:\n")
cat("  rarefaction_robustness.csv     — sampling bias check\n")
cat("  lm_complementarity_results.csv — linear model coefficients\n")
cat("  lm_anova_terms.csv             — ANOVA on model terms\n")
cat("  pure_vs_co_jaccard.csv         — pure vs co comparison by genus\n")


# ══════════════════════════════════════════════════════════════════════════════
# PART 4 — PSEUDOMONAS-SPECIFIC RAREFACTION
# Are Season/Aquifer differences within Pseudomonas robust to unequal sampling?
# Subsamples to equal n per Season x Aquifer cell using only Pseudomonas samples
# ══════════════════════════════════════════════════════════════════════════════

ps_samples <- rownames(meta_df)[meta_df$Genus == "Pseudomonas"]
meta_ps    <- meta_df[ps_samples, ]

cat("Pseudomonas group sizes (Season x Aquifer):\n")
ps_table <- table(meta_ps$Season, meta_ps$Aquifer)
print(ps_table)
ps_min_n <- min(ps_table)
cat("Subsampling to n =", ps_min_n, "per group\n")

if (ps_min_n < 3) {
  cat("WARNING: minimum group size is", ps_min_n,
      "— rarefaction may be unreliable. Interpret with caution.\n")
}

ps_rarefaction <- list()

for (lvl in names(levels)) {
  cat("\nLevel:", lvl, "\n")
  season_p  <- numeric(n_iter)
  aquifer_p <- numeric(n_iter)
  
  for (i in seq_len(n_iter)) {
    sub_idx <- meta_ps %>%
      mutate(idx = match(rownames(meta_ps), rownames(meta_df))) %>%
      group_by(Season, Aquifer) %>%
      slice_sample(n = ps_min_n) %>%
      pull(sample)
    
    sub_meta <- meta_ps[sub_idx, ]
    sub_mat  <- levels[[lvl]][sub_idx, ]
    d        <- dist(sub_mat, method = "euclidean")
    
    res <- suppressMessages(
      adonis2(d ~ Season + Aquifer, data = sub_meta,
              permutations = 99, by = "margin")
    )
    season_p[i]  <- res$`Pr(>F)`[1]
    aquifer_p[i] <- res$`Pr(>F)`[2]
  }
  
  season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
  aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)
  
  cat("  Season significant in",  season_sig,  "% of iterations\n")
  cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")
  
  ps_rarefaction[[lvl]] <- data.frame(
    level               = lvl,
    genus               = "Pseudomonas",
    factor              = c("Season", "Aquifer"),
    pct_significant     = c(season_sig, aquifer_sig),
    robust              = c(season_sig  > 95, aquifer_sig > 95),
    n_iter              = n_iter,
    subsample_per_group = ps_min_n,
    total_ps_samples    = nrow(meta_ps)
  )
}

ps_rarefaction_df <- bind_rows(ps_rarefaction)
print(ps_rarefaction_df)
write.csv(ps_rarefaction_df, "rarefaction_pseudomonas.csv", row.names = FALSE)
cat("\nSaved rarefaction_pseudomonas.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# PART 5 — GENUS-STRATIFIED RAREFACTION (all genera)
# Most powerful check: subsample to equal genus representation per group
# For each Season x Aquifer cell, keep the same number of samples PER GENUS
# This directly controls for unequal genus representation across conditions
# ══════════════════════════════════════════════════════════════════════════════
cat("Controls for unequal genus representation across Season x Aquifer\n")

# 1. Present in both aquifers (ignoring season)
genus_aquifer <- meta_df %>%
  group_by(Genus, Aquifer) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Genus) %>%
  summarise(n_aquifers = n_distinct(Aquifer),
            min_n      = min(n),
            .groups = "drop") %>%
  filter(n_aquifers == 2)

# 2. Present in both seasons (ignoring aquifer)
genus_season <- meta_df %>%
  group_by(Genus, Season) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Genus) %>%
  summarise(n_seasons = n_distinct(Season),
            min_n     = min(n),
            .groups = "drop") %>%
  filter(n_seasons == 2)

# 3. Present in all Season x Aquifer combinations
genus_full <- meta_df %>%
  group_by(Genus, Season, Aquifer) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Genus) %>%
  summarise(n_conditions = n_distinct(paste(Season, Aquifer)),
            min_n        = min(n),
            .groups = "drop") %>%
  filter(n_conditions == 4)


run_rarefaction_strict <- function(meta_df, levels, genera_df, label,
                                   n_iter = 999,
                                   min_n_threshold = 3) {
  
  if (nrow(genera_df) == 0) {
    cat("\nNo genera for:", label, "\n")
    return(NULL)
  }
  
  genera_to_use <- genera_df$Genus
  
  cat("\n══════════════════════════════\n")
  cat("Constraint:", label, "\n")
  
  # Step 1 — restrict dataset
  meta_sub <- meta_df %>%
    filter(Genus %in% genera_to_use)
  
  # Step 2 — counts per cell
  cell_counts <- meta_sub %>%
    group_by(Genus, Season, Aquifer) %>%
    summarise(n = n(), .groups = "drop")
  
  # Step 3 — enforce minimum sample size per cell
  valid_cells <- cell_counts %>%
    filter(n >= min_n_threshold)
  
  # Step 4 — recompute valid genera
  valid_genera <- valid_cells %>%
    group_by(Genus) %>%
    summarise(
      n_cells = n_distinct(paste(Season, Aquifer)),
      min_n   = min(n),
      .groups = "drop"
    )
  
  # Constraint-specific filtering
  if (label == "Both aquifers") {
    valid_genera <- valid_genera %>% filter(n_cells >= 2)
  } else if (label == "Both seasons") {
    valid_genera <- valid_genera %>% filter(n_cells >= 2)
  } else if (label == "Both aquifers + seasons") {
    valid_genera <- valid_genera %>% filter(n_cells == 4)
  }
  
  if (nrow(valid_genera) == 0) {
    cat("No valid genera after filtering (threshold =", min_n_threshold, ").\n")
    return(NULL)
  }
  
  # Step 5 — safe sampling depth
  n_per_cell <- min(valid_genera$min_n)
  
  cat("Genera used:", paste(valid_genera$Genus, collapse = ", "), "\n")
  cat("Subsampling per cell:", n_per_cell, "\n")
  
  # Final dataset
  meta_final <- meta_sub %>%
    filter(Genus %in% valid_genera$Genus)
  
  results <- list()
  
  for (lvl in names(levels)) {
    
    season_p  <- rep(NA, n_iter)
    aquifer_p <- rep(NA, n_iter)
    
    for (i in seq_len(n_iter)) {
      
      sub_samples <- meta_final %>%
        group_by(Genus, Season, Aquifer) %>%
        filter(n() >= n_per_cell) %>%
        slice_sample(n = n_per_cell) %>%
        pull(sample)
      
      # Minimum total sample size safeguard
      if (length(unique(sub_samples)) < 6) next
      
      sub_meta <- meta_df[sub_samples, ]
      sub_mat  <- levels[[lvl]][sub_samples, ]
      
      d <- dist(sub_mat, method = "euclidean")
      
      res <- tryCatch(
        adonis2(d ~ Season + Aquifer,
                data = sub_meta,
                permutations = 99,
                by = "margin"),
        error = function(e) NULL
      )
      
      if (is.null(res)) next
      
      season_p[i]  <- res$`Pr(>F)`[1]
      aquifer_p[i] <- res$`Pr(>F)`[2]
    }
    
    valid_iter <- sum(!is.na(season_p) & !is.na(aquifer_p))
    
    season_sig  <- round(mean(season_p  < 0.05, na.rm = TRUE) * 100, 1)
    aquifer_sig <- round(mean(aquifer_p < 0.05, na.rm = TRUE) * 100, 1)
    
    cat("  Valid iterations:", valid_iter, "/", n_iter, "\n")
    cat("  Season significant in",  season_sig,  "% of iterations\n")
    cat("  Aquifer significant in", aquifer_sig, "% of iterations\n")
    
    results[[lvl]] <- data.frame(
      constraint         = label,
      level              = lvl,
      factor             = c("Season", "Aquifer"),
      pct_significant    = c(season_sig, aquifer_sig),
      robust             = c(season_sig > 95, aquifer_sig > 95),
      valid_iterations   = valid_iter,
      subsample_per_cell = n_per_cell,
      genera_used        = paste(valid_genera$Genus, collapse = ", ")
    )
  }
  
  bind_rows(results)
}


res_aquifer <- run_rarefaction_strict(meta_df, levels, genus_aquifer,
                               "Both aquifers")

res_season  <- run_rarefaction_strict(meta_df, levels, genus_season,
                               "Both seasons")

res_full    <- run_rarefaction_strict(meta_df, levels, genus_full,
                               "Both aquifers + seasons")


final_df <- bind_rows(res_aquifer, res_season, res_full)

print(final_df)
write.csv(final_df, "progressive_constraints_rarefaction.csv",
          row.names = FALSE)


permanova_final <- adonis2(d ~ Season + Aquifer + Genus, data = sub_meta, by = "margin")
permanova_final


# PERMANOVA analysis revealed that community composition was strongly structured by Genus identity (R² = 0.69, p = 0.001), whereas neither Season nor Aquifer had a significant effect on beta diversity.






