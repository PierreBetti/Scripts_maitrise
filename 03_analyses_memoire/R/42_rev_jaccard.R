# ==============================================================================
#  42_rev_jaccard.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 42_rev_jaccard.R\n------------------------------------------------------------------\n")

exiger("42_rev_jaccard.R", "01_data.R", c("meta_df", "count_mat", "pa_mat"))
set.seed(SEED)

.res42 <- list()


# ==============================================================================
#  DISTANCES DE JACCARD ET D'AITCHISON
# ==============================================================================

ech_jaccard <- intersect(rownames(pa_mat), rownames(count_mat))
d_jaccard   <- vegdist(pa_mat[ech_jaccard, ], method = "jaccard", binary = TRUE)
d_aitchison <- dist(count_mat[ech_jaccard, ])

note_effectif("rev42_genomes", length(ech_jaccard), "genomes avec presence/absence des KO")
cat("Genomes :", length(ech_jaccard), "\n")


# ==============================================================================
#  PERMANOVA PRINCIPALE SUR LES DEUX DISTANCES
# ==============================================================================

.res42$permanova <- bind_rows(
  permanova_revision(d_aitchison, meta_df, "Aitchison (CLR)", "KO"),
  permanova_revision(d_jaccard,   meta_df, "Jaccard (presence/absence)", "KO"))
print(.res42$permanova, row.names = FALSE)


# ==============================================================================
#  CONCORDANCE DES DEUX DISTANCES
# ==============================================================================

set.seed(SEED)
mt <- mantel(d_aitchison, d_jaccard, method = "spearman", permutations = N_PERM)

.res42$mantel <- data.frame(
  test      = "Mantel (Spearman) Aitchison contre Jaccard",
  n_genomes = length(ech_jaccard),
  r         = round(mt$statistic, 3),
  p         = mt$signif,
  stringsAsFactors = FALSE)
print(.res42$mantel, row.names = FALSE)

write.csv(.res42$permanova, "rev_jaccard_permanova.csv", row.names = FALSE)
write.csv(.res42$mantel,    "rev_jaccard_mantel.csv",    row.names = FALSE)

cat("\n42_rev_jaccard : termine.\n")
