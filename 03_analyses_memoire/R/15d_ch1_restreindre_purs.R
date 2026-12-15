# ==============================================================================
#  15d_ch1_restreindre_purs.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 15d_ch1_restreindre_purs.R\n------------------------------------------------------------------\n")

exiger("15d_ch1_restreindre_purs.R", "14_ch1_kegg.R",
       c("combined_clr", "meta_combined", "d_combined"))

# -- Copie des objets complets -------------------------------------------------
combined_clr_tous <- combined_clr
meta_combined_tous <- meta_combined
d_combined_tous    <- d_combined

# -- Restriction --------------------------------------------------------------
garder <- meta_combined$sample[
  meta_combined$Dataset == "KEGG" |
  (meta_combined$Dataset == "Mine" & meta_combined$Source == "pure")]
garder <- intersect(garder, rownames(combined_clr))

cat("\nAvant restriction :\n")
print(table(meta_combined_tous$Dataset, meta_combined_tous$Source))

combined_clr  <- combined_clr_tous[garder, , drop = FALSE]
meta_combined <- meta_combined_tous[garder, ]
d_combined    <- dist(combined_clr, method = "euclidean")
d             <- d_combined

cat("\nApres restriction :\n")
print(table(meta_combined$Dataset, meta_combined$Habitat))

note_effectif("jeu_purs_total",  nrow(meta_combined), "isolats purs + references")
note_effectif("jeu_purs_mine",   sum(meta_combined$Dataset == "Mine"), "texte : 12")
note_effectif("jeu_purs_kegg",   sum(meta_combined$Dataset == "KEGG"), "texte : 113")

# -- Effectifs par espèce ------------------------------------------------------
cat("\n-- Effectifs par espece (isolats purs de cette etude vs KEGG) --\n")
tab_sp <- table(meta_combined$Species, meta_combined$Dataset)
tab_sp <- tab_sp[rowSums(tab_sp) > 0, , drop = FALSE]
print(tab_sp)

df_sp <- as.data.frame.matrix(tab_sp)
df_sp$Espece <- rownames(df_sp)
df_sp <- df_sp[order(-df_sp$Mine), c("Espece", setdiff(names(df_sp), "Espece"))]
write.csv(df_sp, "ch1_effectifs_espece_purs.csv", row.names = FALSE)

# -- Espèces retenues ----------------------------------------------------------
MIN_PAR_COTE <- 3
ESPECES_INTRA <- rownames(tab_sp)[
  tab_sp[, "Mine"] >= MIN_PAR_COTE & tab_sp[, "KEGG"] >= MIN_PAR_COTE]

cat("\nEspeces retenues pour les analyses intraespece (>=", MIN_PAR_COTE,
    "genomes de chaque cote) :\n")
if (length(ESPECES_INTRA) == 0) {
  cat("  aucune\n")
} else {
  for (sp in ESPECES_INTRA)
    cat("  ", sp, " : ", tab_sp[sp, "Mine"], " purs vs ",
        tab_sp[sp, "KEGG"], " references\n", sep = "")
}

ecartees <- setdiff(rownames(tab_sp)[tab_sp[, "Mine"] > 0], ESPECES_INTRA)
if (length(ecartees) > 0) {
  cat("\nEcartees faute d'effectif :\n")
  for (sp in ecartees)
    cat("  ", sp, " : ", tab_sp[sp, "Mine"], " purs vs ",
        tab_sp[sp, "KEGG"], " references\n", sep = "")
}

note_effectif("especes_intraespece", paste(ESPECES_INTRA, collapse = " | "),
              "especes portant les analyses intraespece")

cat("\n15d_ch1_restreindre_purs : termine.\n")
