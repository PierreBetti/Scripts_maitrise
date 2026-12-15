# ==============================================================================
#  15_ch1_test_source.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n")
cat(" 15_ch1_test_source : isolats purs vs genomes en consortium\n")
cat("------------------------------------------------------------------\n")

stopifnot(exists("combined_clr"), exists("meta_combined"))
set.seed(SEED)

meta_mine <- meta_combined[meta_combined$Dataset == "Mine", ]
clr_mine  <- combined_clr[meta_mine$sample, , drop = FALSE]


# ==============================================================================
#  (0) EFFECTIFS PAR ESPÈCE ET PAR SOURCE
# ==============================================================================

cat("\n-- (0) Effectifs Pseudomonas par espece et par source --\n")
tab_esp_src <- table(meta_mine$Species, meta_mine$Source)
print(tab_esp_src)

df_esp_src <- as.data.frame.matrix(tab_esp_src)
df_esp_src$Espece <- rownames(df_esp_src)
df_esp_src <- df_esp_src[, c("Espece", setdiff(names(df_esp_src), "Espece"))]
write.csv(df_esp_src, "ch1_effectifs_espece_source.csv", row.names = FALSE)

tab_esp_aq <- table(meta_mine$Species, meta_mine$Aquifer)
print(tab_esp_aq)
df_esp_aq <- as.data.frame.matrix(tab_esp_aq)
df_esp_aq <- data.frame(Espece = rownames(df_esp_aq), df_esp_aq,
                        check.names = FALSE, row.names = NULL)
write.csv(df_esp_aq, "ch1_especes_par_aquifere.csv", row.names = FALSE)

for (sp in c("Pseudomonas putida", "Pseudomonas fluorescens")) {
  if (sp %in% rownames(tab_esp_src)) {
    note_effectif(paste0(gsub(" ", "_", sp), "_purs"),
                  ifelse("pure" %in% colnames(tab_esp_src),
                         tab_esp_src[sp, "pure"], 0),
                  "genomes purs disponibles")
    note_effectif(paste0(gsub(" ", "_", sp), "_consortium"),
                  ifelse("co" %in% colnames(tab_esp_src),
                         tab_esp_src[sp, "co"], 0),
                  "genomes en consortium")
  }
}


# ==============================================================================
#  (1) PERMANOVA SPECIES + SOURCE
# ==============================================================================

cat("\n-- (1) PERMANOVA : Species + Source (46 genomes de cette etude) --\n")

d_mine <- dist(clr_mine, method = "euclidean")

bd_src <- betadisper(d_mine, factor(meta_mine$Source))
pt_src <- permutest(bd_src, permutations = N_PERM)
p_bd   <- pt_src$tab$`Pr(>F)`[1]
cat("Betadisper [Source] : p =", round(p_bd, 4),
    ifelse(p_bd > 0.05, "(respecte)", "(VIOLE)"), "\n\n")
noter_betadisper("Purs vs consortium (46 genomes)", "KO", "Source", p_bd, 2)

cat("Distance moyenne au centroide par source :\n")
print(tapply(bd_src$distances, meta_mine$Source, function(x)
  c(moyenne = round(mean(x), 2), ecart_type = round(sd(x), 2))))

perm_src <- adonis2(d_mine ~ Species + Source,
                    data         = meta_mine,
                    permutations = N_PERM,
                    by           = "margin")
cat("\n")
print(perm_src)
write.csv(as.data.frame(perm_src), "ch1_permanova_pur_vs_consortium.csv")

r2_src <- as.data.frame(perm_src)["Source", "R2"]
p_src  <- as.data.frame(perm_src)["Source", "Pr(>F)"]
note_effectif("R2_Source", round(r2_src, 4), "effet marginal purs vs consortium")
note_effectif("p_Source",  p_src,            "seuil de decision : 0,05")

cat("\n>>> Source : p =", p_src, ", R2 =", round(r2_src, 4), "\n")

# -- Hotelling T2 --------------------------------------------------------------
if (!is.na(p_bd) && p_bd <= 0.05) {
  cat("\n-- Betadisper viole : test T2 de Hotelling sur coordonnees PCoA --\n")
  ht_src <- run_hotelling_ch2(clr_mine, meta_mine, "Source", "KO")
  print(ht_src)
  if (!is.null(ht_src)) {
    write.csv(ht_src, "ch1_hotelling_pur_vs_consortium.csv", row.names = FALSE)
  }
}


# ==============================================================================
#  (2) ISOLATS PURS SEULS
# ==============================================================================

cat("\n-- (2) Sensibilite : habitat sur isolats purs seuls + KEGG --\n")

keep_pur <- meta_combined$sample[
  (meta_combined$Dataset == "Mine" & meta_combined$Source == "pure") |
   meta_combined$Dataset == "KEGG"]
keep_pur <- intersect(keep_pur, rownames(combined_clr))

meta_pur <- meta_combined[keep_pur, ]
cat("Sous-ensemble :", nrow(meta_pur), "genomes\n")
print(table(meta_pur$Dataset, meta_pur$Habitat))

if (sum(meta_pur$Dataset == "Mine") >= 5) {
  d_pur <- dist(combined_clr[keep_pur, , drop = FALSE], method = "euclidean")

  perm_pur <- adonis2(d_pur ~ Species + Habitat,
                      data         = meta_pur,
                      permutations = N_PERM,
                      by           = "margin")
  print(perm_pur)
  write.csv(as.data.frame(perm_pur), "ch1_permanova_habitat_purs_seuls.csv")

  note_effectif("R2_Habitat_purs_seuls",
                round(as.data.frame(perm_pur)["Habitat", "R2"], 4),
                "a comparer au R2 = 0,016 du texte (purs + consortium)")
} else {
  cat("Moins de 5 isolats purs : test non conduit.\n")
}

cat("\n15_ch1_test_source : termine.\n")
