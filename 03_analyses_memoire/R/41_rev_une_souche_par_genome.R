# ==============================================================================
#  41_rev_une_souche_par_genome.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 41_rev_une_souche_par_genome.R\n------------------------------------------------------------------\n")

exiger("41_rev_une_souche_par_genome.R", "01_data.R",
       c("meta_df", "cat_mat", "path_mat", "count_mat", "LEVELS_MAT"))
if (!file.exists(file.path(DIR_TAB, "annexe_genomes.csv")))
  stop("annexe_genomes.csv introuvable : lancer d'abord 40_annexe_genomes_ANI.Rmd", call. = FALSE)
set.seed(SEED)

.res41 <- list()

cle_genome <- function(barcode, version) {
  numero <- as.integer(sub("^barcode0*([0-9]+).*$", "\\1", barcode))
  bin    <- ifelse(grepl("^barcode[0-9]+\\.[0-9]+$", barcode),
                   sub("^.*\\.", "", barcode), "pur")
  paste(numero, bin, version, sep = "_")
}


# ==============================================================================
#  UN GÉNOME PAR SOUCHE
# ==============================================================================

souches <- read.csv(file.path(DIR_TAB, "annexe_genomes.csv"), stringsAsFactors = FALSE)
souches$cle <- cle_genome(sub("_V[0-9]+$", "", souches$id), sub("^.*_", "", souches$id))

champs <- str_split(meta_df$sample, "_")
genomes_souches <- data.frame(
  sample = meta_df$sample,
  cle    = cle_genome(sapply(champs, function(x) x[4]),
                      sapply(champs, function(x) x[5])),
  Genus  = meta_df$Genus,
  stringsAsFactors = FALSE)

if (anyDuplicated(souches$cle) > 0 || anyDuplicated(genomes_souches$cle) > 0)
  stop("Cle genome ambigue entre meta_df et annexe_genomes.csv", call. = FALSE)

genomes_souches <- merge(genomes_souches,
                         souches[, c("cle", "id", "souche", "espece",
                                     "completude", "contamination")],
                         by = "cle", all.x = TRUE)

sans_souche <- genomes_souches$sample[is.na(genomes_souches$souche)]
if (length(sans_souche) > 0)
  stop("Genomes sans souche dans annexe_genomes.csv : ",
       paste(sans_souche, collapse = ", "), call. = FALSE)

genomes_souches <- genomes_souches[order(genomes_souches$souche,
                                         -genomes_souches$completude,
                                         genomes_souches$contamination,
                                         genomes_souches$sample), ]
genomes_souches$retenu <- !duplicated(genomes_souches$souche)

ech_une_souche <- genomes_souches$sample[genomes_souches$retenu]
note_effectif("rev41_souches", length(ech_une_souche),
              "genomes retenus, un par souche ANI >= 99.9 %")
cat("Genomes :", nrow(genomes_souches),
    "| souches retenues :", length(ech_une_souche), "\n")


# ==============================================================================
#  PERMANOVA PRINCIPALE, TOUS LES GÉNOMES CONTRE UN PAR SOUCHE
# ==============================================================================

acc <- list()
for (niv in names(LEVELS_MAT)) {
  m <- LEVELS_MAT[[niv]]
  acc[[paste(niv, "tous")]]   <- permanova_revision(dist(m), meta_df,
                                                    "tous les genomes", niv)
  acc[[paste(niv, "souche")]] <- permanova_revision(dist(m[ech_une_souche, ]), meta_df,
                                                    "un genome par souche", niv)
}
.res41$permanova <- bind_rows(acc)
print(.res41$permanova, row.names = FALSE)

write.csv(.res41$permanova, "rev_une_souche_permanova.csv", row.names = FALSE)
write.csv(genomes_souches,  "rev_une_souche_genomes.csv",   row.names = FALSE)

cat("\n41_rev_une_souche_par_genome : termine.\n")
