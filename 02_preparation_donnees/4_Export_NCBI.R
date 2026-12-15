# 4_Export_NCBI.R

library(data.table)

# ==============================================================================
# PATHS
# ==============================================================================
dir_assemblages  <- file.path("..", "données génétiques")
dir_bins_serveur <- file.path(dir_assemblages, "bins_serveur")
dir_checkm       <- file.path("data", "checkm2")
dir_tables       <- file.path("03_analyses_memoire", "out", "tables")
dir_depot        <- file.path(dir_assemblages, "NCBI_depot")
dir_fsa          <- file.path(dir_depot, "genomes")

dossier_ronde <- c(V1 = file.path(dir_assemblages, "assemblies v1"),
                   V2 = file.path(dir_assemblages, "assemblies v2", "assemblies2"))
dossier_secours <- c(V1 = file.path(dir_assemblages, "co_occuring_genomes_PB_2026",
                                    "before_binning", "V1_AssembliesFasta"),
                     V2 = file.path(dir_assemblages, "co_occuring_genomes_PB_2026",
                                    "before_binning", "V2_AssembliesFasta"))

sortie_tableau <- file.path(dir_depot, "genomes_NCBI.csv")

SEUIL_COMPLETUDE    <- 90
SEUIL_CONTAMINATION <- 5
LONGUEUR_MIN        <- 200
LARGEUR_LIGNE       <- 80

GPS <- c("Rigaud"       = "45.480278 N 74.260417 W",
         "Saint-Lazare" = "45.384750 N 74.197139 W")

if (!dir.exists(dir_assemblages))
  stop("Dossier des assemblages introuvable : ", normalizePath(dir_assemblages, mustWork = FALSE))
for (f in c("annexe_genomes.csv", "ch1_annexe_taxonomie.csv"))
  if (!file.exists(file.path(dir_tables, f)))
    stop("Fichier absent : ", f, ". Lancer master.R avant ce script.")
dir.create(dir_fsa, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# GENOMES RETENUS (CHECKM2)
# ==============================================================================
lire_checkm <- function(fichier, ronde, mode) {
  d <- read.delim(file.path(dir_checkm, fichier), check.names = FALSE)
  d <- d[d$Completeness >= SEUIL_COMPLETUDE & d$Contamination < SEUIL_CONTAMINATION, ]
  data.frame(ronde = ronde, mode = mode, nom = d$Name, stringsAsFactors = FALSE)
}
genomes <- rbind(
  lire_checkm("quality_report_V1.tsv",            "V1", "pure"),
  lire_checkm("quality_report_V1_consortium.tsv", "V1", "co"),
  lire_checkm("quality_report_V2.tsv",            "V2", "pure"),
  lire_checkm("quality_report_V2_consortium.tsv", "V2", "co"))
genomes$barcode <- sprintf("barcode%02d", as.integer(sub("^barcode(\\d+).*$", "\\1", genomes$nom)))
genomes$id      <- paste(genomes$nom, genomes$ronde, sep = "_")
cat("Genomes retenus :", nrow(genomes), "\n")
stopifnot(nrow(genomes) == 150)

# ==============================================================================
# CONTIGS DE CHAQUE BIN (NOMS DE GENES KOFAMSCAN)
# ==============================================================================
contigs_bins <- list()
for (r in c("V1", "V2")) {
  g <- unique(fread(file.path("data", paste0(r, "_co_KOFAMSCAN_OUTPUT_PARSED.tsv")),
                    select = "Gene_name")$Gene_name)
  g   <- g[grepl("\\.fa_contig_\\d+_\\d+$", g)]
  bin <- sub("\\.fa_contig_\\d+_\\d+$", "", g)
  ctg <- sub("^.*\\.fa_(contig_\\d+)_\\d+$", "\\1", g)
  for (b in unique(bin)) contigs_bins[[paste(b, r, sep = "_")]] <- unique(ctg[bin == b])
}

# ==============================================================================
# FICHIERS FASTA (.fsa)
# ==============================================================================
lire_fasta <- function(f) {
  l   <- readLines(f, warn = FALSE)
  ent <- grep("^>", l)
  fin <- c(ent[-1] - 1, length(l))
  s   <- mapply(function(a, b) if (b > a) paste(l[(a + 1):b], collapse = "") else "", ent, fin)
  setNames(s, sub("^>(\\S+).*$", "\\1", l[ent]))
}
non_vide <- function(f) file.exists(f) && file.size(f) > 0
trouver_assemblage <- function(ronde, barcode) {
  f <- file.path(dossier_ronde[[ronde]], barcode, "assembly.fasta")
  if (non_vide(f)) return(f)
  for (alt in c(paste0(barcode, ".assembly.fasta"), paste0(barcode, ".fasta"))) {
    f2 <- file.path(dossier_secours[[ronde]], alt)
    if (non_vide(f2)) return(f2)
  }
  NA_character_
}
couper <- function(s) {
  debut <- seq(1, nchar(s), by = LARGEUR_LIGNE)
  paste(substring(s, debut, pmin(debut + LARGEUR_LIGNE - 1, nchar(s))), collapse = "\n")
}

genomes$fichier         <- NA_character_
genomes$source_sequence <- NA_character_
genomes$taille_pb       <- NA_real_
genomes$contigs         <- NA_integer_
genomes$contigs_retires <- NA_integer_
cache_asm <- list()

for (i in seq_len(nrow(genomes))) {
  r <- genomes$ronde[i]; b <- genomes$barcode[i]
  bin_serveur <- file.path(dir_bins_serveur, r, paste0(genomes$nom[i], ".fa"))

  if (non_vide(bin_serveur)) {
    seqs <- lire_fasta(bin_serveur); ctg <- names(seqs)
    genomes$source_sequence[i] <- "bin MetaBAT2 (serveur)"
  } else {
    f <- trouver_assemblage(r, b)
    if (is.na(f)) { message("Assemblage vide ou absent : ", genomes$id[i]); next }
    if (is.null(cache_asm[[f]])) cache_asm[[f]] <- lire_fasta(f)
    seqs <- cache_asm[[f]]
    ctg  <- if (genomes$mode[i] == "pure") names(seqs) else
              intersect(contigs_bins[[genomes$id[i]]], names(seqs))
    if (length(ctg) == 0) { message("Aucun contig : ", genomes$id[i]); next }
    genomes$source_sequence[i] <- if (genomes$mode[i] == "pure") "assemblage Flye" else
                                    "bin reconstruit (Flye + KofamScan)"
  }
  s <- gsub("^[Nn]+|[Nn]+$", "", seqs[ctg])
  garde <- nchar(s) >= LONGUEUR_MIN
  s <- s[garde]

  fichier <- file.path("genomes", paste0(genomes$id[i], ".fsa"))
  writeLines(paste0(">", names(s), "\n", vapply(s, couper, character(1))),
             file.path(dir_depot, fichier))
  genomes$fichier[i]         <- fichier
  genomes$taille_pb[i]       <- sum(nchar(s))
  genomes$contigs[i]         <- length(s)
  genomes$contigs_retires[i] <- sum(!garde)
}

manquants <- genomes$id[is.na(genomes$fichier)]
cat("Genomes ecrits :", sum(!is.na(genomes$fichier)), "sur", nrow(genomes), "\n")
if (length(manquants) > 0) cat("Genomes manquants :", paste(manquants, collapse = ", "), "\n")
cat("Contigs de moins de", LONGUEUR_MIN, "nt retires :", sum(genomes$contigs_retires, na.rm = TRUE), "\n")

# ==============================================================================
# TABLEAU POUR LES BIOSAMPLES
# ==============================================================================
annexe <- read.csv(file.path(dir_tables, "annexe_genomes.csv"), stringsAsFactors = FALSE)
taxo   <- read.csv(file.path(dir_tables, "ch1_annexe_taxonomie.csv"), stringsAsFactors = FALSE)
taxo$id <- sub("^barcode(\\d)_", "barcode0\\1_", taxo$Bin)

controle <- merge(genomes[, c("id", "taille_pb")], annexe[, c("id", "taille_reconstruite")], by = "id")
cat("Tailles identiques a annexe_genomes.csv :",
    sum(controle$taille_pb == controle$taille_reconstruite, na.rm = TRUE), "sur", nrow(controle), "\n")

tab <- merge(genomes, annexe[, c("id", "completude", "contamination", "n50_pb", "gc",
                                 "profondeur_x", "souche", "espece")], by = "id")
tab <- merge(tab, taxo[, c("id", "Genre", "Aquifere", "Saison", "Milieu")], by = "id", all.x = TRUE)

ncbi <- data.frame(
  isolat                = tab$id,
  fichier               = tab$fichier,
  organisme_suggere     = paste(tab$Genre, "sp."),
  genre                 = tab$Genre,
  type_depot            = ifelse(tab$mode == "pure", "isolat (MIGS cultured bacteria)",
                                 "génome de consortium (MIMAG, à confirmer avec le NCBI)"),
  ronde_sequencage      = tab$ronde,
  aquifere              = tab$Aquifere,
  saison                = ifelse(tab$Saison == "winter", "hiver",
                                 ifelse(tab$Saison == "summer", "été", tab$Saison)),
  milieu_culture        = tab$Milieu,
  collection_date       = "",
  geo_loc_name          = paste0("Canada: Quebec, ", tab$Aquifere),
  lat_lon               = unname(GPS[tab$Aquifere]),
  isolation_source      = paste0("groundwater, culture on ", tab$Milieu, " medium"),
  env_broad_scale       = "terrestrial biome [ENVO:00000446]",
  env_local_scale       = "aquifer [ENVO:00012408]",
  env_medium            = "groundwater [ENVO:01001004]",
  seq_methods           = "Oxford Nanopore",
  assembly_method       = "Flye 2.9.2",
  completude_checkm2    = tab$completude,
  contamination_checkm2 = tab$contamination,
  taille_pb             = tab$taille_pb,
  contigs               = tab$contigs,
  n50_pb                = tab$n50_pb,
  gc                    = tab$gc,
  profondeur_x          = tab$profondeur_x,
  souche_ANI            = tab$souche,
  espece_ANI            = tab$espece,
  source_sequence       = tab$source_sequence,
  stringsAsFactors      = FALSE)
ncbi <- ncbi[order(ncbi$ronde_sequencage, ncbi$type_depot, ncbi$isolat), ]
fwrite(ncbi, sortie_tableau, bom = TRUE)
cat("Tableau ->", sortie_tableau, "\n")

cat("\n4_Export_NCBI : termine.\n")
