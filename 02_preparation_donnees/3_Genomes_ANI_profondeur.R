# 3_Genomes_ANI_profondeur.R

library(data.table)

# ==============================================================================
# PATHS
# ==============================================================================
dir_assemblages  <- file.path("..", "données génétiques")
dir_bins_serveur <- file.path(dir_assemblages, "bins_serveur")
dir_checkm       <- file.path("data", "checkm2")
dir_genomes      <- file.path(tempdir(), "genomes_skani")

dossier_ronde <- c(V1 = file.path(dir_assemblages, "assemblies v1"),
                   V2 = file.path(dir_assemblages, "assemblies v2", "assemblies2"))
dossier_secours <- c(V1 = file.path(dir_assemblages, "co_occuring_genomes_PB_2026",
                                    "before_binning", "V1_AssembliesFasta"),
                     V2 = file.path(dir_assemblages, "co_occuring_genomes_PB_2026",
                                    "before_binning", "V2_AssembliesFasta"))

sortie_genomes <- file.path("data", "genomes_sequences_profondeur.csv")
sortie_paires  <- file.path("data", "genomes_paires_ANI_skani.csv")

SKANI   <- Sys.which("skani")
N_FILS  <- 4
SEUIL_COMPLETUDE    <- 90
SEUIL_CONTAMINATION <- 5

if (!nzchar(SKANI))
  stop("skani introuvable. Installer avec : conda create -n skani -c conda-forge -c bioconda skani, ",
       "puis ajouter son dossier bin au PATH avec Sys.setenv().")
if (!dir.exists(dir_assemblages))
  stop("Dossier des assemblages introuvable : ", normalizePath(dir_assemblages, mustWork = FALSE))
dir.create(dir_genomes, showWarnings = FALSE, recursive = TRUE)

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
# SEQUENCES ET PROFONDEUR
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
profondeur_ponderee <- function(longueur, couverture) round(sum(longueur * couverture) / sum(longueur), 1)

genomes$source_sequence     <- NA_character_
genomes$source_profondeur   <- NA_character_
genomes$taille_reconstruite <- NA_real_
genomes$profondeur_x        <- NA_real_
genomes$fasta               <- NA_character_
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
  sortie <- file.path(dir_genomes, paste0(genomes$id[i], ".fa"))
  writeLines(paste0(">", ctg, "\n", seqs[ctg]), sortie)
  genomes$fasta[i] <- sortie
  genomes$taille_reconstruite[i] <- sum(nchar(seqs[ctg]))

  prof_serveur <- file.path(dir_bins_serveur, r, paste0(b, ".depth.txt"))
  info_flye    <- file.path(dossier_ronde[[r]], b, "assembly_info.txt")
  if (non_vide(prof_serveur)) {
    p <- read.delim(prof_serveur, check.names = FALSE)
    p <- p[p$contigName %in% ctg, ]
    if (nrow(p) > 0) {
      genomes$profondeur_x[i]      <- profondeur_ponderee(p$contigLen, p$totalAvgDepth)
      genomes$source_profondeur[i] <- "jgi_summarize_bam_contig_depths"
    }
  } else if (non_vide(info_flye)) {
    p <- read.delim(info_flye, check.names = FALSE)
    p <- p[p[["#seq_name"]] %in% ctg, ]
    if (nrow(p) > 0) {
      genomes$profondeur_x[i]      <- profondeur_ponderee(p$length, p[["cov."]])
      genomes$source_profondeur[i] <- "Flye assembly_info.txt"
    }
  }
}

manquants <- genomes$id[is.na(genomes$fasta)]
cat("Genomes avec sequence :", sum(!is.na(genomes$fasta)), "sur", nrow(genomes), "\n")
if (length(manquants) > 0) cat("Sequences manquantes :", paste(manquants, collapse = ", "), "\n")

# ==============================================================================
# ANI (SKANI)
# ==============================================================================
ok    <- genomes[!is.na(genomes$fasta), ]
liste <- file.path(dir_genomes, "liste.txt")
brut  <- file.path(dir_genomes, "skani_triangle.tsv")
writeLines(ok$fasta, liste)
code <- system2(SKANI, c("triangle", "-E", "-l", shQuote(liste), "-t", N_FILS, "-o", shQuote(brut)),
                stdout = FALSE, stderr = FALSE)
if (code != 0 || !non_vide(brut)) stop("skani a echoue (code ", code, ").")

e     <- read.delim(brut, check.names = FALSE)
id_de <- setNames(ok$id, ok$fasta)
paires <- data.frame(genome_A   = id_de[e$Ref_file],
                     genome_B   = id_de[e$Query_file],
                     ANI        = e$ANI,
                     fraction_A = e$Align_fraction_ref / 100,
                     fraction_B = e$Align_fraction_query / 100,
                     stringsAsFactors = FALSE)
paires <- paires[order(-paires$ANI), ]
cat("Paires avec ANI calculee :", nrow(paires), "\n")

# ==============================================================================
# EXPORT
# ==============================================================================
write.csv(genomes[, c("id", "ronde", "mode", "nom", "barcode", "source_sequence",
                      "taille_reconstruite", "source_profondeur", "profondeur_x")],
          sortie_genomes, row.names = FALSE)
write.csv(paires, sortie_paires, row.names = FALSE)
cat("Ecrit :", sortie_genomes, "et", sortie_paires, "\n")
cat("skani :", system2(SKANI, "--version", stdout = TRUE), "\n")
