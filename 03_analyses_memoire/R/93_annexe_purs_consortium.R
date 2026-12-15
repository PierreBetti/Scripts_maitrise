# ==============================================================================
#  93_annexe_purs_consortium.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 93_annexe_purs_consortium.R\n------------------------------------------------------------------\n")

lire <- function(f) {
  chemin <- file.path(DIR_TAB, f)
  if (!file.exists(chemin)) { cat("MANQUANT :", f, "\n"); return(NULL) }
  read.csv(chemin, row.names = 1, check.names = FALSE)
}

# -- PERMANOVA -----------------------------------------------------------------
p1 <- lire("ch1_permanova_pur_vs_consortium.csv")
p2 <- lire("ch1_permanova_completude_source.csv")
p3 <- lire("ch1_permanova_version_source.csv")

ligne_permanova <- function(tab, modele) {
  if (is.null(tab)) return(NULL)
  data.frame(
    Analyse     = "PERMANOVA sur les 46 Pseudomonas",
    Modele      = modele,
    Statistique = "R2 du mode d'obtention",
    Valeur      = sprintf("%.4f", tab["Source", "R2"]),
    p           = sprintf("%.3f", tab["Source", "Pr(>F)"]),
    stringsAsFactors = FALSE)
}

# -- Qualité et richesse -------------------------------------------------------
cg <- lire("ch1_completude_par_genome.csv")
ligne_qualite <- function(champ, libelle, dec = 2) {
  if (is.null(cg)) return(NULL)
  d <- cg[cg$Genus == "Pseudomonas", ]
  a <- d[[champ]][d$Source == "pure"]; b <- d[[champ]][d$Source == "co"]
  p <- suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value)
  data.frame(
    Analyse     = "Qualite et contenu des genomes",
    Modele      = sprintf("purs (n = %d) contre consortium (n = %d)", length(a), length(b)),
    Statistique = libelle,
    Valeur      = sprintf(paste0("%.", dec, "f contre %.", dec, "f"), mean(a), mean(b)),
    p           = sprintf("%.3f", p),
    stringsAsFactors = FALSE)
}

# -- Origine des orthologues excédentaires ----------------------------------
ex <- lire("ch1_origine_KO_exces.csv")
ligne_partage <- function() {
  if (is.null(ex)) return(NULL)
  p <- suppressWarnings(wilcox.test(ex$part_partenaire, ex$part_nulle,
                                    paired = TRUE, exact = FALSE)$p.value)
  rbind(
    data.frame(
      Analyse     = "Origine des orthologues excedentaires",
      Modele      = sprintf("%d genomes de Pseudomonas en consortium", nrow(ex)),
      Statistique = "Orthologues absents de tous les isolats purs",
      Valeur      = sprintf("%.0f en moyenne", mean(ex$n_exces)),
      p           = "",
      stringsAsFactors = FALSE),
    data.frame(
      Analyse     = "Origine des orthologues excedentaires",
      Modele      = sprintf("%d genomes de Pseudomonas en consortium", nrow(ex)),
      Statistique = "Part partagee avec le partenaire contre attendu nul",
      Valeur      = sprintf("%.3f contre %.3f", mean(ex$part_partenaire),
                            mean(ex$part_nulle)),
      p           = sprintf("%.5f", p),
      stringsAsFactors = FALSE))
}

tableau_purs_co <- rbind(
  ligne_permanova(p1, "Espece + Source"),
  ligne_permanova(p2, "Espece + Completude + Source"),
  ligne_permanova(p3, "Espece + Ronde de sequencage + Source"),
  ligne_qualite("Completude",    "Completude moyenne (%)"),
  ligne_qualite("Contamination", "Contamination moyenne (%)"),
  ligne_qualite("richesse",      "Orthologues distincts detectes", 0),
  ligne_partage()
)

print(tableau_purs_co, row.names = FALSE)
write.csv(tableau_purs_co, file.path(DIR_TAB, "ch1_annexe_purs_consortium.csv"), row.names = FALSE)
cat("\nEcrit :", file.path(DIR_TAB, "ch1_annexe_purs_consortium.csv"), "\n")

cat("\n93_annexe_purs_consortium : termine.\n")
