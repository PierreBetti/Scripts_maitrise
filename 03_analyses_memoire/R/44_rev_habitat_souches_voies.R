# ==============================================================================
#  44_rev_habitat_souches_voies.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 44_rev_habitat_souches_voies.R\n------------------------------------------------------------------\n")

exiger("44_rev_habitat_souches_voies.R", "17_ch1_simper.R",
       c("meta_pur", "d_pur", "meta_aq_only", "d_aq", "path_mat_kegg",
         "simper_meta", "aq_only_samples"))
if (!file.exists(file.path(DIR_TAB, "annexe_genomes.csv")))
  stop("annexe_genomes.csv introuvable : lancer d'abord 40_annexe_genomes_ANI.Rmd", call. = FALSE)
set.seed(SEED)

.res44 <- list()

souches_annexe <- read.csv(file.path(DIR_TAB, "annexe_genomes.csv"), stringsAsFactors = FALSE)

souche_du_genome <- function(meta) {
  id <- sub("^.*_(barcode[0-9.]+(assembly)?_V[0-9])$", "\\1", rownames(meta))
  ifelse(meta$Dataset == "Mine",
         souches_annexe$souche[match(id, souches_annexe$id)],
         rownames(meta))
}

garder <- function(meta, un_par_souche) {
  if (!un_par_souche) return(rep(TRUE, nrow(meta)))
  meta$Dataset != "Mine" | !duplicated(meta$souche)
}


# ==============================================================================
#  EFFET D'HABITAT AVEC UN ISOLAT PAR SOUCHE
# ==============================================================================

meta_pur_s <- meta_pur
meta_pur_s$souche <- souche_du_genome(meta_pur_s)
meta_aq_s <- meta_aq_only
meta_aq_s$souche <- souche_du_genome(meta_aq_s)
D_pur <- as.matrix(d_pur)
D_aq  <- as.matrix(d_aq)

acc <- list()
for (un_par_souche in c(FALSE, TRUE)) {
  k_pur <- garder(meta_pur_s, un_par_souche)
  k_aq  <- garder(meta_aq_s,  un_par_souche)
  jeu   <- if (un_par_souche) "un isolat par souche" else "tous les isolats"

  r_habitat <- adonis2(as.dist(D_pur[k_pur, k_pur]) ~ Species + Habitat,
                       data = meta_pur_s[k_pur, ],
                       permutations = N_PERM, by = "margin")
  r_origine <- adonis2(as.dist(D_aq[k_aq, k_aq]) ~ Species + Dataset,
                       data = meta_aq_s[k_aq, ],
                       permutations = N_PERM, by = "margin")
  r_seule   <- adonis2(as.dist(D_aq[k_aq, k_aq]) ~ Dataset,
                       data = meta_aq_s[k_aq, ],
                       permutations = N_PERM, by = "margin")

  acc[[jeu]] <- data.frame(
    jeu    = jeu,
    modele = c("Espece + Habitat (125 genomes)", "Espece + Origine (aquifere)",
               "Origine seule (aquifere)"),
    n      = c(sum(k_pur), sum(k_aq), sum(k_aq)),
    R2     = round(c(r_habitat["Habitat", "R2"], r_origine["Dataset", "R2"],
                     r_seule["Dataset", "R2"]), 4),
    p      = c(r_habitat["Habitat", "Pr(>F)"], r_origine["Dataset", "Pr(>F)"],
               r_seule["Dataset", "Pr(>F)"]))
}
.res44$permanova <- do.call(rbind, acc)
print(.res44$permanova, row.names = FALSE)


# ==============================================================================
#  MODÈLES LINÉAIRES PAR VOIE (COMPLÉMENT À SIMPER)
# ==============================================================================

simper_aq  <- read.csv(file.path(DIR_TAB, "simper_dataset_aquiferonly_Mine_KEGG.csv"),
                       stringsAsFactors = FALSE)
voies_simper <- simper_aq$pathway[simper_aq$p < 0.05]

ech_aq <- intersect(aq_only_samples, rownames(path_mat_kegg))
X_voies <- path_mat_kegg[ech_aq, ]
X_voies <- X_voies[, apply(X_voies, 2, var) > 0]
meta_voies <- simper_meta[ech_aq, ]
meta_voies$souche <- souche_du_genome(meta_voies)
meta_voies$Mine   <- meta_voies$Dataset == "Mine"

acc <- list()
for (espece_controlee in c(FALSE, TRUE)) {
  for (un_par_souche in c(FALSE, TRUE)) {
    k  <- garder(meta_voies, un_par_souche)
    mk <- meta_voies[k, ]
    f0 <- if (espece_controlee) y ~ Species else y ~ 1
    f1 <- if (espece_controlee) y ~ Species + Mine else y ~ Mine

    F_voie <- p_voie <- setNames(numeric(ncol(X_voies)), colnames(X_voies))
    for (v in colnames(X_voies)) {
      mk$y <- X_voies[k, v]
      a <- anova(lm(f0, data = mk), lm(f1, data = mk))
      F_voie[v] <- a$F[2]
      p_voie[v] <- a$`Pr(>F)`[2]
    }

    acc[[length(acc) + 1]] <- data.frame(
      espece_controlee = espece_controlee,
      jeu              = if (un_par_souche) "un isolat par souche" else "tous les isolats",
      voie             = names(F_voie),
      F                = round(F_voie, 3),
      p                = signif(p_voie, 4),
      p_adj_BH         = signif(p.adjust(p_voie, "BH"), 4),
      retenue_SIMPER   = names(F_voie) %in% voies_simper)
  }
}
.res44$voies <- do.call(rbind, acc)

cat("\n-- Voies significatives apres correction BH --\n")
print(.res44$voies %>%
        group_by(espece_controlee, jeu) %>%
        summarise(BH           = sum(p_adj_BH < 0.05),
                  BH_et_SIMPER = sum(p_adj_BH < 0.05 & retenue_SIMPER),
                  .groups = "drop"))

write.csv(.res44$permanova, "rev_habitat_une_souche_permanova.csv", row.names = FALSE)
write.csv(.res44$voies,     "rev_modeles_par_voie_habitat.csv",     row.names = FALSE)

cat("\n44_rev_habitat_souches_voies : termine.\n")
