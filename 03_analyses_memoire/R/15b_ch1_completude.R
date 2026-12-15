# ==============================================================================
#  15b_ch1_completude.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 15b_ch1_completude.R\n------------------------------------------------------------------\n")

exiger("15b_ch1_completude.R", "14_ch1_kegg.R",
       c("meta_df", "pa_mat", "count_mat", "meta_combined", "combined_clr"))
set.seed(SEED)


# ==============================================================================
#  (1) RICHESSE EN KO PAR SOURCE
# ==============================================================================

cat("\n-- (1) Richesse en KO distincts par genome --\n")

rich <- data.frame(
  sample   = rownames(pa_mat),
  richesse = as.integer(rowSums(pa_mat)),
  stringsAsFactors = FALSE
)
rich <- merge(rich, meta_df[, c("sample", "Genus", "Source", "Aquifer", "Season")],
              by = "sample")

cat("\nTous genres confondus :\n")
print(rich %>% group_by(Source) %>%
      summarise(n = n(), moyenne = round(mean(richesse), 1),
                ecart_type = round(sd(richesse), 1),
                mediane = median(richesse), .groups = "drop"))

w_global <- wilcox.test(richesse ~ Source, data = rich)
cat("\nWilcoxon global : W =", w_global$statistic,
    ", p =", signif(w_global$p.value, 4), "\n")
note_effectif("richesse_KO_p_global", signif(w_global$p.value, 4),
              "purs vs consortium, tous genres")

cat("\nPar genre (genres ayant au moins 3 genomes de chaque source) :\n")
res_g <- rich %>%
  group_by(Genus) %>%
  filter(sum(Source == "pure") >= 3, sum(Source == "co") >= 3) %>%
  summarise(
    n_pur        = sum(Source == "pure"),
    n_consortium = sum(Source == "co"),
    moy_pur      = round(mean(richesse[Source == "pure"]), 1),
    moy_consort  = round(mean(richesse[Source == "co"]), 1),
    ecart        = round(mean(richesse[Source == "pure"]) -
                         mean(richesse[Source == "co"]), 1),
    ecart_pct    = round(100 * (mean(richesse[Source == "pure"]) -
                                mean(richesse[Source == "co"])) /
                         mean(richesse[Source == "pure"]), 1),
    p            = signif(wilcox.test(richesse ~ Source)$p.value, 4),
    .groups = "drop")
print(as.data.frame(res_g), row.names = FALSE)
write.csv(res_g, "ch1_richesse_KO_par_genre.csv", row.names = FALSE)

write.csv(rich, "ch1_richesse_KO_par_genome.csv", row.names = FALSE)


# ==============================================================================
#  (2) COMPLÉTUDE CHECKM2 EN COVARIABLE
# ==============================================================================

cat("\n-- (2) Completude CheckM2 en covariable --\n")


.dir_chk <- file.path(DIR_DATA, "checkm2")
.f_checkm <- if (dir.exists(.dir_chk)) {
  list.files(.dir_chk, pattern = "quality_report|checkm", ignore.case = TRUE,
             full.names = TRUE, recursive = TRUE)
} else {
  list.files(DIR_DATA, pattern = "quality_report|checkm", ignore.case = TRUE,
             full.names = TRUE)
}
.f_checkm <- .f_checkm[grepl("\\.(tsv|csv|txt|xlsx)$", .f_checkm, ignore.case = TRUE)]

if (length(.f_checkm) == 0) {

  cat("Aucun rapport CheckM2 trouve.\n")
  cat("Creer le dossier :\n  ", .dir_chk, "\n")
  cat("et y deposer les rapports, avec V1 ou V2 dans le nom de fichier.\n")
  cat("Les tests (1), (3) et (4) restent valables sans.\n")

} else {

  cat("Rapports trouves :", length(.f_checkm), "\n")

  # -- Normalisation des noms --------------------------------------------------
  .cle <- function(x) {
    x <- tolower(as.character(x))
    x <- sub("\\.(fa|fasta|fna|gz)+$", "", x)
    x <- gsub("\\.assembly", "", x)
    x <- gsub("[_[:space:]]", "", x)
    gsub("barcode([0-9])(?![0-9])", "barcode0\\1", x, perl = TRUE)
  }

  chk <- bind_rows(lapply(.f_checkm, function(f) {
    d <- if (grepl("\\.xlsx$", f, ignore.case = TRUE)) {
      as.data.frame(read_excel(f))
    } else {
      read.delim(f, stringsAsFactors = FALSE, check.names = FALSE,
                 sep = ifelse(grepl("\\.csv$", f, ignore.case = TRUE), ",", "\t"))
    }
    cn <- names(d)[grepl("^(name|genome|bin)", names(d), ignore.case = TRUE)][1]
    cc <- names(d)[grepl("^completeness$|^completeness_general",
                         names(d), ignore.case = TRUE)][1]
    ck <- names(d)[grepl("^contamination", names(d), ignore.case = TRUE)][1]
    if (is.na(cn) || is.na(cc)) {
      cat("  ", basename(f), ": colonnes non reconnues, ignore\n"); return(NULL)
    }

    bn <- basename(f)
    v <- regmatches(bn, regexpr("V[0-9]", bn, ignore.case = TRUE))
    v <- if (length(v) == 0) NA_character_ else toupper(v)

    cat("  ", basename(f), ": ", nrow(d), " genomes, ronde ",
        ifelse(is.na(v), "INCONNUE", v), "\n", sep = "")
    if (is.na(v))
      cat("     ATTENTION : ni V1 ni V2 dans le nom, appariement impossible.\n")

    data.frame(fichier      = basename(f),
               nom_checkm   = as.character(d[[cn]]),
               Completude   = suppressWarnings(as.numeric(d[[cc]])),
               Contamination= if (is.na(ck)) NA_real_
                              else suppressWarnings(as.numeric(d[[ck]])),
               ronde        = v,
               stringsAsFactors = FALSE)
  }))

  chk <- chk[!is.na(chk$ronde), ]
  chk$cle <- .cle(paste0(chk$nom_checkm, chk$ronde))
  chk <- chk[!duplicated(chk$cle), ]

  # -- Côté étude ------------------------------------------------------------
  meta_j <- meta_df
  meta_j$cle <- vapply(meta_j$sample, function(s) {
    p <- str_split(s, "_")[[1]]
    .cle(paste0(p[4], p[5]))
  }, character(1))

  fus <- merge(meta_j, chk[, c("cle", "Completude", "Contamination", "fichier")],
               by = "cle", all.x = TRUE)
  rownames(fus) <- fus$sample

  n_ok <- sum(!is.na(fus$Completude))
  cat("\nGenomes apparies :", n_ok, "/", nrow(meta_df),
      paste0("(", round(100 * n_ok / nrow(meta_df)), " %)"), "\n")
  note_effectif("checkm2_apparies", n_ok, paste0("sur ", nrow(meta_df)))
  if (n_ok < nrow(meta_df))
    cat("ATTENTION : appariement incomplet, verifier la liste ci-dessous.\n")

  if (n_ok < nrow(meta_df)) {
    manque <- fus$sample[is.na(fus$Completude)]
    cat("\nNon apparies (", length(manque), "), premiers exemples :\n", sep = "")
    cat(paste0("  ", utils::head(manque, 8), collapse = "\n"), "\n")
    cat("Cles cherchees   :",
        paste(utils::head(fus$cle[is.na(fus$Completude)], 4), collapse = ", "), "\n")
    cat("Cles disponibles :",
        paste(utils::head(chk$cle, 6), collapse = ", "), "\n")
    cat("Si les formats different, me transmettre ces deux lignes.\n")
  }

  if (n_ok >= 30) {

    cat("\nCompletude par source :\n")
    print(fus %>% filter(!is.na(Completude)) %>% group_by(Source) %>%
          summarise(n = n(),
                    moyenne = round(mean(Completude), 2),
                    ecart_type = round(sd(Completude), 2),
                    minimum = round(min(Completude), 2),
                    maximum = round(max(Completude), 2), .groups = "drop"))

    w_c <- wilcox.test(Completude ~ Source, data = fus[!is.na(fus$Completude), ])
    cat("Wilcoxon completude purs vs consortium : p =",
        signif(w_c$p.value, 4), "\n")
    note_effectif("completude_p_source", signif(w_c$p.value, 4), "")

    fus$richesse <- rich$richesse[match(fus$sample, rich$sample)]
    ok <- !is.na(fus$Completude) & !is.na(fus$richesse)
    if (sum(ok) > 10) {
      ct <- cor.test(fus$Completude[ok], fus$richesse[ok], method = "spearman")
      cat("Correlation completude / richesse en KO : rho =",
          round(ct$estimate, 3), ", p =", signif(ct$p.value, 4), "\n")
      note_effectif("rho_completude_richesse", round(ct$estimate, 3), "")
    }

    write.csv(fus[, c("sample", "Genus", "Source", "Aquifer", "Season",
                      "Completude", "Contamination", "richesse", "fichier")],
              "ch1_completude_par_genome.csv", row.names = FALSE)

    # -- Complétude en covariable---------------------------------------------------
    mine <- meta_combined[meta_combined$Dataset == "Mine", ]
    mine$Completude <- fus[mine$sample, "Completude"]
    mine <- mine[!is.na(mine$Completude), ]

    if (nrow(mine) >= 20) {
      d_mine2 <- dist(combined_clr[mine$sample, , drop = FALSE],
                      method = "euclidean")

      cat("\nPERMANOVA : Species + Completude + Source (n =", nrow(mine), ")\n")
      p_comp <- adonis2(d_mine2 ~ Species + Completude + Source,
                        data = mine, permutations = N_PERM, by = "margin")
      print(p_comp)
      write.csv(as.data.frame(p_comp), "ch1_permanova_completude_source.csv")

      p_src <- as.data.frame(p_comp)["Source", "Pr(>F)"]
      r_src <- as.data.frame(p_comp)["Source", "R2"]
      note_effectif("R2_Source_apres_completude", round(r_src, 4), "sans : 0,105")
      note_effectif("p_Source_apres_completude", p_src, "sans : 0,001")

      cat("\n>>> Source apres completude : R2 =", round(r_src, 4), ", p =", p_src, "\n")
    }
  } else if (n_ok > 0) {
    cat("\nAppariement trop partiel pour tester. Corriger les noms de fichiers.\n")
  }
}


# ==============================================================================
#  (3) SOURCE EN COVARIABLE, 150 GÉNOMES
# ==============================================================================

cat("\n-- (3) Genus + Source + Aquifer + Season, 150 genomes --\n")

local({
  for (niveau in c("Category", "Pathway", "KO")) {
    mat_niv  <- switch(niveau, Category = cat_mat, Pathway = path_mat,
                       KO = count_mat)
    d_niv    <- dist(mat_niv, method = "euclidean")
    meta_niv <- meta_df[rownames(mat_niv), ]

    cat("\n== Niveau", niveau, "==\n")
    res <- adonis2(d_niv ~ Genus + Source + Aquifer + Season,
                   data = meta_niv, permutations = N_PERM, by = "margin")
    print(res)
    write.csv(as.data.frame(res),
              paste0("ch1_permanova_avec_source_", tolower(niveau), ".csv"))
  }
})


# ==============================================================================
#  (4) ÉQUILIBRE DE SOURCE
# ==============================================================================

cat("\n-- (4) Equilibre de Source --\n")

local({
  for (facteur in c("Aquifer", "Season")) {
    tab <- table(meta_df$Source, meta_df[[facteur]])
    cat("\nSource x", facteur, ":\n"); print(tab)
    cat("  proportions en consortium :",
        paste(colnames(tab), round(tab["co", ] / colSums(tab), 3),
              collapse = " | "), "\n")
    fish <- fisher.test(tab)
    cat("  Fisher exact : p =", signif(fish$p.value, 4),
        ifelse(fish$p.value > 0.05, "(equilibre)", "(DESEQUILIBRE)"), "\n")
    note_effectif(paste0("equilibre_source_", tolower(facteur)),
                  signif(fish$p.value, 4), "")
  }
})

cat("\nSource x Genus :\n")
print(table(meta_df$Genus, meta_df$Source))

cat("\n15b_ch1_completude : termine.\n")
