# ══════════════════════════════════════════════════════════════════════════════
# 8_GrowthCurves.R
#
# Chapitre 3 : paramètres de croissance, tests statistiques et annexe.
#
# Répond à la note de Cassandre : « Il faut refaire l'ensemble des calculs dans R
# (lag, AUC, ODmax, pente maximale et tests de Wilcoxon) ».
#
# Ce script part des DENSITÉS OPTIQUES BRUTES, pas de paramètres pré-calculés.
# Il reproduit les Tableaux K, L et N du chapitre, et écrit le tableau d'annexe
# contenant les valeurs individuelles de chaque réplicat et tous les tests.
#
# ── Entrées ───────────────────────────────────────────────────────────────────
#   raw_direct.csv     coculture directe    (39,5 h, 62 points, 3 conditions)
#   raw_indirect.csv   surnageants          (52 h,   87 points, 4 conditions)
#   Format long : Time, Condition, Replicat, OD
#
# ── Sorties ───────────────────────────────────────────────────────────────────
#   ch3_parametres_par_replicat.csv   4 paramètres x chaque réplicat
#   ch3_tableaux_K_et_L.csv           moyennes ± écart-type, format mémoire
#   ch3_annexe_statistiques.csv       ANNEXE : valeurs individuelles + tous les tests
#   ch3_figure_diagnostic.pdf         vérification, non publiable
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)

FICHIERS <- c(directe = "raw_direct.csv", indirecte = "raw_indirect.csv")
SORTIE   <- "."

SEUIL_LATENCE <- 0.003   # seuil au-dessus de la DO initiale (définition de Cassandre)
MESURES_CONSEC <- 2      # nombre de mesures consécutives requises au-dessus du seuil
FENETRE_PENTE  <- 7      # points de la fenêtre glissante pour la pente (7 pts = 3,5 h)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 : FONCTIONS DE CALCUL DES PARAMÈTRES
# ══════════════════════════════════════════════════════════════════════════════

# Latence : premier temps où la DO ATTEINT OU DÉPASSE (DO initiale + seuil) et
# s'y maintient. La convention inclusive est délibérée : la résolution étant de
# 0,001, le seuil tombe exactement sur une valeur mesurable, et un critère
# strictement supérieur décalerait l'estimation de plusieurs heures.
calc_latence <- function(temps, od, seuil = SEUIL_LATENCE, consec = MESURES_CONSEC) {
  o <- order(temps); temps <- temps[o]; od <- od[o]
  if (length(od) < 2) return(NA_real_)
  au_dessus <- od >= od[1] + seuil - 1e-9
  n <- length(au_dessus)
  for (i in seq_len(n)) {
    if (!au_dessus[i]) next
    fin <- min(i + consec - 1, n)
    if (all(au_dessus[i:fin]) && (fin - i + 1) == consec) return(temps[i])
    if (fin == n && all(au_dessus[i:n])) return(temps[i])
  }
  NA_real_   # le seuil n'a jamais été franchi durablement
}

# Pente maximale : plus fort coefficient directeur obtenu par régression
# linéaire sur une fenêtre glissante. Plus robuste que la variation entre deux
# mesures consécutives, qui dépend de sauts d'un à trois millièmes.
calc_pente <- function(temps, od, k = FENETRE_PENTE) {
  o <- order(temps); temps <- temps[o]; od <- od[o]
  if (length(od) < k) return(NA_real_)
  pentes <- sapply(seq_len(length(od) - k + 1), function(i) {
    idx <- i:(i + k - 1)
    unname(coef(lm(od[idx] ~ temps[idx]))[2])
  })
  max(pentes, na.rm = TRUE)
}

# Variante conservée pour contrôle : variation entre deux mesures consécutives.
calc_pente_consecutive <- function(temps, od) {
  o <- order(temps); temps <- temps[o]; od <- od[o]
  if (length(od) < 2) return(NA_real_)
  max(diff(od) / diff(temps))
}

# Aire sous la courbe des variations par rapport à la DO initiale (trapèzes).
calc_auc <- function(temps, od) {
  o <- order(temps); temps <- temps[o]; y <- od[o] - od[o][1]
  if (length(y) < 2) return(NA_real_)
  sum(diff(temps) * (head(y, -1) + tail(y, -1)) / 2)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 : LECTURE ET CALCUL
# ══════════════════════════════════════════════════════════════════════════════

lire <- function(chemin, nom_exp) {
  d <- read.csv(chemin, stringsAsFactors = FALSE)
  manquantes <- setdiff(c("Time", "Condition", "Replicat", "OD"), names(d))
  if (length(manquantes) > 0)
    stop("Colonnes manquantes dans ", chemin, " : ", paste(manquantes, collapse = ", "))
  d %>% mutate(Experience = nom_exp,
               Time = as.numeric(Time), OD = as.numeric(OD),
               Condition = as.character(Condition),
               Replicat = as.character(Replicat)) %>%
    filter(!is.na(Time), !is.na(OD))
}

brut <- bind_rows(lapply(names(FICHIERS),
                         function(n) lire(FICHIERS[[n]], n)))

cat("=== DONNÉES CHARGÉES ===\n")
print(brut %>% group_by(Experience) %>%
        summarise(points_par_replicat = n_distinct(Time),
                  duree_h = max(Time),
                  conditions = n_distinct(Condition),
                  replicats = n_distinct(Replicat), .groups = "drop") %>%
        as.data.frame(), right = FALSE)

param <- brut %>%
  group_by(Experience, Condition, Replicat) %>%
  summarise(DO_initiale     = OD[which.min(Time)],
            latence         = calc_latence(Time, OD),
            pente           = calc_pente(Time, OD),
            pente_consec    = calc_pente_consecutive(Time, OD),
            AUC             = calc_auc(Time, OD),
            DO_max          = max(OD),
            temps_DO_max    = Time[which.max(OD)],
            .groups = "drop")

cat("\n=== PARAMÈTRES PAR RÉPLICAT ===\n")
print(as.data.frame(param), digits = 4, right = FALSE)
write.csv(param, file.path(SORTIE, "ch3_parametres_par_replicat.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 : TABLEAUX K ET L (moyenne ± écart-type)
# ══════════════════════════════════════════════════════════════════════════════

NOMS <- c(latence = "Temps de latence (h)",
          pente   = "Pente maximale (DO/h)",
          AUC     = "Aire sous la courbe",
          DO_max  = "DO maximale")
DECIM <- c(latence = 1, pente = 5, AUC = 3, DO_max = 4)
PARAMS <- names(NOMS)

format_moy <- function(m, s, d) {
  mapply(function(mi, si, di) {
    if (is.na(mi)) return("non atteint")
    si <- ifelse(is.na(si), 0, si)
    paste0(formatC(mi, format = "f", digits = di), " ± ",
           formatC(si, format = "f", digits = di))
  }, m, s, d, USE.NAMES = FALSE)
}

synthese <- param %>%
  pivot_longer(all_of(PARAMS), names_to = "parametre", values_to = "valeur") %>%
  group_by(Experience, parametre, Condition) %>%
  summarise(n = sum(!is.na(valeur)),
            moyenne = if (all(is.na(valeur))) NA_real_ else mean(valeur, na.rm = TRUE),
            ecart_type = sd(valeur, na.rm = TRUE), .groups = "drop") %>%
  mutate(texte = format_moy(moyenne, ecart_type, DECIM[parametre]),
         parametre = NOMS[parametre])

cat("\n\n=== TABLEAUX K ET L ===\n")
for (e in unique(synthese$Experience)) {
  cat("\n-- Expérience", e, "--\n")
  tb <- synthese %>% filter(Experience == e) %>%
    select(parametre, Condition, texte) %>%
    pivot_wider(names_from = Condition, values_from = texte)
  print(as.data.frame(tb), right = FALSE)
}
write.csv(synthese, file.path(SORTIE, "ch3_tableaux_K_et_L.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 : TESTS ET CONSTRUCTION DE L'ANNEXE
# ══════════════════════════════════════════════════════════════════════════════
#
# Test de permutation exact : les valeurs des deux conditions sont réparties de
# toutes les façons possibles en deux groupes de même effectif, et p correspond
# à la proportion de répartitions au moins aussi extrêmes que celle observée.
# Avec trois réplicats par condition, il y a vingt répartitions possibles et la
# plus petite valeur de p atteignable est 2/20 = 0,100, obtenue uniquement en
# cas de séparation complète des deux groupes.

test_permutation <- function(a, b) {
  toutes <- c(a, b); n <- length(a)
  combis <- combn(length(toutes), n)
  observe <- abs(mean(a) - mean(b))
  stats <- apply(combis, 2, function(i) abs(mean(toutes[i]) - mean(toutes[-i])))
  mean(stats >= observe - 1e-12)
}

p_minimal <- function(n1, n2) 2 / choose(n1 + n2, n1)

lignes_annexe <- list()

for (e in unique(param$Experience)) {
  sous <- param %>% filter(Experience == e)
  conditions <- sort(unique(sous$Condition))
  
  cat("\n\n", strrep("=", 78), "\n", sep = "")
  cat(" EXPÉRIENCE : ", e, "\n", sep = "")
  cat(strrep("=", 78), "\n")
  nmin <- min(table(sous$Replicat))
  cat("p minimal atteignable pour une comparaison deux à deux (n = 3 vs n = 3) : ",
      formatC(p_minimal(3, 3), format = "f", digits = 3), "\n", sep = "")
  
  for (pr in PARAMS) {
    v <- sous %>% select(Condition, Replicat, valeur = all_of(pr))
    exploitables <- v %>% group_by(Condition) %>%
      summarise(ok = any(!is.na(valeur)), .groups = "drop")
    
    cat("\n--- ", NOMS[[pr]], " ---\n", sep = "")
    
    # valeurs individuelles, une ligne d'annexe par condition
    for (cd in conditions) {
      vals <- v$valeur[v$Condition == cd]
      txt <- if (all(is.na(vals))) "non atteint" else
        paste(formatC(sort(vals), format = "f", digits = DECIM[[pr]]), collapse = " / ")
      cat(sprintf("  %-42s %s\n", cd, txt))
      lignes_annexe[[length(lignes_annexe) + 1]] <- data.frame(
        Experience = e, Parametre = NOMS[[pr]], Type = "Valeurs par réplicat",
        Condition_1 = cd, Condition_2 = "", Valeurs = txt,
        Statistique = NA_real_, p = NA_real_, Separation = "",
        stringsAsFactors = FALSE)
    }
    
    # Kruskal-Wallis global
    vk <- v %>% filter(!is.na(valeur))
    if (n_distinct(vk$Condition) >= 3) {
      kw <- kruskal.test(valeur ~ Condition, data = vk)
      cat(sprintf("  Kruskal-Wallis : H = %.3f, df = %d, p = %.4f%s\n",
                  kw$statistic, kw$parameter, kw$p.value,
                  ifelse(kw$p.value < 0.05, "  *", "")))
      lignes_annexe[[length(lignes_annexe) + 1]] <- data.frame(
        Experience = e, Parametre = NOMS[[pr]], Type = "Kruskal-Wallis",
        Condition_1 = "toutes conditions", Condition_2 = "", Valeurs = "",
        Statistique = round(as.numeric(kw$statistic), 3),
        p = round(kw$p.value, 4), Separation = "", stringsAsFactors = FALSE)
    }
    
    # comparaisons deux à deux
    cds_ok <- exploitables$Condition[exploitables$ok]
    if (length(cds_ok) >= 2) {
      for (paire in combn(sort(cds_ok), 2, simplify = FALSE)) {
        a <- v$valeur[v$Condition == paire[1]]; a <- a[!is.na(a)]
        b <- v$valeur[v$Condition == paire[2]]; b <- b[!is.na(b)]
        if (length(a) < 2 || length(b) < 2) next
        pv <- test_permutation(a, b)
        sep <- (min(b) > max(a)) || (min(a) > max(b))
        cat(sprintf("    %-36s vs %-36s p = %.3f  %s\n", paire[1], paire[2], pv,
                    ifelse(sep, "séparation complète", "chevauchement")))
        lignes_annexe[[length(lignes_annexe) + 1]] <- data.frame(
          Experience = e, Parametre = NOMS[[pr]], Type = "Permutation, deux à deux",
          Condition_1 = paire[1], Condition_2 = paire[2], Valeurs = "",
          Statistique = NA_real_, p = round(pv, 3),
          Separation = ifelse(sep, "complète", "chevauchement"),
          stringsAsFactors = FALSE)
      }
    }
  }
}

annexe <- bind_rows(lignes_annexe)
write.csv(annexe, file.path(SORTIE, "ch3_annexe_statistiques.csv"), row.names = FALSE)

cat("\n\n=== ANNEXE ÉCRITE ===\n")
cat("ch3_annexe_statistiques.csv :", nrow(annexe), "lignes\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 : CONTRÔLE DE LA DÉFINITION DE PENTE
# ══════════════════════════════════════════════════════════════════════════════
# Vérifie que le choix de la fenêtre glissante ne change pas le classement des
# conditions par rapport à la définition consécutive. À rapporter en méthodes.

cat("\n=== CONTRÔLE : PENTE LISSÉE vs CONSÉCUTIVE ===\n")
ctrl <- param %>% group_by(Experience, Condition) %>%
  summarise(lissee = mean(pente), consecutive = mean(pente_consec), .groups = "drop")
for (e in unique(ctrl$Experience)) {
  s <- ctrl %>% filter(Experience == e)
  cat("\n", e, "\n", sep = "")
  cat("  classement, pente lissée      : ",
      paste(s$Condition[order(-s$lissee)], collapse = " > "), "\n", sep = "")
  cat("  classement, pente consécutive : ",
      paste(s$Condition[order(-s$consecutive)], collapse = " > "), "\n", sep = "")
  cat("  identique : ",
      identical(s$Condition[order(-s$lissee)], s$Condition[order(-s$consecutive)]), "\n", sep = "")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 : FIGURE DE DIAGNOSTIC
# ══════════════════════════════════════════════════════════════════════════════

diag <- param %>%
  pivot_longer(all_of(PARAMS), names_to = "parametre", values_to = "valeur") %>%
  filter(!is.na(valeur)) %>% mutate(parametre = NOMS[parametre])

p_diag <- ggplot(diag, aes(Condition, valeur)) +
  geom_point(size = 2.2, colour = "#2b6cb0",
             position = position_jitter(width = 0.10, height = 0)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5,
               linewidth = 0.3, colour = "grey35") +
  facet_grid(parametre ~ Experience, scales = "free") +
  labs(x = NULL, y = NULL,
       title = "Diagnostic : un point par réplicat",
       subtitle = "Un point isolé signale un réplicat à revérifier dans les données brutes") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid.minor = element_blank())

ggsave(file.path(SORTIE, "ch3_figure_diagnostic.pdf"), p_diag, width = 9, height = 8)

cat("\n\n=== FICHIERS ÉCRITS ===\n")
cat("  ch3_parametres_par_replicat.csv\n")
cat("  ch3_tableaux_K_et_L.csv\n")
cat("  ch3_annexe_statistiques.csv\n")
cat("  ch3_figure_diagnostic.pdf\n")
