# ==============================================================================
#  45_rev_coculture_inoculum.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 45_rev_coculture_inoculum.R\n------------------------------------------------------------------\n")

exiger("45_rev_coculture_inoculum.R", "30_ch3_croissance.R",
       c("brut", "calc_auc", "calc_latence"))
set.seed(SEED)

.res45 <- list()


# ==============================================================================
#  ATTENDU D'UN MÉLANGE SANS INTERACTION
# ==============================================================================

directe <- brut[brut$Experience == "directe", ]
directe <- directe[!duplicated(directe[, c("Time", "Condition", "Replicat")]), ]
replicats <- sort(unique(directe$Replicat))

courbe <- function(condition, replicat) {
  s <- directe[directe$Condition == condition & directe$Replicat == replicat, ]
  s[order(s$Time), ]
}

acc <- list()
for (i in replicats) {
  for (j in replicats) {
    p  <- courbe("Pseudomonas", i)
    b  <- courbe("Bacillus", j)
    od <- 0.5 * p$OD + 0.5 * b$OD
    acc[[length(acc) + 1]] <- data.frame(
      rep_P   = i,
      rep_B   = j,
      AUC     = calc_auc(p$Time, od),
      DO_max  = max(od),
      latence = calc_latence(p$Time, od))
  }
}
.res45$attendu <- do.call(rbind, acc)

acc <- list()
for (r in replicats) {
  s <- courbe("Coculture", r)
  acc[[r]] <- data.frame(
    Replicat = r,
    AUC      = calc_auc(s$Time, s$OD),
    DO_max   = max(s$OD),
    latence  = calc_latence(s$Time, s$OD))
}
.res45$observe <- do.call(rbind, acc)


# ==============================================================================
#  COMPARAISON OBSERVÉ CONTRE ATTENDU
# ==============================================================================

attendu_apparie <- sapply(replicats, function(r)
  .res45$attendu$AUC[.res45$attendu$rep_P == r & .res45$attendu$rep_B == r])
tt <- t.test(.res45$observe$AUC, attendu_apparie)

parametres <- c("AUC", "DO_max", "latence")
.res45$synthese <- data.frame(
  parametre   = parametres,
  observe     = round(colMeans(.res45$observe[, parametres]), 4),
  attendu     = round(colMeans(.res45$attendu[, parametres]), 4),
  attendu_min = round(apply(.res45$attendu[, parametres], 2, min), 4),
  attendu_max = round(apply(.res45$attendu[, parametres], 2, max), 4),
  p_Welch     = c(signif(tt$p.value, 3), NA, NA))
print(.res45$synthese, row.names = FALSE)

write.csv(.res45$synthese, "rev_coculture_attendu_sans_interaction.csv", row.names = FALSE)
write.csv(.res45$attendu,  "rev_coculture_attendu_combinaisons.csv",     row.names = FALSE)

cat("\n45_rev_coculture_inoculum : termine.\n")
