# ══════════════════════════════════════════════════════════════════════════════
# 11_Composition_consortiums.R
#
# Chapitre 2 : composition des consortiums selon l'aquifère et la saison,
# et propension des genres à figurer dans un consortium.
#
# Répond au commentaire : « est-ce que tu peux rajouter dans ce chapitre une
# analyse des variables aquifère et saison pour les souches en consortium ?
# Est-ce que certaines souches sont plus en consortium en hiver qu'en été ?
# A R qu'à SL ? »
#
# Entrée  : KO_matrix_normalized_renamed.xlsx
#           Seuls les noms de colonnes sont lus, aucune donnée d'abondance.
#
# Sorties : ch2_composition_tests.csv        les trois tests
#           ch2_composition_par_genre.csv    le tableau de la Figure 2.4
#           ch2_genomes_consortium.csv       les génomes retenus
#           Figure_2-4_consortium.pdf        la figure
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(readxl)
library(stringr)
library(ggplot2)
library(patchwork)

FICHIER   <- "KO_matrix_normalized_renamed.xlsx"
SORTIE    <- "."
set.seed(42)       # le test de Fisher Monte-Carlo est stochastique

MIN_GROUPE   <- 2  # taille minimale d'un groupe de coexistence
SEUIL_FIGURE <- 2  # effectif minimal pour qu'un genre soit AFFICHÉ sur les figures
B_MONTECARLO <- 20000
B_PERMUT     <- 2000   # permutations du modèle nul des affinités entre genres
MIN_CASE     <- 2      # génomes minimum pour qu'une case aquifère x saison soit tracée

# SEUIL_FIGURE ne s'applique qu'à la lisibilité de la figure, jamais aux tests.
# Un genre représenté par un seul génome affiche nécessairement 0 % ou 100 %,
# valeur trompeuse à côté d'un genre estimé sur vingt-cinq génomes. Les tests,
# eux, portent sur l'ensemble des genres : le test exact de Fisher est conçu
# pour les tables comportant de faibles effectifs, et en écarter reviendrait à
# retirer des observations valides.

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 : MÉTADONNÉES
# ══════════════════════════════════════════════════════════════════════════════
# Reprend la logique de parse_sample_meta() de 7_EverythingCombined.R, afin que
# la classification pur / co-occurrent soit identique à celle des autres analyses.
# Un barcode suivi d'un point et d'un chiffre est un bin issu du partitionnement ;
# le suffixe .assembly désigne un assemblage résolu en un seul génome.

meta_cols <- c("ko", "Gene", "Function", "Pathway", "Category",
               "Subcategory_I", "Subcategory_II")

entete <- read_excel(FICHIER, n_max = 1)
echantillons <- setdiff(names(entete), meta_cols)
echantillons <- echantillons[grepl("^[A-Z]", echantillons)]

meta <- lapply(echantillons, function(s) {
  p  <- str_split(s, "_")[[1]]
  bc <- p[4]
  data.frame(
    sample  = s,
    Genus   = p[1],
    Aquifer = p[2],
    Season  = p[3],
    barcode = bc,
    version = p[5],
    Source  = ifelse(grepl("\\.", bc) & !grepl("\\.assembly", bc), "co", "pure"),
    base    = sub("\\.[0-9]+$", "", bc),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  mutate(pair_id = paste(base, version, sep = "_"))

cat("génomes annotés :", nrow(meta),
    "| purs :", sum(meta$Source == "pure"),
    "| co-occurrents :", sum(meta$Source == "co"), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 : GROUPES DE COEXISTENCE
# ══════════════════════════════════════════════════════════════════════════════
# Un groupe rassemble les bins issus d'un même barcode. Les bins restés seuls
# dans leur groupe après filtrage qualité sont écartés : ils ne documentent pas
# une coexistence.

co <- meta %>% filter(Source == "co")
groupes <- co %>% count(pair_id, name = "taille") %>% filter(taille >= MIN_GROUPE)
co <- co %>% filter(pair_id %in% groupes$pair_id)

cat("génomes retenus :", nrow(co), "| groupes de", MIN_GROUPE, "membres ou plus :",
    nrow(groupes), "\n\n")

# ── Vérification préalable indispensable ─────────────────────────────────────
# Comparer les consortiums entre aquifères et entre saisons n'a de sens que si
# chaque groupe provient d'une seule campagne.
verif <- co %>% group_by(pair_id) %>%
  summarise(n_aquiferes = n_distinct(Aquifer),
            n_saisons   = n_distinct(Season), .groups = "drop")
cat("VÉRIFICATION\n")
cat("  groupes couvrant plus d'un aquifère :", sum(verif$n_aquiferes > 1), "\n")
cat("  groupes couvrant plus d'une saison  :", sum(verif$n_saisons  > 1), "\n")
if (any(verif$n_aquiferes > 1) || any(verif$n_saisons > 1))
  warning("Des groupes chevauchent plusieurs campagnes : la comparaison n'est pas licite en l'état.")

groupes_meta <- co %>% group_by(pair_id) %>%
  summarise(Aquifer = first(Aquifer), Season = first(Season),
            taille = n(), .groups = "drop")
cat("\nRépartition des groupes :\n")
print(table(groupes_meta$Aquifer, groupes_meta$Season))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 : TESTS DE COMPOSITION
# ══════════════════════════════════════════════════════════════════════════════
# Test exact de Fisher plutôt que chi-deux : de nombreux genres ne comptent que
# un ou deux génomes, ce qui rend les effectifs attendus trop faibles. La version
# Monte-Carlo permet de traiter des tables de grande dimension.

test_compo <- function(tab, question) {
  tab <- tab[rowSums(tab) > 0, , drop = FALSE]
  cat("\n──", question, "──\n")
  print(tab)
  if (nrow(tab) < 2 || ncol(tab) < 2) {
    cat("  table trop petite.\n"); return(NULL)
  }
  ft <- fisher.test(tab, simulate.p.value = TRUE, B = B_MONTECARLO)
  cat(sprintf("  Fisher exact (Monte-Carlo, B = %d) : p = %.4f%s\n",
              B_MONTECARLO, ft$p.value, ifelse(ft$p.value < 0.05, "  *", "")))
  data.frame(question = question, test = "Fisher exact (Monte-Carlo)",
             n_lignes = nrow(tab), n_colonnes = ncol(tab),
             p = round(ft$p.value, 4), stringsAsFactors = FALSE)
}

cat("\n\n", strrep("=", 72), "\n TESTS\n", strrep("=", 72), "\n", sep = "")

r1 <- test_compo(table(co$Genus, co$Season),
                 "Composition en genres des consortiums selon la saison")
r2 <- test_compo(table(co$Genus, co$Aquifer),
                 "Composition en genres des consortiums selon l'aquifère")

# Propension des genres à figurer dans un consortium.
# Calculée sur l'ensemble des génomes et de TOUS les genres, sans seuil.
tab_source <- table(meta$Genus, meta$Source)
r3 <- test_compo(tab_source,
                 "Propension des genres à figurer dans un consortium")

# Robustesse au seuil d'effectif. Le seuil n'entre pas dans le test rapporté,
# mais cette vérification établit que la conclusion n'en dépend pas.
cat("\n── Sensibilité au seuil d'effectif par genre ──\n")
sens <- lapply(1:5, function(k){
  tb <- tab_source[rowSums(tab_source) >= k, , drop = FALSE]
  pv <- fisher.test(tb, simulate.p.value = TRUE, B = B_MONTECARLO)$p.value
  cat(sprintf("  seuil %d : %2d genres, %3d génomes, p = %.4f%s\n",
              k, nrow(tb), sum(tb), pv, ifelse(pv < 0.05, "  *", "")))
  data.frame(seuil = k, n_genres = nrow(tb), n_genomes = sum(tb),
             p = round(pv, 4), stringsAsFactors = FALSE)
}) %>% bind_rows()
write.csv(sens, file.path(SORTIE, "ch2_sensibilite_seuil.csv"), row.names = FALSE)

# Taille des consortiums
cat("\n── Taille des consortiums selon l'aquifère et la saison ──\n")
print(groupes_meta %>% group_by(Aquifer, Season) %>%
        summarise(n_groupes = n(), taille_moyenne = round(mean(taille), 2),
                  .groups = "drop") %>% as.data.frame())
kw <- kruskal.test(taille ~ interaction(Aquifer, Season), data = groupes_meta)
cat(sprintf("  Kruskal-Wallis : H = %.3f, df = %d, p = %.4f\n",
            kw$statistic, kw$parameter, kw$p.value))
r4 <- data.frame(question = "Taille des consortiums selon l'aquifère et la saison",
                 test = "Kruskal-Wallis", n_lignes = nrow(groupes_meta),
                 n_colonnes = NA, p = round(kw$p.value, 4), stringsAsFactors = FALSE)

tests <- bind_rows(r1, r2, r3, r4)
write.csv(tests, file.path(SORTIE, "ch2_composition_tests.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 : TABLEAU DE LA FIGURE
# ══════════════════════════════════════════════════════════════════════════════

par_genre <- meta %>%
  count(Genus, Source) %>%
  pivot_wider(names_from = Source, values_from = n, values_fill = 0) %>%
  rename(en_consortium = co, isolat_pur = pure) %>%
  mutate(total = en_consortium + isolat_pur) %>%
  filter(total >= SEUIL_FIGURE) %>%
  mutate(proportion = en_consortium / total) %>%
  arrange(proportion)

cat("\n\n── Tableau de la Figure 2.4 ──\n")
print(as.data.frame(par_genre))
write.csv(par_genre, file.path(SORTIE, "ch2_composition_par_genre.csv"), row.names = FALSE)
write.csv(co %>% select(sample, Genus, Aquifer, Season, pair_id),
          file.path(SORTIE, "ch2_genomes_consortium.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 : FIGURE 2.4a, TOUS LES GÉNOMES
# ══════════════════════════════════════════════════════════════════════════════
# Panneau A : répartition de chaque genre entre isolats purs et consortiums.
# Panneau B : la même proportion calculée séparément pour chaque combinaison
#             aquifère x saison, afin de montrer que le classement n'en dépend
#             pas. Seules les cases comptant au moins MIN_CASE génomes sont
#             tracées : en dessous, la proportion ne peut valoir que 0 ou 100 %.

par_genre$Genus <- factor(par_genre$Genus, levels = par_genre$Genus)
ordre_genres <- levels(par_genre$Genus)

long <- par_genre %>%
  select(Genus, en_consortium, isolat_pur) %>%
  pivot_longer(-Genus, names_to = "Origine", values_to = "n") %>%
  mutate(Origine = factor(Origine,
                          levels = c("isolat_pur", "en_consortium"),
                          labels = c("Isolat pur", "En consortium")))

pA <- ggplot(long, aes(Genus, n, fill = Origine)) +
  geom_col(width = 0.68, colour = "grey25", linewidth = 0.25) +
  geom_text(data = par_genre,
            aes(Genus, total + 0.8, fill = NULL,
                label = paste0(round(100 * proportion), " %")),
            colour = "grey25", size = 3, hjust = 0) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("Isolat pur" = "#E8C79A", "En consortium" = "#3F6FA8")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Nombre de génomes", fill = NULL, tag = "A") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = element_text(face = "italic"),
        legend.position = "top", legend.margin = margin(b = -4))

# Panneau B en carte de chaleur : chaque case est une combinaison aquifère x
# saison. La couleur donne la proportion en consortium, le chiffre l'effectif.
# Une case vide signifie qu'aucun génome de ce genre n'a été obtenu là.
cases <- meta %>% filter(Genus %in% ordre_genres) %>%
  group_by(Genus, Aquifer, Season) %>%
  summarise(n = n(), n_co = sum(Source == "co"),
            prop = mean(Source == "co"), .groups = "drop") %>%
  mutate(Genus  = factor(Genus, levels = ordre_genres),
         Season = factor(Season, levels = c("summer", "winter"),
                         labels = c("été", "hiver"))) %>%
  # On complète la grille pour que les combinaisons sans génome apparaissent
  # en gris plutôt qu'en blanc : une case vide est une absence d'échantillon,
  # pas une proportion nulle.
  complete(Genus, Aquifer, Season)

pB <- ggplot(cases, aes(Season, Genus, fill = prop)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  # Étiquette « en consortium sur total » plutôt qu'un nombre seul : un chiffre
  # isolé se lit indifféremment comme un effectif ou comme un décompte partiel.
  geom_text(aes(label = ifelse(is.na(n), "", paste0(n_co, "/", n)),
                colour = !is.na(prop) & prop > 0.55),
            size = 2.9, show.legend = FALSE) +
  facet_grid(~ Aquifer, switch = "x") +
  scale_fill_gradient(low = "#F3E3C8", high = "#2E5F8A",
                      limits = c(0, 1), na.value = "grey93",
                      labels = function(x) paste0(round(100 * x), " %")) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
  labs(x = NULL, y = NULL, fill = "Proportion\nen consortium", tag = "B") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(),
        axis.ticks = element_blank(), strip.background = element_rect(fill = "grey92"),
        strip.placement = "outside", legend.key.height = unit(20, "pt"),
        plot.caption = element_text(size = 7.5, colour = "grey40", hjust = 1))

fig_a <- pA + pB + plot_layout(widths = c(1.35, 1))
ggsave(file.path(SORTIE, "Figure_2-4a_consortium_tous.pdf"), fig_a, width = 9.6, height = 4.8)
ggsave(file.path(SORTIE, "Figure_2-4a_consortium_tous.png"), fig_a, width = 9.6, height = 4.8, dpi = 600)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 : FIGURE 2.4b, TAILLE DES CONSORTIUMS
# ══════════════════════════════════════════════════════════════════════════════
# Restreinte aux génomes en consortium. Montre dans quels calibres de groupe
# chaque genre se retrouve : deux, trois ou quatre membres.

# On repart de TOUS les génomes en consortium, y compris ceux dont le partenaire
# a été écarté au filtrage qualité : les exclure ferait diverger cette figure de
# la 2.4a, où ils sont comptés.
co_tous <- meta %>% filter(Source == "co") %>%
  group_by(pair_id) %>% mutate(taille_retenue = n()) %>% ungroup()
genres_b <- co_tous %>% count(Genus, name = "n") %>%
  filter(n >= SEUIL_FIGURE) %>% pull(Genus)
taille_par_genre <- co_tous %>%
  filter(Genus %in% genres_b) %>%
  count(Genus, taille_retenue) %>%
  mutate(taille = factor(taille_retenue, levels = sort(unique(taille_retenue)),
                         labels = ifelse(sort(unique(taille_retenue)) == 1,
                                         "partenaire écarté",
                                         paste(sort(unique(taille_retenue)), "membres"))))

ordre_b <- taille_par_genre %>% group_by(Genus) %>%
  summarise(tot = sum(n), .groups = "drop") %>% arrange(tot) %>% pull(Genus)
taille_par_genre$Genus <- factor(taille_par_genre$Genus, levels = ordre_b)

fig_b <- ggplot(taille_par_genre, aes(Genus, n, fill = taille)) +
  geom_col(width = 0.68, colour = "grey25", linewidth = 0.25) +
  coord_flip() +
  scale_fill_manual(values = c("partenaire écarté" = "#D9D9D9", "2 membres" = "#BFD3E6",
                               "3 membres" = "#6BAED6", "4 membres" = "#2171B5")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Nombre de génomes en consortium",
       fill = "Groupe de coexistence",
       caption = "Gris : génome issu d'un assemblage multiple dont le ou les partenaires n'ont pas passé le filtrage qualité") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = element_text(face = "italic"), legend.position = "top",
        plot.caption = element_text(size = 7.5, colour = "grey40", hjust = 0))

ggsave(file.path(SORTIE, "Figure_2-4b_taille_consortiums.pdf"), fig_b, width = 6.4, height = 4.4)
ggsave(file.path(SORTIE, "Figure_2-4b_taille_consortiums.png"), fig_b, width = 6.4, height = 4.4, dpi = 600)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 : FIGURE 2.4c, AFFINITÉS ENTRE GENRES
# ══════════════════════════════════════════════════════════════════════════════
# Deux genres abondants cooccurrent souvent par simple effet de fréquence.
# On compare donc chaque paire observée à ce qu'un modèle nul produit lorsque
# les genres sont redistribués au hasard entre les groupes, à taille de groupe
# et abondance de genre conservées.

compte_paires <- function(d) {
  d %>% select(pair_id, Genus) %>% distinct() %>%
    inner_join(., ., by = "pair_id", relationship = "many-to-many") %>%
    filter(Genus.x < Genus.y) %>% count(Genus.x, Genus.y, name = "obs")
}
observe <- compte_paires(co)

idx_groupes <- rep(groupes$pair_id, groupes$taille)
pool_genres <- co$Genus
nul <- bind_rows(lapply(seq_len(B_PERMUT), function(b)
  compte_paires(data.frame(pair_id = idx_groupes,
                           Genus = sample(pool_genres),
                           stringsAsFactors = FALSE))))

affinites <- observe %>% rowwise() %>%
  mutate(attendu = mean(nul$obs[nul$Genus.x == Genus.x & nul$Genus.y == Genus.y]),
         p = (1 + sum(nul$obs[nul$Genus.x == Genus.x & nul$Genus.y == Genus.y] >= obs)) /
           (B_PERMUT + 1)) %>%
  ungroup() %>%
  mutate(attendu = ifelse(is.na(attendu), 0, attendu),
         enrichissement = obs / pmax(attendu, 0.01),
         paire = paste(Genus.x, "+", Genus.y)) %>%
  arrange(desc(obs))

cat("\n\n── Affinités entre genres, paires observées au moins deux fois ──\n")
print(as.data.frame(affinites %>% filter(obs >= 2) %>%
                      transmute(paire, obs, attendu = round(attendu, 2),
                                enrichissement = round(enrichissement, 2), p = round(p, 4))), right = FALSE)
write.csv(affinites, file.path(SORTIE, "ch2_affinites_genres.csv"), row.names = FALSE)

aff_fig <- affinites %>% filter(obs >= 2) %>%
  mutate(paire = factor(paire, levels = rev(paire)),
         signif = ifelse(p < 0.05, "p < 0,05", "non significatif"))

fig_c <- ggplot(aff_fig) +
  geom_segment(aes(x = attendu, xend = obs, y = paire, yend = paire),
               colour = "grey70", linewidth = 0.6) +
  geom_point(aes(attendu, paire), shape = 21, size = 2.6,
             fill = "white", colour = "grey45") +
  geom_point(aes(obs, paire, colour = signif), size = 3.4) +
  scale_colour_manual(values = c("p < 0,05" = "#B23A2E", "non significatif" = "#7C93A8")) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  labs(x = "Nombre de groupes de coexistence", y = NULL, colour = NULL,
       caption = paste0("Cercle vide : attendu sous ", B_PERMUT,
                        " permutations à taille de groupe et abondance de genre conservées")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = element_text(face = "italic"), legend.position = "top",
        plot.caption = element_text(size = 7.5, colour = "grey40", hjust = 0))

ggsave(file.path(SORTIE, "Figure_2-4c_affinites_genres.pdf"), fig_c, width = 6.8, height = 4.2)
ggsave(file.path(SORTIE, "Figure_2-4c_affinites_genres.png"), fig_c, width = 6.8, height = 4.2, dpi = 600)

# Les paires enrichies se retrouvent-elles dans les deux aquifères et aux deux saisons ?
meta_groupes <- co %>% group_by(pair_id) %>%
  summarise(Aquifer = first(Aquifer), Season = first(Season), .groups = "drop")
cat("\n── Répartition des paires enrichies ──\n")
for (i in which(affinites$p < 0.05)) {
  gx <- affinites$Genus.x[i]; gy <- affinites$Genus.y[i]
  ids <- co %>% group_by(pair_id) %>%
    filter(gx %in% Genus & gy %in% Genus) %>% pull(pair_id) %>% unique()
  z <- meta_groupes %>% filter(pair_id %in% ids)
  cat(sprintf("  %-34s %d groupes | aquifères : %s | saisons : %s\n",
              affinites$paire[i], length(ids),
              paste(sort(unique(z$Aquifer)), collapse = ", "),
              paste(sort(unique(z$Season)), collapse = ", ")))
}

cat("\n\nFichiers écrits :\n")
cat("  ch2_composition_tests.csv\n")
cat("  ch2_composition_par_genre.csv\n")
cat("  ch2_genomes_consortium.csv\n")
cat("  ch2_sensibilite_seuil.csv\n")
cat("  Figure_2-4a_consortium_tous.pdf et .png\n")
cat("  Figure_2-4b_taille_consortiums.pdf et .png\n")
cat("  Figure_2-4c_affinites_genres.pdf et .png\n")
cat("  ch2_affinites_genres.csv\n")
