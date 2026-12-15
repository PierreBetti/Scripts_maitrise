# Pipeline d’analyse du mémoire

Analyses des chapitres 1, 2 et 3, lancées depuis un seul script (`master.R`).

## Démarrage

1. Ouvrir `Scripts compilés.Rproj` (à la racine) dans RStudio.
2. Ouvrir `diagnostic.R` et cliquer sur **Source**. Il vérifie les packages, le
   dossier `data/`, la présence de chaque fichier d’entrée et la lecture de la
   matrice principale.
3. Ouvrir `master.R` et cliquer sur **Source**.

`master.R` lance tous les modules dans l’ordre, en commençant par `01_data.R`.
Depuis la console :

```r
source("03_analyses_memoire/master.R")
```

Les données d’entrée sont lues dans `data/`, à la racine de `Scripts compilés`
(`DIR_DATA` dans `R/00_setup.R`). Les fichiers d’entrée ne sont jamais
modifiés ; tout ce que le pipeline produit va dans `out/`.

## Sorties

```
out/figures/                         figures (PDF)
out/figures/PNG/                     conversions PNG (98_pdf_vers_png.R)
out/tables/                          tableaux (CSV)
out/tables/resultats_memoire.xlsx    un classeur, une feuille par tableau
out/tables/00_effectifs.csv          effectifs (n) à chaque étape
logs/                                journal de chaque exécution
cache/                               calculs longs mis en cache
```

La première feuille de `resultats_memoire.xlsx`, `INDEX`, liste toutes les
sorties.

## Modules

| Fichier | Contenu |
|---|---|
| `00_setup.R` | configuration, `set.seed()`, fonctions partagées, palettes |
| `01_data.R` | chargement des données, effectifs, tableau taxonomique |
| `02_kegg_download.R` | téléchargement KEGG (à lancer une fois, à la main) |
| `09_ch1_noyau_catabolique.R` | voies cataboliques du noyau cultivable |
| `09b_ch1_noyau_voies.R` | noyau contre hors noyau, toutes les voies |
| `10_ch1_pca.R` | PCA d’Aitchison des 150 génomes |
| `11_ch1_permanova.R` | PERMANOVA Genus + Aquifer + Season, Hotelling T² |
| `12_ch1_heatmaps.R` | heatmaps des profils fonctionnels |
| `13_ch1_rarefaction.R` | robustesse par raréfaction (seuils de 3 et 5 génomes) |
| `13b_ch1_saison_vs_lot.R` | saison contre ronde de séquençage |
| `14_ch1_kegg.R` | comparaison Pseudomonas / génomes de référence KEGG |
| `15_ch1_test_source.R` | isolats purs contre génomes en consortium |
| `15b_ch1_completude.R` | complétude CheckM2 et effet Source |
| `15c_ch1_origine_ecart_source.R` | origine de l’écart Source |
| `15d_ch1_restreindre_purs.R` | restriction aux isolats purs |
| `16_ch1_habitat.R` | aquifère contre sol, sous-ensemble aquifère |
| `17_ch1_simper.R` | SIMPER |
| `17b_ch1_simper_facteurs.R` | SIMPER par aquifère et par saison |
| `18_ch1_kmeans.R` | clusters k-means |
| `19_ch1_intraespece.R` | comparaisons intraespèce |
| `20_ch2_composition.R` | composition des consortiums |
| `21_ch2_heatmap_consortiums.R` | heatmap des consortiums |
| `22_ch2_complementarite.R` | complémentarité fonctionnelle |
| `23_ch2_figures.R` | figures de complémentarité, paires, empreinte genre x voie |
| `24_ch2_specialisation_genre.R` | propension et spécialisation par genre |
| `25_ch2_distance_partenaires.R` | compensation et distance taxonomique |
| `26_ch2_inversion_voies.R` | biosynthèse et dégradation entre partenaires |
| `30_ch3_croissance.R` | paramètres de croissance (chapitre 3) |
| `31_ch3_courbes.R` | courbes de croissance des cocultures directe et indirecte |
| `32_ch3_fonctions_genomes.R` | répertoires de KO des deux souches cultivées |
| `40_annexe_genomes_ANI.Rmd` | annexe : statistiques des 150 génomes, profondeur, souches et espèces (ANI) |
| `41_rev_une_souche_par_genome.R` | PERMANOVA principale avec un seul génome par souche (nécessite 40) |
| `42_rev_jaccard.R` | PERMANOVA principale sur la distance de Jaccard (présence/absence des KO), Mantel avec Aitchison |
| `43_rev_sans_genres_singletons.R` | PERMANOVA principale sans les genres représentés par un seul génome |
| `44_rev_habitat_souches_voies.R` | Effet d’habitat (Pseudomonas) avec un isolat par souche, et modèle linéaire par voie en complément de SIMPER (nécessite 17 et 40) |
| `45_rev_coculture_inoculum.R` | Coculture directe comparée à l’attendu d’un mélange sans interaction (nécessite 30) |
| `91_figures_ch1.R` | PCA et heatmap des Pseudomonas purs |
| `92_annexe_taxonomie.R` | tableau taxonomique des 150 génomes, avec milieu de culture et mode d’obtention |
| `93_annexe_purs_consortium.R` | comparaison des isolats purs et des génomes de consortium chez Pseudomonas |
| `98_pdf_vers_png.R` | conversion PDF vers PNG (optionnel) |
| `99_export.R` | regroupement des CSV dans un classeur |

Les modules 15 et suivants du chapitre 1 dépendent des objets créés par
`14_ch1_kegg.R`. À partir du module 16, les comparaisons avec KEGG portent sur
les isolats purs ; les objets complets restent disponibles sous
`combined_clr_tous` et `meta_combined_tous`.

## Après `master.R`

`master.R` lance aussi `91_figures_ch1.R`, `92_annexe_taxonomie.R`,
`93_annexe_purs_consortium.R` et `40_annexe_genomes_ANI.Rmd` (groupe
`MODULES_ANNEXES`), puis les analyses de révision 41 à 45 (groupe `MODULES_REV`). Le Rmd est rendu en HTML
dans `out/`. Ses deux fichiers d’entrée (`data/genomes_sequences_profondeur.csv`
et `data/genomes_paires_ANI_skani.csv`) viennent de
`02_preparation_donnees/3_Genomes_ANI_profondeur.R`, à lancer une seule fois
depuis la racine du projet, avec skani et les assemblages de
`../données génétiques`. Ces assemblages ne font pas partie du dépôt : les deux
fichiers qu’ils produisent sont fournis dans `data/`, de sorte que le Rmd et les
modules 41 et 44 tournent sans skani ni assemblages. La conversion des PDF en PNG reste optionnelle :

```r
source("03_analyses_memoire/session.R")
lancer("98_pdf_vers_png.R")
```

Les tableaux Word de l’annexe se construisent ensuite à partir des CSV :

```r
source("04_utilitaires/CSV_to_TablesWord.R")
```

## Correspondance avec le mémoire

| Mémoire | Script | Fichier produit |
|---|---|---|
| Figures 1.1, 1.2, 1.3 | `10_ch1_pca.R` | `PCA_allgenera_Aquifer.pdf`, `PCA_allgenera_Season.pdf`, `PCA_allgenera_Genus.pdf` |
| Figures 1.4, 1.5 | `91_figures_ch1.R` | `Figure_1-4_PCA_pseudomonas_purs.pdf`, `Figure_1-5_heatmap_aquifere.pdf` |
| Figures 2.1, 2.2, 2.3 | `20_ch2_composition.R` | `Figure_2-1_consortium_tous.pdf`, `Figure_2-2_taille_consortiums.pdf`, `Figure_2-3_affinites_genres.pdf` |
| Figures 2.4, 2.5, 2.6 | `23_ch2_figures.R` | `plot_complementarity_barchart.pdf`, `plot_complementarity_slopeplot.pdf`, `plot_complementarity_scatter.pdf` |
| Figures 3.2, 3.3 | `31_ch3_courbes.R` | `Figure_3-2_coculture_directe.pdf`, `Figure_3-3_coculture_indirecte.pdf` |
| Figure A.1 | `19_ch1_intraespece.R` | `heatmap_within_species_Pseudomonas_fluorescens.pdf` |
| Figure A.2 | `12_ch1_heatmaps.R` | `heatmap_all_pathway.pdf` |
| Tableaux 3.1, 3.2 | `30_ch3_croissance.R` | `ch3_parametres_synthese.csv` |
| Tableau 3.3 | `30_ch3_croissance.R` | `ch3_annexe_statistiques.csv` |
| Tableau 3.4 | `32_ch3_fonctions_genomes.R` | `ch3_tableau_3-4.csv` (et `ch3_repertoires_genomes.csv`, `ch3_couverture_voies.csv`, `ch3_orthologues_cles.csv`) |
| Annexe B, Tableaux A à X | `04_utilitaires/CSV_to_TablesWord.R` | `out/tables/Annexe_B_tableaux.docx`, construit à partir des CSV ci-dessous |

Fichiers CSV lus pour chaque tableau de l’annexe B :

| Tableau | Contenu | Script | Fichier |
|---|---|---|---|
| A | taxonomie des 150 génomes | `92_annexe_taxonomie.R` | `ch1_annexe_taxonomie.csv` |
| B | statistiques d’assemblage, profondeur, souche, espèce | `40_annexe_genomes_ANI.Rmd` | `annexe_genomes.csv` |
| C | souches obtenues plus d’une fois (ANI) | `40_annexe_genomes_ANI.Rmd` | `annexe_paires_ANI.csv` |
| D | isolats purs contre génomes de consortium | `93_annexe_purs_consortium.R` | `ch1_annexe_purs_consortium.csv` |
| E | PERMANOVA Pseudomonas, avec un isolat par souche | `14`, `16`, `18`, `44` | `permanova_kegg_comparison.csv`, `permanova_aquifer_*.csv`, `permanova_kmeans_*.csv`, `permanova_within_species.csv`, `rev_habitat_une_souche_permanova.csv` |
| F | PERMANOVA des 150 génomes | `11_ch1_permanova.R` | `permanova_ch1_*.csv` |
| G | robustesse du modèle principal | `41`, `42`, `43` | `rev_une_souche_permanova.csv`, `rev_sans_singletons_permanova.csv`, `rev_jaccard_permanova.csv`, `rev_jaccard_mantel.csv` |
| H | raréfaction | `13`, `13b` | `rarefaction_*.csv`, `progressive_constraints_rarefaction_min3.csv`, `_min5.csv`, `ch1_rarefaction_saison_dans_V1.csv` |
| I | Hotelling par paires | `11_ch1_permanova.R` | `hotelling_ch1_betadisper_violated.csv` |
| J | betadisper | `00_setup.R` (rempli par tous les modules) | `00_betadisper.csv` |
| K | saison contre ronde | `13b_ch1_saison_vs_lot.R` | `ch1_saison_vs_lot_synthese.csv` |
| L | Hotelling contre KEGG | `16_ch1_habitat.R` | `hotelling_aquifer_mine_vs_kegg.csv` |
| M | modèles linéaires par voie | `44_rev_habitat_souches_voies.R` | `rev_modeles_par_voie_habitat.csv` |
| N | espèces de Pseudomonas par aquifère | `15_ch1_test_source.R` | `ch1_especes_par_aquifere.csv` |
| O | composition des consortiums | `20_ch2_composition.R` | `ch2_composition_tests.csv` |
| P | genre selon le milieu de culture | `20_ch2_composition.R` | `ch2_genre_milieu.csv`, `ch2_genre_milieu_tests.csv` |
| Q | affinités entre genres | `20_ch2_composition.R` | `ch2_affinites_genres.csv` |
| R | complémentarité globale | `22_ch2_complementarite.R` | `complementarity_global_summary.csv` |
| S | ρ de Spearman par consortium | `22_ch2_complementarite.R` | `complementarity_pergroup_rho.csv` |
| T | trente voies les plus variables | `22_ch2_complementarite.R` | `complementarity_per_pathway.csv` |
| U | contrôles au niveau des paires | `25_ch2_distance_partenaires.R` | `ch2_amplitude_par_paire.csv`, `ch2_specificite_compensation.csv` |
| V | inversions biosynthèse et dégradation | `26_ch2_inversion_voies.R` | `ch2_inversion_synthese.csv` |
| W | statistiques des cultures | `30_ch3_croissance.R` | `ch3_annexe_statistiques.csv` |
| X | coculture comparée à l’attendu sans interaction | `45_rev_coculture_inoculum.R` | `rev_coculture_attendu_sans_interaction.csv` |

## Reproductibilité

Les résultats du mémoire ont été vérifiés en relançant `master.R` sur un autre ordinateur (Linux, R 4.4) à partir des mêmes données : les CSV sont identiques, à la dernière décimale près (différences de l’ordre de 10⁻¹⁵ selon le processeur, sans effet sur les valeurs rapportées). Deux précautions rendent ce résultat indépendant de la machine :

- la numérotation des souches et des espèces (S01, E01…) départage les groupes de même taille par un tri alphabétique fixe (`stringi`, locale « en ») plutôt que par la langue du système (`40_annexe_genomes_ANI.Rmd`) ;
- les profils de voies sont arrondis à 10 décimales avant le calcul des corrélations de Spearman (`22_ch2_complementarite.R`), pour que des valeurs égales restent à égalité d’un processeur à l’autre.

Lancer R dans une session UTF-8 (par défaut sous macOS et sous Windows avec R ≥ 4.2) : sinon les noms de voies contenant une espace insécable sont écrits `<U+00A0>` dans les CSV. Dans les tableaux SIMPER, l’ordre de quelques voies à contribution exactement égale peut varier, sans changer les voies rapportées.

## Relancer une partie

Après un premier run complet, `master.R` enregistre les objets dans
`cache/session_complete.rds`. Pour relancer un module sans tout recalculer :

```r
source("03_analyses_memoire/session.R")
lancer("17_ch1_simper.R")
lancer(MODULES_CH1)
```

Groupes disponibles : `MODULES_DATA`, `MODULES_CH1`, `MODULES_CH2`,
`MODULES_CH3`, `MODULES_ANNEXES`, `MODULES_REV`, `MODULES_FIN` et `TOUT`.

## Cache

`13_ch1_rarefaction.R` est le module le plus long ; il est sauté si ses CSV
existent déjà. Pour un run complet sans cache :

```r
USE_CACHE <- FALSE
source("03_analyses_memoire/master.R")
```

ou vider `out/` et `cache/` puis relancer.

## Figures

Les figures sortent en PDF vectoriel dans `out/figures`. Pour les convertir en
PNG :

```r
source("03_analyses_memoire/session.R")
DPI_CONVERSION <- 300   # optionnel
REFAIRE <- TRUE         # optionnel : tout reconvertir
lancer("98_pdf_vers_png.R")
```

Les modules sont sourcés avec `print.eval = TRUE`, ce qui permet aux objets
graphiques renvoyés (par ex. `arrange_shared_legend()`) d’être dessinés dans le
fichier ouvert par `pdf()`.

## Environnement partagé

Tous les modules s’exécutent dans le même environnement global. Chaque module
déclare ses dépendances avec `exiger()`. En ajoutant du code, placer les
variables temporaires dans `local({ ... })` et éviter les noms courts (`d`,
`m`, `mat`) au niveau supérieur.
