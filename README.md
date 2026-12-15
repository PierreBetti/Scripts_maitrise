# Scripts compilés - mémoire de maîtrise (Pierre Betti, UQAM)

# Description 

Tous les scripts d’analyse du mémoire, regroupés dans un seul dossier. 
Les chemins sont relatifs à ce dossier : ouvrir `Scripts compilés.Rproj`
dans RStudio avant de lancer quoi que ce soit, sans `setwd()`.

## Organisation

| Dossier | Contenu |
| --- | --- |
| `data/` | Fichiers d’entrée (matrices KO, taxonomie, KEGG, checkm2, courbes de croissance) |
| `01_bioinfo_serveur/` | `workflow_cleaning_assemblies.Rmd` : assemblages → checkm2 → metabat2 → GTDB-Tk → kofamscan. Exécuté sur le serveur de calcul ; les chemins `~/pierre/...` sont ceux du serveur. |
| `02_preparation_donnees/` | Construction des matrices utilisées par les analyses (taxonomie, téléchargement KEGG, fusion et normalisation des comptes KO, profondeur et ANI des 150 génomes) |
| `03_analyses_memoire/` | Pipeline final des chapitres 1 à 3 (`master.R` + modules dans `R/`). Voir `LISEZMOI.md` dans ce dossier. |
| `04_utilitaires/` | Conversion des figures PDF en PNG ; mise en forme des tableaux CSV en tableaux Word (annexe B) |
| `archives/` | Versions antérieures, conservées telles quelles (voir plus bas) |
| `scripts_collegue/` | Scripts fournis par une collègue, non modifiés : DADA2 et raréfaction (16S), et un calcul de taux de croissance de *P. mandelii* en présence d’yttrium (package growthrates), sans lien avec les courbes de croissance de ce dépôt |

## Ordre d’exécution

1. `01_bioinfo_serveur/workflow_cleaning_assemblies.Rmd` (serveur)
2. `02_preparation_donnees/1_Taxonomy_Cleaning.R`, puis `1_KEGG_Pseudomonas.R`
3. `02_preparation_donnees/2_Renaming_Normalization.R`, puis
   `3_Genomes_ANI_profondeur.R` (skani et assemblages Flye, hors du dépôt)
4. `03_analyses_memoire/diagnostic.R`, puis `03_analyses_memoire/master.R`
5. `04_utilitaires/CSV_to_TablesWord.R` : tableaux A à X de l’annexe B
   (`03_analyses_memoire/out/tables/Annexe_B_tableaux.docx`)
6. Au besoin : `04_utilitaires/PDF_to_PNG_loop.R`
7. Pour le dépôt au NCBI : `02_preparation_donnees/4_Export_NCBI.R`, après `master.R`
   (150 génomes en `.fsa` et tableau `genomes_NCBI.csv` dans
   `données génétiques/NCBI_depot/`, hors du dépôt)

Les étapes 1 à 3 ont déjà produit les fichiers de `data/` ; pour reproduire
les résultats du mémoire, les étapes 4 et 5 suffisent. Les sorties vont dans
`03_analyses_memoire/out/` (figures, tableaux, `resultats_memoire.xlsx`).
Le `set.seed()` est fixé à 42 dans `R/00_setup.R`.

Les dossiers `out/`, `cache/` et `logs/` de `03_analyses_memoire/` ne sont pas
versionnés : `master.R` les crée et les remplit à chaque exécution.

## Historique (archives)

| Dossier | Période | Description |
| --- | --- | --- |
| `archives/2025_exploration/` | août – sept. 2025 | Premières analyses : comptes KO par lot, matrice KO, PCoA/NMDS, heatmaps, metagenomeSeq |
| `archives/syntrophie/` | févr. 2026 | Analyse de syntrophie sur les lots V1 et V2 |
| `archives/2026_scripts_numerotes/` | avr. – août 2026 | Scripts numérotés (statistiques, NMDS, heatmaps, comparaison KEGG, consortiums, croissance), ensuite réorganisés dans `03_analyses_memoire/` |

Les scripts d’archives n’ont pas été modifiés. Ils lisaient leurs fichiers
depuis le dossier de travail de l’époque (`données génétiques/` pour 2025,
`Final bioinfo 2026/` pour 2026) ; il faut s’y placer pour les relancer.
