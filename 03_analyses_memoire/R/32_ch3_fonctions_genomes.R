# ==============================================================================
#  32_ch3_fonctions_genomes.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 32_ch3_fonctions_genomes.R\n------------------------------------------------------------------\n")

exiger("32_ch3_fonctions_genomes.R", "01_data.R", c("raw_mat_full"))

GENOMES <- c(P_fluorescens = "barcode54.assembly_V1",
             B_wiedmannii  = "barcode56_V2")
stopifnot(all(GENOMES %in% names(raw_mat_full)))

pf <- raw_mat_full[[GENOMES[["P_fluorescens"]]]] > 0
bw <- raw_mat_full[[GENOMES[["B_wiedmannii"]]]]  > 0

txt <- function(x) tolower(ifelse(is.na(x), "", x))
pw  <- txt(raw_mat_full$Pathway)
fn  <- txt(raw_mat_full$Function)
ge  <- txt(raw_mat_full$Gene)
s1  <- txt(raw_mat_full$Subcategory_I)

# ==============================================================================
#  RÉPERTOIRES ET COMPLÉMENTARITÉ
# ==============================================================================
synthese <- data.frame(
  KO_matrice       = nrow(raw_mat_full),
  KO_P_fluorescens = sum(pf),
  KO_B_wiedmannii  = sum(bw),
  KO_partages      = sum(pf & bw),
  complementarite  = round(1 - sum(pf & bw) / sum(pf | bw), 3)
)
print(synthese, row.names = FALSE)
write.csv(synthese, "ch3_repertoires_genomes.csv", row.names = FALSE)

# ==============================================================================
#  COUVERTURE PAR VOIE
# ==============================================================================
couverture <- data.frame(voie = raw_mat_full$Pathway, pf = pf, bw = bw) %>%
  filter(!is.na(voie)) %>%
  group_by(voie) %>%
  summarise(n_KO = n(),
            couv_P_fluorescens = round(100 * mean(pf), 1),
            couv_B_wiedmannii  = round(100 * mean(bw), 1),
            .groups = "drop") %>%
  filter(n_KO >= 6) %>%
  mutate(ecart = couv_P_fluorescens - couv_B_wiedmannii) %>%
  arrange(desc(ecart))

cat("\nVoies d'au moins 6 KO :", nrow(couverture),
    "| superieures chez P. fluorescens :", sum(couverture$ecart > 0),
    "| superieures chez B. wiedmannii :", sum(couverture$ecart < 0),
    "| ecart median :", median(couverture$ecart), "\n")
write.csv(couverture, "ch3_couverture_voies.csv", row.names = FALSE)

# ==============================================================================
#  TABLEAU DES FONCTIONS CLÉS DES DEUX GÉNOMES
# ==============================================================================
FONCTIONS <- list(
  "Transport membranaire"                = grepl("transport", pw, fixed = TRUE),
  "Sidérophores et acquisition du fer"   = grepl("siderophore", pw, fixed = TRUE) |
                                           grepl("siderophore", fn, fixed = TRUE),
  "Réduction du nitrate"                 = grepl("denitr|nitrate", s1),
  "Formation de biofilm"                 = grepl("biofilm", pw, fixed = TRUE),
  "Sécrétion de type VI"                 = grepl("type vi secretion", pw, fixed = TRUE) |
                                           grepl("type vi secretion", fn, fixed = TRUE),
  "Communication intercellulaire"        = grepl("quorum", pw, fixed = TRUE),
  "Biosynthèse de la cobalamine"         = grepl("\\b(cob|cbi)[a-z]", ge, perl = TRUE),
  "Métabolisme des porphyrines"          = startsWith(s1, "porphyrin"),
  "Métabolisme de la thiamine"           = pw == "thiamine metabolism",
  "Dégradation des composés aromatiques" = grepl("vanillate", pw, fixed = TRUE),
  "Motilité et chimiotaxie"              = s1 == "cell motility"
)

tableau_34 <- data.frame(
  Fonction       = names(FONCTIONS),
  P_fluorescens  = sapply(FONCTIONS, function(m) paste(sum(m & pf), "/", sum(m))),
  B_wiedmannii   = sapply(FONCTIONS, function(m) paste(sum(m & bw), "/", sum(m))),
  row.names = NULL, stringsAsFactors = FALSE
)
print(tableau_34, row.names = FALSE)
write.csv(tableau_34, "ch3_tableau_3-4.csv", row.names = FALSE)

# ==============================================================================
#  ORTHOLOGUES CLÉS
# ==============================================================================
KO_CLES <- c(metH = "K00548", metE = "K00549", mcm = "K01847",
             btuB = "K16092", btuF = "K06858", cobA = "K19221",
             hemA = "K02492", hemB = "K01698", hemC = "K01749", hemD = "K01719",
             hemE = "K01599", hemH = "K01772", hemL = "K01845", hemN = "K02495",
             thiC = "K03147", thiG = "K03149", thiE = "K00788", thiO = "K03153",
             thiI = "K03151", thiM = "K00878", thiD = "K00941", thiN = "K00949",
             thiF = "K03148", tenA = "K03707")

idx <- match(KO_CLES, raw_mat_full$ko)
ko_cles <- data.frame(
  gene          = names(KO_CLES),
  ko            = KO_CLES,
  P_fluorescens = ifelse(is.na(idx), NA, pf[idx]),
  B_wiedmannii  = ifelse(is.na(idx), NA, bw[idx]),
  row.names = NULL
)
print(ko_cles, row.names = FALSE)
write.csv(ko_cles, "ch3_orthologues_cles.csv", row.names = FALSE)
