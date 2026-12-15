# ==============================================================================
#  00_setup.R
# ==============================================================================


# ==============================================================================
#  1. CONFIGURATION
# ==============================================================================
if (!exists("DIR_PROJET")) DIR_PROJET <- getwd()

DIR_DATA <- normalizePath(file.path(DIR_PROJET, "..", "data"), mustWork = FALSE)

DIR_R     <- file.path(DIR_PROJET, "R")
DIR_OUT   <- file.path(DIR_PROJET, "out")
DIR_FIG   <- file.path(DIR_OUT,    "figures")
DIR_TAB   <- file.path(DIR_OUT,    "tables")
DIR_CACHE <- file.path(DIR_PROJET, "cache")
DIR_LOG   <- file.path(DIR_PROJET, "logs")

for (d in c(DIR_OUT, DIR_FIG, DIR_TAB, DIR_CACHE, DIR_LOG)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# -- set.seed() ----------------------------------------------------------------
SEED <- 42
set.seed(SEED)

# -- Paramètres d'analyse ------------------------------------------------------
N_PERM       <- 999
N_PERM_RAREF <- 999
N_PERM_INNER <- 99

# -- Sorties graphiques --------------------------------------------------------
DPI_FIGURES    <- 600
MAX_PX_FIGURE  <- 40e6

# -- Comportement --------------------------------------------------------------
USE_CACHE      <- TRUE
ROUTE_OUTPUTS  <- TRUE


# ==============================================================================
#  2. LIBRAIRIES
# ==============================================================================

.pkg_requis <- c("readxl", "dplyr", "tidyr", "stringr", "vegan", "ggplot2",
                 "RColorBrewer", "gridExtra", "cowplot", "ComplexHeatmap",
                 "circlize", "viridis", "grid", "writexl", "data.table")

.pkg_optionnels <- c("omu", "pdftools", "png")
.pkg_requis <- c(.pkg_requis, "patchwork", "scales", "rmarkdown", "knitr")

.manquants <- .pkg_requis[!vapply(.pkg_requis, requireNamespace, logical(1),
                                  quietly = TRUE)]
if (length(.manquants) > 0) {
  stop("Packages manquants : ", paste(.manquants, collapse = ", "),
       "\nInstaller avec :\n  install.packages(c(",
       paste0('"', .manquants, '"', collapse = ", "), "))\n",
       "  (ComplexHeatmap vient de Bioconductor : BiocManager::install(\"ComplexHeatmap\"))")
}

invisible(lapply(.pkg_requis, library, character.only = TRUE))
for (p in .pkg_optionnels) {
  if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE)
}

cat("Setup : R", paste(R.version$major, R.version$minor, sep = "."),
    "| graine =", SEED, "\n")


# ==============================================================================
#  3. ROUTAGE DES SORTIES
# ==============================================================================

.route_out <- function(f, dir) {
  if (!isTRUE(ROUTE_OUTPUTS))                      return(f)
  if (!is.character(f) || length(f) != 1L)         return(f)
  if (is.na(f) || f == "")                         return(f)
  if (basename(f) != f)                            return(f)
  file.path(dir, f)
}

write.csv <- function(x, file = "", ...) {
  utils::write.csv(x = x, file = .route_out(file, DIR_TAB), ...)
}

write_xlsx <- function(x, path = tempfile(fileext = ".xlsx"), ...) {
  writexl::write_xlsx(x, path = .route_out(path, DIR_TAB), ...)
}


pdf <- function(file = "Rplots.pdf", ...) {
  f <- .route_out(file, DIR_FIG)
  avant <- grDevices::dev.cur()
  ouvert <- tryCatch({ grDevices::pdf(file = f, ...); TRUE },
                     error = function(e) {
                       cat("    pdf() a echoue :", conditionMessage(e), "\n")
                       FALSE })
  if (!ouvert || grDevices::dev.cur() == avant)
    stop("Impossible d'ouvrir le peripherique graphique pour ", basename(f),
         call. = FALSE)
  invisible(NULL)
}

dev.off <- function(which = grDevices::dev.cur(), ...) {
  if (which <= 1 || length(grDevices::dev.list()) == 0) return(invisible(NULL))
  grDevices::dev.off(which, ...)
}

png <- function(filename = "Rplot%03d.png", ...) {
  grDevices::png(filename = .route_out(filename, DIR_FIG), ...)
}

ggsave <- function(filename, ..., dpi = NULL) {
  ggplot2::ggsave(filename = .route_out(filename, DIR_FIG), ...,
                  dpi = if (is.null(dpi)) DPI_FIGURES else dpi)
}


# ==============================================================================
#  4. CACHE
# ==============================================================================

cache_ou_calcule <- function(cle, expr) {
  f <- file.path(DIR_CACHE, paste0(cle, ".rds"))
  if (isTRUE(USE_CACHE) && file.exists(f)) {
    cat("  [cache] ", cle, "\n", sep = "")
    return(readRDS(f))
  }
  t0  <- Sys.time()
  res <- force(expr)
  saveRDS(res, f)
  cat("  [calcul] ", cle, " (",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s)\n",
      sep = "")
  res
}


# ==============================================================================
#  5. JOURNAL DES EFFECTIFS
# ==============================================================================

.EFFECTIFS <- new.env(parent = emptyenv())
.EFFECTIFS$tbl <- data.frame(cle = character(), valeur = character(),
                             note = character(), stringsAsFactors = FALSE)

note_effectif <- function(cle, valeur, note = "") {
  .EFFECTIFS$tbl <- rbind(.EFFECTIFS$tbl,
                          data.frame(cle = cle, valeur = as.character(valeur),
                                     note = note, stringsAsFactors = FALSE))
  cat(sprintf("  n[%-38s] = %s\n", cle, valeur))
  invisible(valeur)
}

ecrire_effectifs <- function() {
  utils::write.csv(.EFFECTIFS$tbl, file.path(DIR_TAB, "00_effectifs.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")
  cat("Ecrit out/tables/00_effectifs.csv (", nrow(.EFFECTIFS$tbl), " entrees)\n",
      sep = "")
}


# ==============================================================================
#  6. ÉTIQUETTES D'AFFICHAGE
# ==============================================================================

LAB_SOURCE <- c(co            = "Consortium",
                pure          = "Isolat pur",
                KEGG_isolate  = "Reference KEGG")

etiq_source <- function(x) ifelse(x %in% names(LAB_SOURCE), LAB_SOURCE[x], x)


# ==============================================================================
#  7. AGRÉGATION KO -> VOIE / CATÉGORIE
# ==============================================================================

aggregate_by <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g) rowSums(sub_mat[, groups == g, drop = FALSE]))
}


# ==============================================================================
#  8. PALETTES ET FONCTIONS GRAPHIQUES
# ==============================================================================
# -- Season --------------------------------------------------------------------
PAL_SEASON <- c(
  "summer" = "#E8602C",
  "winter" = "#4292C6"
)

# -- Aquifer -------------------------------------------------------------------
PAL_AQUIFER <- c(
  "Rigaud"       = "#1B7837",
  "Saint-Lazare" = "#9970AB"
)

# -- Assembly source -----------------------------------------------------------
PAL_SOURCE <- c(
  "pure"         = "#D95F02",
  "co"           = "#7570B3",
  "KEGG_isolate" = "#999999"
)
SHP_SOURCE <- c("pure" = 16, "co" = 17)   

# -- Dataset -------------------------------------------------------------------
PAL_DATASET <- c(
  "Mine" = "#2C5F2E",
  "KEGG" = "#AACC44"
)
SHP_DATASET       <- c("Mine" = 16, "KEGG" = 17)
SHP_DATASET_FILL  <- c("Mine" = 21, "KEGG" = 24)

# -- Habitat -------------------------------------------------------------------
PAL_HABITAT <- c(
  "aquifer"          = "#1F78B4",
  "soil/rhizosphere" = "#33A02C"
)

# -- Functional groups ---------------------------------------------------------
PAL_MAJOR <- c(
  "Resource Gathering"     = "#2E86AB",
  "Community Interactions" = "#A23B72",
  "Stress Response"        = "#F18F01"
)


# ==============================================================================
# PCA HELPERS
# ==============================================================================

run_pca <- function(data_mat, level_name) {
  cat("\nRunning PCA at", level_name, "level...\n")
  pca     <- prcomp(data_mat, center = TRUE, scale. = FALSE)
  var_exp <- summary(pca)$importance[2, 1:2] * 100
  cat("  PC1:", round(var_exp[1], 1), "%  |  PC2:",
      round(var_exp[2], 1), "%  |  Combined:", round(sum(var_exp), 1), "%\n")
  return(pca)
}

# -- Plot: colour only ---------------------------------------------------------
plot_pca <- function(pca, meta_df, color_by, level_name, palette) {
  var_exp   <- summary(pca)$importance[2, 1:2] * 100
  scores_df <- as.data.frame(pca$x[, 1:2])
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  ggplot(scores_df, aes(x = PC1, y = PC2, color = color_by)) +
    geom_point(size = 3, alpha = 0.8) +
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    labs(title    = paste("PCA -", level_name),
         subtitle = paste("Colour:", color_by),
         x        = paste0("PC1 (", round(var_exp[1], 1), "%)"),
         y        = paste0("PC2 (", round(var_exp[2], 1), "%)"),
         color    = color_by) +
    theme_bw(base_size = 11) +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 8),
          legend.key.size  = unit(0.4, "cm"))
}

# -- Plot: colour + shape ------------------------------------------------------
plot_pca_shape <- function(pca, meta_df, color_by, level_name, palette) {
  var_exp   <- summary(pca)$importance[2, 1:2] * 100
  scores_df <- as.data.frame(pca$x[, 1:2])
  scores_df$sample   <- rownames(scores_df)
  scores_df$color_by <- meta_df[scores_df$sample, color_by]
  scores_df$Source   <- meta_df[scores_df$sample, "Source"]
  ggplot(scores_df, aes(x = PC1, y = PC2, color = color_by)) +
    geom_point(aes(shape = Source), size = 3.5, alpha = 0.85) +
    stat_ellipse(aes(group = color_by), type = "t", level = 0.95,
                 linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = palette) +
    scale_shape_manual(values = SHP_SOURCE) +
    labs(title    = paste("PCA -", level_name),
         subtitle = paste("Colour:", color_by, "| Shape: Source"),
         x        = paste0("PC1 (", round(var_exp[1], 1), "%)"),
         y        = paste0("PC2 (", round(var_exp[2], 1), "%)"),
         color    = color_by,
         shape    = "Source") +
    theme_bw(base_size = 11) +
    theme(legend.position  = "right",
          legend.text      = element_text(size = 8),
          legend.key.size  = unit(0.4, "cm"))
}

# -- Three-panel layout --------------------------------------------------------
arrange_shared_legend <- function(p1, p2, p3) {
  legend   <- get_legend(p1 + theme(legend.position = "right"))
  p1       <- p1 + theme(legend.position = "none")
  p2       <- p2 + theme(legend.position = "none")
  p3       <- p3 + theme(legend.position = "none")
  plot_row <- plot_grid(p1, p2, p3, ncol = 3, align = "hv")
  plot_grid(plot_row, legend, ncol = 2, rel_widths = c(0.85, 0.15))
}

# -- Hotelling T2 --------------------------------------------------------------
hotelling_perm <- function(mat_a, mat_b, n_perm = 999, seed = 42) {
  set.seed(seed)
  n_a  <- nrow(mat_a); n_b  <- nrow(mat_b)
  if (n_a < 2 || n_b < 2) return(list(T2 = NA, p = NA))
  
  calc_T2 <- function(x, y) {
    cx  <- colMeans(x); cy <- colMeans(y)
    nx  <- nrow(x);     ny <- nrow(y)
    S   <- ((nx - 1) * cov(x) + (ny - 1) * cov(y)) / (nx + ny - 2)
    if (det(S) < .Machine$double.eps) {
      S <- S + diag(ncol(S)) * 1e-8
    }
    d   <- cx - cy
    as.numeric(t(d) %*% solve(S) %*% d * nx * ny / (nx + ny))
  }
  
  obs_T2  <- calc_T2(mat_a, mat_b)
  combined <- rbind(mat_a, mat_b)
  labels   <- c(rep("a", n_a), rep("b", n_b))
  
  perm_T2 <- replicate(n_perm, {
    perm    <- sample(labels)
    calc_T2(combined[perm == "a", , drop = FALSE],
            combined[perm == "b", , drop = FALSE])
  })
  
  p_val <- mean(perm_T2 >= obs_T2)
  list(T2 = round(obs_T2, 4), p = p_val,
       n_a = n_a, n_b = n_b)
}


# ==============================================================================
# HEATMAP HELPERS
# ==============================================================================
# -- Major group definitions ---------------------------------------------------
major_groups <- list(
  "Resource Gathering" = c(
    "CARBON CATABOLISM PATHWAYS", "CENTRAL METABOLISM", "ENERGY METABOLISM",
    "NITROGEN METABOLISM", "PHOSPHORUS METABOLISM", "SULFUR METABOLISM",
    "TRANSPORTERS", "METABOLIC PATHWAYS", "ANABOLIC PATHWAYS", "BIOSYNTHESIS"
  ),
  "Community Interactions" = c(
    "ENVIRONMENTAL INFORMATION PROCESSING", "GENETIC PROCESSES",
    "CELLULAR PROCESSES", "CELLULAR STRUCTURE", "VIRUSES"
  ),
  "Stress Response" = c(
    "DEFENSE MECANISMS & STRESS REPONSES", "OTHERS"
  )
)

cat_to_major <- setNames(
  rep(names(major_groups), sapply(major_groups, length)),
  unlist(major_groups)
)

get_major_group <- function(cats) {
  mg       <- cat_to_major[as.character(cats)]
  mg[is.na(mg)] <- "Stress Response"
  as.character(mg)
}

# -- Heatmap body colour scale -------------------------------------------------
body_col <- colorRamp2(
  seq(-3, 3, length.out = 9),
  viridis(9, option = "viridis")
)

# -- Palette subset ------------------------------------------------------------
safe_colors <- function(values, palette) {
  present <- sort(unique(as.character(na.omit(values))))
  present <- present[present %in% names(palette)]
  palette[present]
}

# -- Aggregate KOs -------------------------------------------------------------
aggregate_heatmap <- function(mat_s_x_ko, grouping_col, meta_ko) {
  groups  <- meta_ko[[grouping_col]]
  keep    <- !is.na(groups)
  sub_mat <- mat_s_x_ko[, keep]
  groups  <- groups[keep]
  sapply(unique(groups), function(g)
    rowSums(sub_mat[, groups == g, drop = FALSE]))
}


# -- Main heatmap function -----------------------------------------------------

plot_complex_heatmap <- function(data_mat, meta_sub, top_n, feat_label,
                                 filename, meta_ko = NULL) {
  
  feature_var <- apply(data_mat, 2, var)
  top_ids     <- names(sort(feature_var, decreasing = TRUE))[
    seq_len(min(top_n, ncol(data_mat)))]
  plot_mat    <- t(data_mat[, top_ids])
  
  if (!is.null(meta_ko) && feat_label == "Function") {
    fn <- meta_ko$Function[match(top_ids, meta_ko$ko)]
    fn <- ifelse(!is.na(fn) & nchar(trimws(fn)) > 0, fn, top_ids)
    fn <- ifelse(nchar(fn) > 55, paste0(substr(fn, 1, 52), "..."), fn)
    rownames(plot_mat) <- fn
    row_cats <- meta_ko$Category[match(top_ids, meta_ko$ko)]
    
  } else if (!is.null(meta_ko) && feat_label == "Pathway") {
    row_cats <- sapply(top_ids, function(p) {
      cx <- meta_ko$Category[!is.na(meta_ko$Pathway) & meta_ko$Pathway == p]
      if (length(cx) == 0) return(NA)
      names(sort(table(cx), decreasing = TRUE))[1]
    })
  } else {
    row_cats <- rep(NA, nrow(plot_mat))
  }
  
  row_cats  <- ifelse(is.na(row_cats) | trimws(row_cats) == "",
                      "OTHERS", as.character(row_cats))
  row_major <- get_major_group(row_cats)
  row_split <- factor(row_major, levels = names(PAL_MAJOR))
  
  sample_var   <- apply(plot_mat, 2, var)
  keep_samples <- intersect(colnames(plot_mat)[sample_var > 0],
                            rownames(meta_sub))
  plot_mat <- plot_mat[, keep_samples, drop = FALSE]
  meta_sub <- meta_sub[keep_samples, , drop = FALSE]
  cat("  Samples after variance filter:", ncol(plot_mat), "\n")
  
  if (ncol(plot_mat) < 2) {
    cat("  Skipping - not enough samples\n"); return(invisible(NULL))
  }
  
  col_split <- factor(
    paste(meta_sub$Aquifer, meta_sub$Season, sep = "\n"),
    levels = c(
      paste(aquifers[1], seasons[1], sep = "\n"),
      paste(aquifers[1], seasons[2], sep = "\n"),
      paste(aquifers[2], seasons[1], sep = "\n"),
      paste(aquifers[2], seasons[2], sep = "\n")
    )
  )
  
  top_ann <- HeatmapAnnotation(
    Aquifer = meta_sub$Aquifer,
    Season  = meta_sub$Season,
    col     = list(
      Aquifer = safe_colors(meta_sub$Aquifer, PAL_AQUIFER),
      Season  = safe_colors(meta_sub$Season,  PAL_SEASON)
    ),
    show_annotation_name     = FALSE,
    show_legend              = TRUE,
    annotation_legend_param  = list(
      Aquifer = list(title = "Aquifer"),
      Season  = list(title = "Season")
    )
  )
  
  bot_ann <- HeatmapAnnotation(
    Genus = anno_text(
      meta_sub$Genus,
      rot  = 90, just = "right",
      gp   = gpar(fontsize = 7, fontface = "bold")
    ),
    show_annotation_name = FALSE
  )
  
  left_ann <- rowAnnotation(
    Group = row_split,
    col   = list(Group = PAL_MAJOR),
    show_annotation_name = FALSE,
    show_legend          = TRUE,
    width                = unit(3, "mm")
  )
  
  n_cols <- ncol(plot_mat); n_rows <- nrow(plot_mat)
  cell_w <- max(3, min(8,  120 / n_cols))
  cell_h <- max(4, min(10, 150 / n_rows))
  row_fs <- max(5, min(9, cell_h * 1.1))
  
  ht <- Heatmap(
    plot_mat,
    name              = "CLR",
    col               = body_col,
    top_annotation    = top_ann,
    bottom_annotation = bot_ann,
    left_annotation   = left_ann,
    row_split         = row_split,
    column_split      = col_split,
    cluster_rows             = TRUE,
    cluster_columns          = TRUE,
    cluster_row_slices       = FALSE,
    cluster_column_slices    = FALSE,
    show_row_dend            = FALSE,
    show_column_dend         = FALSE,
    show_column_names        = FALSE,
    show_row_names           = TRUE,
    width                    = unit(n_cols * cell_w, "mm"),
    height                   = unit(n_rows * cell_h, "mm"),
    row_names_gp             = gpar(fontsize = row_fs, fontface = "bold"),
    row_title_gp             = gpar(fontsize = 9,  fontface = "bold"),
    column_title_gp          = gpar(fontsize = 10, fontface = "bold"),
    border                   = TRUE,
    row_gap                  = unit(2, "mm"),
    column_gap               = unit(2, "mm"),
    heatmap_legend_param     = list(title         = "CLR value",
                                    legend_height  = unit(3, "cm"))
  )
  
  margin_w <- 5; margin_h <- 3.5
  pdf_w    <- (n_cols * cell_w) / 25.4 + margin_w
  pdf_h    <- (n_rows * cell_h) / 25.4 + margin_h
  pdf(filename, width = pdf_w, height = pdf_h)
  draw(ht, merge_legend = TRUE,
       heatmap_legend_side    = "right",
       annotation_legend_side = "right",
       padding = unit(c(2, 2, 2, 2), "mm"))
  dev.off()
  cat("  Saved", filename,
      "(", round(pdf_w, 1), "x", round(pdf_h, 1), "inches)\n")
}


# ==============================================================================
#  9. GARDE DE DÉPENDANCE
# ==============================================================================

exiger <- function(module, prealable, objets) {
  absents <- objets[!vapply(objets, exists, logical(1), where = globalenv())]
  if (length(absents) == 0) return(invisible(TRUE))
  stop(module, " a besoin d'objets qui n'existent pas encore : ",
       paste(absents, collapse = ", "), "\n",
       "  Lancer d'abord : ", prealable, "\n",
       "  Par exemple : lancer(c(\"", prealable, "\", \"", module, "\"))",
       call. = FALSE)
}

# ==============================================================================
#  10. COLLECTEUR BETADISPER
# ==============================================================================

.BETADISPER <- new.env(parent = emptyenv())
.BETADISPER$tbl <- data.frame(analyse = character(), niveau = character(),
                              facteur = character(), n_groupes = integer(),
                              p = numeric(), homogeneite = character(),
                              stringsAsFactors = FALSE)

noter_betadisper <- function(analyse, niveau, facteur, p, n_groupes = NA) {
  .BETADISPER$tbl <- rbind(.BETADISPER$tbl, data.frame(
    analyse = analyse, niveau = niveau, facteur = facteur,
    n_groupes = as.integer(n_groupes), p = as.numeric(p),
    homogeneite = ifelse(is.na(p), "NA",
                         ifelse(p > 0.05, "respectee", "VIOLEE")),
    stringsAsFactors = FALSE))
  invisible(p)
}

ecrire_betadisper <- function() {
  if (nrow(.BETADISPER$tbl) == 0) {
    cat("Aucun test betadisper enregistre.\n"); return(invisible(NULL))
  }
  utils::write.csv(.BETADISPER$tbl,
                   file.path(DIR_TAB, "00_betadisper.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")
  cat("Ecrit out/tables/00_betadisper.csv (", nrow(.BETADISPER$tbl),
      " tests)\n", sep = "")
}

# ==============================================================================
#  11. INSTANTANÉ DE SESSION
# ==============================================================================

FICHIER_SESSION <- file.path(DIR_CACHE, "session_complete.rds")

sauvegarder_session <- function() {
  noms <- ls(envir = globalenv())
  noms <- noms[!grepl("^\\.", noms)]
  noms <- noms[!vapply(noms, function(n)
    is.function(get(n, envir = globalenv())), logical(1))]
  obj <- mget(noms, envir = globalenv())
  cat("Sauvegarde de la session...\n"); utils::flush.console()
  saveRDS(obj, FICHIER_SESSION, compress = FALSE)
  cat("Session sauvegardee :", length(noms), "objets, ",
      round(file.size(FICHIER_SESSION) / 1e6, 1), "Mo\n")
  cat("Rechargement en quelques secondes avec : source(\"session.R\")\n")
}

charger_session <- function() {
  if (!file.exists(FICHIER_SESSION))
    stop("Aucun instantane. Lancer master.R une fois d'abord.", call. = FALSE)
  obj <- readRDS(FICHIER_SESSION)
  list2env(obj, envir = globalenv())
  cat("Session rechargee :", length(obj), "objets.\n")
  invisible(names(obj))
}

# ==============================================================================
#  12. PERMANOVA DES ANALYSES DE RÉVISION
# ==============================================================================

permanova_revision <- function(d, meta, analyse, niveau) {
  meta <- meta[labels(d), , drop = FALSE]
  set.seed(SEED)
  res <- adonis2(d ~ Genus + Aquifer + Season, data = meta,
                 permutations = N_PERM, by = "margin")
  data.frame(analyse   = analyse,
             niveau    = niveau,
             n_genomes = nrow(meta),
             n_genres  = length(unique(meta$Genus)),
             facteur   = rownames(res)[1:3],
             Df        = res$Df[1:3],
             R2        = round(res$R2[1:3], 4),
             F         = round(res$F[1:3], 3),
             p         = res$`Pr(>F)`[1:3],
             stringsAsFactors = FALSE)
}

cat("Setup : palettes et helpers charges.\n")
