# ==============================================================================
#  31_ch3_courbes.R
# ==============================================================================

cat("\n------------------------------------------------------------------\n 31_ch3_courbes.R\n------------------------------------------------------------------\n")

# -- Données -------------------------------------------------------------------
lire_courbes <- function(f) {
  d <- read.csv(chemin_donnees(f), stringsAsFactors = FALSE)
  d$Time <- as.numeric(d$Time)
  d$OD   <- as.numeric(d$OD)
  d[!is.na(d$Time) & !is.na(d$OD), ]
}

resumer <- function(d, y) {
  d %>%
    group_by(Condition, Time) %>%
    summarise(moy = mean(.data[[y]]), et = sd(.data[[y]]), .groups = "drop")
}

directe   <- lire_courbes("raw_direct.csv")
indirecte <- lire_courbes("raw_indirect.csv") %>%
  group_by(Condition, Replicat) %>%
  mutate(dOD = OD - OD[which.min(Time)]) %>%
  ungroup()

# -- Style ---------------------------------------------------------------------
theme_courbes <- theme_classic(base_size = 10) +
  theme(panel.border      = element_rect(fill = NA, colour = "black", linewidth = 0.5),
        axis.line         = element_blank(),
        axis.text         = element_text(colour = "black"),
        axis.ticks        = element_line(colour = "black"),
        plot.title        = element_text(hjust = 0.5, size = 12),
        legend.position   = c(0.02, 0.98),
        legend.justification = c(0, 1),
        legend.title      = element_blank(),
        legend.background = element_blank(),
        legend.key        = element_blank(),
        legend.key.width  = unit(8, "mm"))

tracer <- function(s, couleurs, etiquettes, epaisseur) {
  s$Condition <- factor(s$Condition, levels = names(couleurs))
  ggplot(s, aes(Time, moy, colour = Condition, fill = Condition)) +
    geom_ribbon(aes(ymin = moy - et, ymax = moy + et), alpha = 0.2, colour = NA) +
    geom_line(linewidth = epaisseur) +
    scale_colour_manual(values = couleurs, labels = etiquettes) +
    scale_fill_manual(values = couleurs, labels = etiquettes) +
    guides(fill = "none") +
    theme_courbes
}

# ==============================================================================
#  FIGURE : COCULTURE DIRECTE
# ==============================================================================
COUL_DIR <- c(Bacillus = "#1f77b4", Pseudomonas = "#ff7f0e", Coculture = "#2ca02c")
LAB_DIR  <- c(Bacillus = "Bacillus", Pseudomonas = "Pseudomonas",
              Coculture = "Pseudomonas + Bacillus")

fig32 <- tracer(resumer(directe, "OD"), COUL_DIR, LAB_DIR, 0.7) +
  scale_x_continuous(breaks = seq(0, 70, 10)) +
  scale_y_continuous(breaks = seq(0.04, 0.16, 0.02),
                     labels = function(x) sprintf("%.2f", x)) +
  coord_cartesian(xlim = c(0, 68.5), ylim = c(0.03, 0.161)) +
  labs(title = "Direct interaction growth curves", x = "Time (h)", y = "OD")

ggsave("Figure_3-2_coculture_directe.pdf", fig32, width = 6, height = 4)
ggsave("Figure_3-2_coculture_directe.png", fig32, width = 6, height = 4, dpi = 300)

# ==============================================================================
#  FIGURE : COCULTURE INDIRECTE
# ==============================================================================
COUL_IND <- c(Bacillus                 = "#1f77b4",
              Bacillus_surnPseudomonas = "#ff7f0e",
              Pseudomonas              = "#2ca02c",
              Pseudomonas_surnBacillus = "#d62728")
LAB_IND  <- c(Bacillus                 = "Bacillus",
              Bacillus_surnPseudomonas = "Bacillus in Pseudomonas supernatant",
              Pseudomonas              = "Pseudomonas",
              Pseudomonas_surnBacillus = "Pseudomonas in Bacillus supernatant")

fig33 <- tracer(resumer(indirecte, "dOD"), COUL_IND, LAB_IND, 1.1) +
  geom_hline(yintercept = 0, colour = "#1f77b4", linewidth = 0.45) +
  scale_x_continuous(breaks = seq(0, 50, 10)) +
  scale_y_continuous(breaks = seq(0, 0.03, 0.005),
                     labels = function(x) sprintf("%.3f", x)) +
  labs(title = "Cross-supernatant growth response at 12°C (mean ± SD, n=3)",
       x = "Time (hours)", y = "ΔOD (relative to t=0)") +
  theme(legend.text = element_text(size = 8.5))

ggsave("Figure_3-3_coculture_indirecte.pdf", fig33, width = 7.1, height = 4.4,
       device = cairo_pdf)
ggsave("Figure_3-3_coculture_indirecte.png", fig33, width = 7.1, height = 4.4, dpi = 300)
