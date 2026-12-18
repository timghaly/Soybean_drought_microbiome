###############################################################################
# 07 — Time-adjusted association between Trinickia and plant host biomass
#      during drought
#
# Trinickia relative abundances (SingleM genus profiles) are compared with
# above- and below-ground plant dry weights across the drought-phase
# rhizosphere samples (T1-T3, n = 9).
#
# Both plant biomass and microbial abundance change over this interval, so
# variation driven by sampling time point is removed first: natural
# log-transformed Trinickia relative abundance and each plant dry weight are
# regressed separately against sampling time point, and the residuals, which
# carry the variation independent of time, are then correlated using Spearman
# rank correlations.
#
# Produces:
#   Fig. 5    time-adjusted association with below-ground dry weight
#   Fig. S12  the same for above-ground dry weight
#
# Inputs:
#   Plant_growth_Trinickia_data.txt   one row per drought-phase rhizosphere
#                                     sample, with columns Sample, Treatment,
#                                     Treatment_phase, Time_point,
#                                     Trinickia_rel_abund,
#                                     Above_ground_plant_weight_g,
#                                     Below_ground_plant_weight_g
#
# Outputs (RESULTS_DIR):
#   trinickia_biomass_residuals.tsv
#   trinickia_biomass_spearman.tsv
#   Fig5_trinickia_below_ground.pdf
#   FigS12_trinickia_above_ground.pdf
###############################################################################

library(tidyverse)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

PLANT_FILE <- file.path(DATA_DIR, "Plant_growth_Trinickia_data.txt")

DROUGHT_TIMEPOINTS <- c("T1", "T2", "T3")
TP_COLOURS <- c(T1 = "#E69F00", T2 = "#D55E00", T3 = "#56B4E9")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
# Drought-arm rhizosphere samples taken during the drought phase only.
drought <- read_tsv(PLANT_FILE, show_col_types = FALSE) %>%
  filter(Treatment == "Drought", Treatment_phase == "Drought",
         Time_point %in% DROUGHT_TIMEPOINTS) %>%
  mutate(Time_point    = factor(Time_point, levels = DROUGHT_TIMEPOINTS),
         log_Trinickia = log(Trinickia_rel_abund))

message(sprintf("Drought-phase rhizosphere samples: %d across %d harvests",
                nrow(drought), n_distinct(drought$Time_point)))

## ------------------------------------------------------- time adjustment ---
# Each variable is regressed on sampling time point alone; the residuals are
# the part of each variable that is not explained by when the pot was
# harvested. Correlating the residuals therefore removes the shared trend of
# plants growing and Trinickia accumulating over the drought period.
time_adjusted <- function(y, time) {
  as.numeric(resid(lm(y ~ time, na.action = na.exclude)))
}

drought <- drought %>%
  mutate(resid_trinickia = time_adjusted(log_Trinickia, Time_point),
         resid_above     = time_adjusted(Above_ground_plant_weight_g, Time_point),
         resid_below     = time_adjusted(Below_ground_plant_weight_g, Time_point))

write_tsv(drought, file.path(RESULTS_DIR, "trinickia_biomass_residuals.tsv"))

## ----------------------------------------------------------- correlations --
spearman_above <- cor.test(drought$resid_trinickia, drought$resid_above,
                           method = "spearman")
spearman_below <- cor.test(drought$resid_trinickia, drought$resid_below,
                           method = "spearman")

spearman_table <- tibble(
  trait = c("Above-ground dry weight", "Below-ground dry weight"),
  n     = nrow(drought),
  rho   = c(spearman_above$estimate, spearman_below$estimate),
  pval  = c(spearman_above$p.value,  spearman_below$p.value)
)

print(as.data.frame(spearman_table), row.names = FALSE, digits = 3)
write_tsv(spearman_table, file.path(RESULTS_DIR, "trinickia_biomass_spearman.tsv"))

## -------------------------------------------------------------------- plot -
partial_panel <- function(resid_y, ylab, test) {
  ggplot(drought, aes(resid_trinickia, .data[[resid_y]], colour = Time_point)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_smooth(aes(resid_trinickia, .data[[resid_y]]), method = "lm", se = FALSE,
                colour = "grey40", linetype = "dashed", linewidth = 0.5,
                formula = y ~ x, inherit.aes = FALSE) +
    geom_point(size = 2) +
    scale_colour_manual(values = TP_COLOURS, name = "Time point") +
    labs(x = "log Trinickia relative abundance, time removed",
         y = ylab,
         subtitle = sprintf("Spearman's rho = %.2f, p = %.3f",
                            test$estimate, test$p.value)) +
    theme_cowplot(font_size = 10) +
    theme(axis.line     = element_line(colour = "black", linewidth = 0.1),
          axis.ticks    = element_line(colour = "black", linewidth = 0.1),
          axis.title    = element_text(size = 9),
          axis.text     = element_text(size = 7),
          plot.subtitle = element_text(size = 9),
          legend.position = "right",
          legend.title  = element_text(size = 8),
          legend.text   = element_text(size = 7))
}

fig5 <- partial_panel("resid_below",
                      "Below-ground dry weight, time removed",
                      spearman_below)

fig_s12 <- partial_panel("resid_above",
                         "Above-ground dry weight, time removed",
                         spearman_above)

# View plots
fig5
fig_s12

# Save plots
save_plot(file.path(RESULTS_DIR, "Fig5_trinickia_below_ground.pdf"), fig5,
          base_height = 3.2, base_asp = 1.5)
save_plot(file.path(RESULTS_DIR, "FigS12_trinickia_above_ground.pdf"), fig_s12,
          base_height = 3.2, base_asp = 1.5)

