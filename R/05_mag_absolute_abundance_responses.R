###############################################################################
# 05 — Genome-level drought responses from calibrated absolute MAG abundances
#
# Calibrated absolute MAG abundances are used to calculate, for each genome at
# each time point, a log2 fold-change against the same genome across the
# time-matched control samples. A genome is classified as drought-increased
# where log2FC > 2 and drought-decreased where log2FC < -2, a four-fold change.
#
# The proportions of drought-increased and drought-decreased genomes are then
# compared between the rhizosphere and bulk soil at each time point using
# two-proportion z-tests.
#
# Produces:
#   Fig. 2a  per-genome log2FC across the experimental timeline (rhizosphere)
#   Fig. 2b  percentage of responsive genomes per compartment and time point,
#            with the z-test significance heatmap
#
# Inputs:
#   Genome_abundances/genome_absolute_abundances.rhizo.tsv
#   Genome_abundances/genome_absolute_abundances.soil.tsv
#   Genome_abundances/genome_abund_metadata.txt   Sample, Sample_type,
#                                                 Treatment, Time_point
#
# Outputs (RESULTS_DIR):
#   genome_log2FC_per_timepoint.tsv
#   genome_response_classification.tsv
#   responsive_genome_proportions.tsv
#   compartment_proportion_ztests.tsv
#   Fig2a_genome_log2FC.pdf
#   Fig2b_compartment_proportions.pdf
###############################################################################

library(tidyverse)
library(ggrepel)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

ABS_RHIZO <- file.path(DATA_DIR, "Genome_abundances", "genome_absolute_abundances.rhizo.tsv")
ABS_SOIL  <- file.path(DATA_DIR, "Genome_abundances", "genome_absolute_abundances.soil.tsv")
META_FILE <- file.path(DATA_DIR, "Genome_abundances", "genome_abund_metadata.txt")

FC_THRESH   <- 2            # |log2FC| > 2, a four-fold change
N_LABEL     <- 10           # most extreme genomes labelled in Fig. 2a
TIME_LEVELS <- paste0("T", 0:6)

# Significance is marked on the Benjamini-Hochberg adjusted p-values
SIG_COLUMN <- "qval"

COMPARTMENTS <- c(Rhizosphere = "Rhizosphere", Soil = "Bulk soil")

response_colours <- c(increased = "#2166AC",   # blue
                      decreased = "#B2182B",   # red
                      both      = "#762A83",   # purple: crossed both thresholds
                      none      = "grey75")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
metadata <- read.delim(META_FILE, stringsAsFactors = FALSE) %>%
  select(Sample, Sample_type, Treatment, Time_point)

read_abundance <- function(path) {
  read.delim(path, check.names = FALSE) %>%
    pivot_longer(-Genome, names_to = "Sample", values_to = "Abundance")
}

abundance <- bind_rows(read_abundance(ABS_RHIZO), read_abundance(ABS_SOIL)) %>%
  inner_join(metadata, by = "Sample") %>%
  mutate(Time_point  = factor(Time_point,  levels = TIME_LEVELS),
         Sample_type = factor(Sample_type, levels = names(COMPARTMENTS)))

## ------------------------------------------------- per-genome log2FC -------
# Baseline (T0) samples enter the figure as an anchor at log2FC = 0.
log2fc <- abundance %>%
  filter(Time_point != "T0", Treatment %in% c("Control", "Drought")) %>%
  group_by(Sample_type, Genome, Time_point, Treatment) %>%
  summarise(mean_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Treatment, values_from = mean_abund) %>%
  rename(Control_mean = Control, Drought_mean = Drought) %>%
  mutate(log2FC = case_when(
    is.na(Control_mean) | is.na(Drought_mean) ~ NA_real_,
    Control_mean == 0 & Drought_mean == 0     ~ 0,
    Control_mean == 0 | Drought_mean == 0     ~ NA_real_,
    TRUE ~ log2(Drought_mean / Control_mean)),
    timepoint_class = case_when(
      log2FC >  FC_THRESH ~ "increased",
      log2FC < -FC_THRESH ~ "decreased",
      !is.na(log2FC)      ~ "none",
      TRUE                ~ NA_character_))

write_tsv(log2fc, file.path(RESULTS_DIR, "genome_log2FC_per_timepoint.tsv"))

# Genome-level classification: crossing a threshold at any time point.
genome_class <- log2fc %>%
  group_by(Sample_type, Genome) %>%
  summarise(up   = any(log2FC >  FC_THRESH, na.rm = TRUE),
            down = any(log2FC < -FC_THRESH, na.rm = TRUE),
            max_log2FC = suppressWarnings(max(log2FC, na.rm = TRUE)),
            min_log2FC = suppressWarnings(min(log2FC, na.rm = TRUE)),
            .groups = "drop") %>%
  mutate(across(c(max_log2FC, min_log2FC), ~ if_else(is.finite(.x), .x, NA_real_)),
         response = case_when(up & down ~ "both",
                              up        ~ "increased",
                              down      ~ "decreased",
                              TRUE      ~ "none"))

write_tsv(genome_class, file.path(RESULTS_DIR, "genome_response_classification.tsv"))

## ---------------------------------- Fig. 2a: rhizosphere log2FC timelines --
fc_values <- log2fc %>%
  filter(Sample_type == "Rhizosphere") %>%
  select(Genome, Time_point, log2FC)

# Every genome is anchored at log2FC = 0.
fc_rhizo <- fc_values %>%
  bind_rows(tibble(Genome = unique(fc_values$Genome),
                   Time_point = "T0", log2FC = 0)) %>%
  mutate(Time_point = factor(Time_point, levels = TIME_LEVELS)) %>%
  left_join(genome_class %>% filter(Sample_type == "Rhizosphere") %>%
              select(Genome, response),
            by = "Genome")

# The most extreme genomes in each direction are labelled at their own peak.
extremes <- fc_rhizo %>%
  filter(!is.na(log2FC)) %>%
  group_by(Genome) %>%
  slice_max(abs(log2FC), n = 1, with_ties = FALSE) %>%
  ungroup()

label_data <- bind_rows(slice_max(extremes, log2FC, n = N_LABEL, with_ties = FALSE),
                        slice_min(extremes, log2FC, n = N_LABEL, with_ties = FALSE)) %>%
  distinct(Genome, .keep_all = TRUE)

fig2a <- ggplot() +
  geom_line(data = filter(fc_rhizo, response == "none"),
            aes(Time_point, log2FC, group = Genome),
            colour = response_colours[["none"]], alpha = 0.3, linewidth = 0.2) +
  geom_line(data = filter(fc_rhizo, response != "none"),
            aes(Time_point, log2FC, group = Genome, colour = response),
            alpha = 0.4, linewidth = 0.2) +
  geom_hline(yintercept = c(-FC_THRESH, FC_THRESH),
             linetype = "dotted", colour = "grey25", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.3) +
  geom_text_repel(data = label_data,
                  aes(Time_point, log2FC, label = Genome),
                  colour = "black", size = 2.4,
                  segment.colour = response_colours[label_data$response],
                  segment.size = 0.3, min.segment.length = 0,
                  box.padding = 0.5, point.padding = 0.3, max.overlaps = 20,
                  direction = "y", hjust = 0, xlim = c(NA, Inf), seed = 1) +
  scale_colour_manual(values = response_colours, guide = "none") +
  scale_x_discrete(expand = expansion(mult = c(0.02, 0.25))) +
  labs(x = "Time point",
       y = expression(Log[2]~"fold-change in absolute genome abundance")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.1),
        axis.ticks = element_line(colour = "black", linewidth = 0.1))

## --------------------- responsive proportions and two-proportion z-tests ---
proportions <- log2fc %>%
  filter(!is.na(timepoint_class)) %>%
  count(Sample_type, Time_point, timepoint_class, name = "n") %>%
  group_by(Sample_type, Time_point) %>%
  mutate(n_tested = sum(n), pct = 100 * n / n_tested) %>%
  ungroup()

write_tsv(proportions, file.path(RESULTS_DIR, "responsive_genome_proportions.tsv"))

counts <- proportions %>%
  filter(timepoint_class != "none") %>%
  select(Sample_type, Time_point, timepoint_class, n, n_tested) %>%
  pivot_wider(names_from = Sample_type, values_from = c(n, n_tested)) %>%
  drop_na()

ztests <- counts %>%
  rowwise() %>%
  mutate(test = list(prop.test(c(n_Rhizosphere, n_Soil),
                               c(n_tested_Rhizosphere, n_tested_Soil),
                               correct = FALSE)),
         prop_rhizosphere = n_Rhizosphere / n_tested_Rhizosphere,
         prop_bulk_soil   = n_Soil / n_tested_Soil,
         z    = sign(prop_rhizosphere - prop_bulk_soil) *
           sqrt(unname(test$statistic)),
         pval = test$p.value) %>%
  ungroup() %>%
  select(-test) %>%
  group_by(timepoint_class) %>%
  mutate(qval = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  mutate(stars = cut(.data[[SIG_COLUMN]],
                     breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                     labels = c("***", "**", "*", "ns")),
         sig_band = cut(.data[[SIG_COLUMN]],
                        breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                        labels = c("p < 0.001", "p < 0.01", "p < 0.05", "ns")))

print(as.data.frame(ztests), row.names = FALSE, digits = 3)
write_tsv(ztests, file.path(RESULTS_DIR, "compartment_proportion_ztests.tsv"))

## ------------------------------- Fig. 2b: bars plus significance heatmap ---
bar_data <- proportions %>%
  filter(timepoint_class != "none") %>%
  mutate(timepoint_class = factor(timepoint_class,
                                  levels = c("increased", "decreased")),
         Compartment = factor(COMPARTMENTS[as.character(Sample_type)],
                              levels = unname(COMPARTMENTS)))

p_bars <- ggplot(bar_data, aes(Time_point, pct, fill = timepoint_class)) +
  geom_col() +
  facet_wrap(~ Compartment, ncol = 2) +
  scale_fill_manual(values = c(increased = response_colours[["increased"]],
                               decreased = response_colours[["decreased"]]),
                    breaks = c("increased", "decreased"),
                    labels = parse(text = c(
                      sprintf("Increased~(log[2]*FC > %g)",  FC_THRESH),
                      sprintf("Decreased~(log[2]*FC < -%g)", FC_THRESH))),
                    name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Time point", y = "Percentage of genomes") +
  theme_minimal(base_size = 9) +
  theme(panel.grid      = element_blank(),
        axis.line       = element_line(colour = "black", linewidth = 0.1),
        axis.ticks      = element_line(colour = "black", linewidth = 0.1),
        strip.text      = element_text(face = "bold", size = 9),
        legend.position = "bottom",
        legend.text     = element_text(size = 8),
        legend.key.size = unit(0.8, "lines"))

p_sig <- ggplot(ztests, aes(Time_point,
                            factor(timepoint_class,
                                   levels = c("decreased", "increased")))) +
  geom_tile(aes(fill = sig_band), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = if_else(stars == "ns", "", as.character(stars))),
            colour = "white", size = 2.8, vjust = 0.78) +
  scale_fill_viridis_d(
    option = "viridis", direction = 1, drop = FALSE,
    name = expression(atop(bolditalic(p)~bold("values"),
                           scriptstyle("(prop. test, FDR-adj)"))),
    labels = parse(text = c('italic(p)~"< 0.001"', 'italic(p)~"< 0.01"',
                            'italic(p)~"< 0.05"', '"ns"'))) +
  scale_y_discrete(labels = c(decreased = "Decreased", increased = "Increased")) +
  labs(x = NULL, y = NULL,
       caption = "Rhizosphere vs bulk soil, two-proportion z-test") +
  theme_minimal(base_size = 9) +
  theme(panel.grid      = element_blank(),
        axis.ticks      = element_blank(),
        plot.caption    = element_text(size = 7, hjust = 0),
        legend.key.size = unit(0.45, "cm"),
        legend.title    = element_text(size = 8),
        legend.text     = element_text(size = 8, hjust = 0))

fig2b <- plot_grid(p_bars, p_sig, ncol = 1, align = "v", axis = "lr",
                   rel_heights = c(3, 1.4))

# View plots
fig2a
fig2b

# Save plots
save_plot(file.path(RESULTS_DIR, "Fig2a_genome_absolute_abundances.pdf"), fig2a,
          base_height = 5, base_width = 6)
save_plot(file.path(RESULTS_DIR, "Fig2b_compartment_proportions.pdf"), fig2b,
          base_height = 5, base_width = 6)


