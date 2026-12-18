###############################################################################
# 01 — Alpha- and beta-diversity of taxonomic and functional composition
#      in rhizosphere and bulk soil communities
#
# Produces:
#   Fig. 1a  difference in gravimetric soil water content (control - drought)
#   Fig. 1b  taxonomic beta-diversity distance (drought vs control)
#   Fig. 1c  functional beta-diversity distance (drought vs control)
#   Fig. 1d  taxonomic Shannon diversity
#   Fig. 1e  functional Shannon diversity
#   Fig. 1f  average prokaryotic genome size
#   and the equivalent panels for bulk soil (Supplementary Fig. S3).
#
# Taxonomic metrics are the mean across 14 universal ribosomal protein marker
# OTU tables (SingleM, TSS-normalised). Functional metrics are computed on
# community-level (unstratified) HUMAnN 3 pathway relative abundances.
#
# Inputs:
#   sample_metadata.txt                        Sample, Sample_type, Treatment,
#                                              Time_point, GWC_perc
#   OTU_tables/TSS_normalised_<marker>_OTU_table.txt   (14 files)
#   humann3/All_pathabundance_unstratified.Rhizosphere.tsv
#   humann3/All_pathabundance_unstratified.Bulk_soil.tsv
#   SingleM/All.prokaryotic_fraction.tsv
#
# Outputs (RESULTS_DIR):
#   alpha_diversity_per_sample.tsv
#   beta_diversity_between_group_distances.tsv
#   diversity_summary_by_timepoint.tsv
#   Fig1_rhizosphere_diversity.pdf
#   FigS3_bulk_soil_diversity.pdf
###############################################################################

library(tidyverse)
library(vegan)
library(data.table)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

META_FILE   <- file.path(DATA_DIR, "sample_metadata.txt")
OTU_DIR     <- file.path(DATA_DIR, "OTU_tables")
PROKFRAC_FILE <- file.path(DATA_DIR, "SingleM", "All.prokaryotic_fraction.tsv")

# Community-level HUMAnN 3 pathway tables, one per compartment.
HUMANN_FILES <- c(
  Rhizosphere = file.path(DATA_DIR, "humann3", "All_pathabundance_unstratified.Rhizosphere.tsv"),
  Soil        = file.path(DATA_DIR, "humann3", "All_pathabundance_unstratified.Bulk_soil.tsv")
)

# The 14 universal ribosomal protein markers used for taxonomic diversity.
MARKERS <- c("L11_rplK", "L14b_L23e_rplN", "L16_L10E_rplP", "L2_rplB",
             "L3_rplC", "L5_rplE", "L6_rplF", "S10_rpsJ", "S12_S23",
             "S15P_S13e", "S19_rpsS", "S2_rpsB", "S5", "S7")

# Bray-Curtis distances are averaged with equal weight
SHANNON_AVERAGE <- "running"

otu_file <- function(marker) {
  file.path(OTU_DIR, sprintf("TSS_normalised_%s_OTU_table.txt", marker))
}

TIME_LEVELS   <- paste0("T", 0:6)
BASELINE_TIME <- "T0"            # sampled one day before drought initiation

# Internal compartment labels (as in the metadata) and their display names.
COMPARTMENTS <- c(Rhizosphere = "Rhizosphere", Soil = "Bulk soil")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
metadata <- read.delim(META_FILE, stringsAsFactors = FALSE) %>%
  mutate(Time_point = factor(Time_point, levels = TIME_LEVELS))

samples_of <- function(compartment) {
  metadata %>% filter(Sample_type == compartment) %>% pull(Sample)
}

# Community-level HUMAnN 3 pathway table: samples as rows, pathways as columns.
read_pathway_matrix <- function(path) {
  out <- read_tsv(path, show_col_types = FALSE) %>%
    rename(Pathway = `# Pathway`) %>%
    filter(!grepl("UNMAPPED|UNINTEGRATED|UNGROUPED", Pathway)) %>%
    column_to_rownames("Pathway") %>%
    t() %>%
    as.data.frame()
  rownames(out) <- sub("_Abundance-RELAB$", "", rownames(out))
  out
}

pathway_matrices <- lapply(HUMANN_FILES, read_pathway_matrix)

## ------------------------------------------------- taxonomic alpha and beta -
# Shannon diversity and Bray-Curtis dissimilarity are computed separately for
# each marker and then combined, giving one consensus value per sample
# (Shannon) or sample pair (Bray-Curtis). See SHANNON_AVERAGE above for how the
# Shannon values are combined.

read_marker_matrix <- function(marker, keep_samples) {
  tab <- as.data.frame(fread(otu_file(marker)))
  tab <- column_to_rownames(tab, var = names(tab)[1])
  present <- intersect(keep_samples, colnames(tab))
  mat <- t(as.matrix(tab[, present, drop = FALSE]))      # samples x OTUs
  mat[, colSums(mat) > 0, drop = FALSE]
}

taxonomic_shannon <- function(keep_samples) {
  lapply(MARKERS, function(m) {
    mat <- read_marker_matrix(m, keep_samples)
    tibble(Sample = rownames(mat),
           shannon = diversity(mat, index = "shannon"),
           marker = m)
  }) %>%
    bind_rows() %>%
    pivot_wider(names_from = marker, values_from = shannon)
}

# Markers absent for a sample are skipped rather than propagating NA.
combine_markers <- function(wide, markers, method) {
  if (method == "mean")
    return(rowMeans(as.matrix(wide[, markers]), na.rm = TRUE))

  # "running": fold each marker in against the value accumulated so far.
  acc <- wide[[markers[1]]]
  for (m in markers[-1])
    acc <- rowMeans(cbind(acc, wide[[m]]), na.rm = TRUE)
  acc
}

# Mean Bray-Curtis across markers.
taxonomic_bray <- function(keep_samples) {
  bc_sum <- matrix(0, length(keep_samples), length(keep_samples),
                   dimnames = list(keep_samples, keep_samples))
  for (m in MARKERS) {
    bc <- as.matrix(vegdist(read_marker_matrix(m, keep_samples), method = "bray"))
    s  <- rownames(bc)
    bc_sum[s, s] <- bc_sum[s, s] + bc
  }
  bc_sum / length(MARKERS)
}

## -------------------------------------------------- functional alpha / beta -
functional_matrix <- function(keep_samples, compartment) {
  mat <- pathway_matrices[[compartment]]
  mat <- mat[intersect(keep_samples, rownames(mat)), , drop = FALSE]
  mat[, colSums(mat) > 0, drop = FALSE]
}

functional_shannon <- function(keep_samples, compartment) {
  mat <- functional_matrix(keep_samples, compartment)
  tibble(Sample = rownames(mat),
         functional_shannon = diversity(as.matrix(mat), index = "shannon"))
}

functional_bray <- function(keep_samples, compartment) {
  as.matrix(vegdist(functional_matrix(keep_samples, compartment), method = "bray"))
}

## ------------------------------------------ between-group distance extraction
# Post-baseline time points: every drought-vs-control pair at that time point.
# Baseline (T0): every pair among the T0 replicates
between_group_distances <- function(bc_mat, compartment) {
  meta <- metadata %>%
    filter(Sample_type == compartment, Sample %in% rownames(bc_mat))

  baseline <- meta %>% filter(Time_point == BASELINE_TIME) %>% pull(Sample)
  sub <- bc_mat[baseline, baseline, drop = FALSE]
  out <- tibble(Time_point = BASELINE_TIME, distance = sub[upper.tri(sub)])

  for (tp in setdiff(levels(metadata$Time_point), BASELINE_TIME)) {
    d  <- meta %>% filter(Time_point == tp, Treatment == "Drought") %>% pull(Sample)
    c_ <- meta %>% filter(Time_point == tp, Treatment == "Control") %>% pull(Sample)
    out <- bind_rows(out, tibble(Time_point = tp,
                                 distance = as.vector(bc_mat[d, c_, drop = FALSE])))
  }
  out %>% mutate(Time_point = factor(Time_point, levels = TIME_LEVELS))
}

## ------------------------------------------------- soil water content (GWC) -
# Fig. 1a is the difference in gravimetric soil water content between the
# control and drought arms. The T0 value is the difference between the pots 
# subsequently assigned to each arm.
water_difference <- function(compartment) {
  gwc_col <- intersect(c("GWC_perc", "Soil_water_perc"), names(metadata))[1]
  metadata %>%
    filter(Sample_type == compartment, Treatment %in% c("Control", "Drought")) %>%
    group_by(Time_point, Treatment) %>%
    summarise(mean_gwc = mean(.data[[gwc_col]], na.rm = TRUE),
              sd_gwc   = sd(.data[[gwc_col]],   na.rm = TRUE),
              n        = sum(!is.na(.data[[gwc_col]])),
              .groups  = "drop") %>%
    pivot_wider(id_cols = Time_point, names_from = Treatment,
                values_from = c(mean_gwc, sd_gwc, n)) %>%
    mutate(diff_gwc = mean_gwc_Control - mean_gwc_Drought,
           se_diff  = sqrt(sd_gwc_Control^2 / n_Control +
                             sd_gwc_Drought^2 / n_Drought)) %>%
    select(Time_point, diff_gwc, se_diff)
}

## ------------------------------------------------ average prokaryote genome -
genome_size <- read_tsv(PROKFRAC_FILE, show_col_types = FALSE) %>%
  rename(Sample = sample) %>%
  select(Sample, avg_genome_size = average_bacterial_archaeal_genome_size) %>%
  mutate(avg_genome_size = avg_genome_size / 1e6)        # bp to Mbp

## ------------------------------------------------------- assemble per sample
collect_alpha <- function(compartment) {
  keep <- samples_of(compartment)
  per_marker <- taxonomic_shannon(keep)

  per_marker %>%
    mutate(taxonomic_shannon = combine_markers(per_marker, MARKERS, SHANNON_AVERAGE)) %>%
    select(Sample, all_of(MARKERS), taxonomic_shannon) %>%
    left_join(functional_shannon(keep, compartment), by = "Sample") %>%
    left_join(genome_size, by = "Sample") %>%
    left_join(select(metadata, Sample, Sample_type, Treatment, Time_point),
              by = "Sample")
}

collect_beta <- function(compartment) {
  keep <- samples_of(compartment)
  bind_rows(
    between_group_distances(taxonomic_bray(keep), compartment) %>%
      mutate(metric = "Taxonomic"),
    between_group_distances(functional_bray(keep, compartment), compartment) %>%
      mutate(metric = "Functional")
  ) %>%
    mutate(Sample_type = compartment)
}

alpha_all <- bind_rows(lapply(names(COMPARTMENTS), collect_alpha))
beta_all  <- bind_rows(lapply(names(COMPARTMENTS), collect_beta))

write_tsv(alpha_all, file.path(RESULTS_DIR, "alpha_diversity_per_sample.tsv"))
write_tsv(beta_all,  file.path(RESULTS_DIR, "beta_diversity_between_group_distances.tsv"))

## ------------------------------------------------------- summarise for plots
# Baseline samples carry no treatment label, so they are collapsed to a single
# point in the alpha-diversity panels.
mean_se <- function(x) {
  x <- x[!is.na(x)]
  tibble(mean = mean(x), se = sd(x) / sqrt(length(x)))
}

summarise_alpha <- function(df, var) {
  post <- df %>%
    filter(Time_point != BASELINE_TIME) %>%
    group_by(Sample_type, Time_point, Treatment) %>%
    summarise(mean_se(.data[[var]]), .groups = "drop")
  base <- df %>%
    filter(Time_point == BASELINE_TIME) %>%
    group_by(Sample_type, Time_point) %>%
    summarise(mean_se(.data[[var]]), .groups = "drop") %>%
    mutate(Treatment = "Baseline (T0)")
  bind_rows(post, base) %>%
    mutate(Treatment = factor(Treatment,
                              levels = c("Control", "Drought", "Baseline (T0)")),
           variable = var)
}

alpha_summary <- bind_rows(
  summarise_alpha(alpha_all, "taxonomic_shannon"),
  summarise_alpha(alpha_all, "functional_shannon"),
  summarise_alpha(alpha_all, "avg_genome_size")
)

beta_summary <- beta_all %>%
  group_by(Sample_type, metric, Time_point) %>%
  summarise(mean_se(distance), .groups = "drop")

water_summary <- bind_rows(lapply(names(COMPARTMENTS), function(cmp) {
  water_difference(cmp) %>% mutate(Sample_type = cmp)
}))

write_tsv(bind_rows(
  alpha_summary %>% transmute(Sample_type, Time_point, Treatment, variable, mean, se),
  beta_summary  %>% transmute(Sample_type, Time_point, Treatment = NA_character_,
                              variable = paste0(metric, "_bray"), mean, se),
  water_summary %>% transmute(Sample_type, Time_point, Treatment = NA_character_,
                              variable = "gwc_difference", mean = diff_gwc, se = se_diff)
), file.path(RESULTS_DIR, "diversity_summary_by_timepoint.tsv"))

## -------------------------------------------------------------------- plots -
treatment_colours <- c("Control" = "#0072B2", "Drought" = "#D55E00",
                       "Baseline (T0)" = "grey40")
treatment_shapes  <- c("Control" = 16, "Drought" = 17, "Baseline (T0)" = 15)

colour_water <- "#1565C0"
colour_tax   <- "#B37400"
colour_func  <- "#7B2D8B"

dodge_width <- 0.2

base_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid  = element_blank(),
        axis.line   = element_line(colour = "black", linewidth = 0.1),
        axis.ticks  = element_line(colour = "black", linewidth = 0.1),
        legend.position = "none")

# Left column (a-c): a single series per panel, with a dashed line at the T0
single_series_panel <- function(df, ycol, secol, ylab, colour, show_x) {
  baseline <- df %>% filter(Time_point == BASELINE_TIME) %>% pull({{ ycol }})
  ggplot(df, aes(x = Time_point, y = {{ ycol }}, group = 1)) +
    geom_hline(yintercept = baseline, linetype = "dashed",
               colour = "grey70", linewidth = 0.3) +
    geom_errorbar(aes(ymin = {{ ycol }} - {{ secol }}, ymax = {{ ycol }} + {{ secol }}),
                  width = 0.15, colour = colour, alpha = 0.8, linewidth = 0.2) +
    geom_line(colour = colour, linewidth = 0.3) +
    geom_point(colour = colour, size = 1) +
    scale_x_discrete(drop = FALSE) +
    labs(x = if (show_x) "Time point" else NULL, y = ylab) +
    base_theme +
    theme(axis.title.y = element_text(colour = colour),
          axis.title.x = if (show_x) element_text() else element_blank(),
          axis.text.x  = if (show_x) element_text() else element_blank())
}

# Right column (d-f): control and drought series, offset horizontally.
two_series_panel <- function(df, ylab, show_x) {
  ggplot(df, aes(x = Time_point, y = mean,
                 colour = Treatment, shape = Treatment, group = Treatment)) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.15, alpha = 0.8, linewidth = 0.2,
                  position = position_dodge(width = dodge_width)) +
    geom_line(position = position_dodge(width = dodge_width),
              linewidth = 0.3, alpha = 0.5) +
    geom_point(size = 1, position = position_dodge(width = dodge_width)) +
    scale_colour_manual(values = treatment_colours) +
    scale_shape_manual(values = treatment_shapes) +
    scale_x_discrete(drop = FALSE) +
    labs(x = if (show_x) "Time point" else NULL, y = ylab) +
    base_theme +
    theme(axis.title.x = if (show_x) element_text() else element_blank(),
          axis.text.x  = if (show_x) element_text() else element_blank())
}

build_figure <- function(compartment) {
  w <- filter(water_summary, Sample_type == compartment)
  b <- filter(beta_summary,  Sample_type == compartment)
  a <- filter(alpha_summary, Sample_type == compartment)

  p_a <- single_series_panel(w, diff_gwc, se_diff,
                             "Soil water difference\n(Control \u2212 Drought, %)",
                             colour_water, show_x = FALSE)
  p_b <- single_series_panel(filter(b, metric == "Taxonomic"), mean, se,
                             "Taxonomic dissimilarity\n(Bray\u2013Curtis)",
                             colour_tax, show_x = FALSE)
  p_c <- single_series_panel(filter(b, metric == "Functional"), mean, se,
                             "Functional dissimilarity\n(Bray\u2013Curtis)",
                             colour_func, show_x = TRUE)

  p_d <- two_series_panel(filter(a, variable == "taxonomic_shannon"),
                          "Taxonomic Shannon diversity", show_x = FALSE)
  p_e <- two_series_panel(filter(a, variable == "functional_shannon"),
                          "Functional Shannon diversity", show_x = FALSE)
  p_f <- two_series_panel(filter(a, variable == "avg_genome_size"),
                          "Avg. genome size (Mbp)", show_x = TRUE)

  plot_grid(
    plot_grid(p_a, p_b, p_c, ncol = 1, align = "v", axis = "lr",
              labels = c("a", "b", "c"), label_size = 11),
    plot_grid(p_d, p_e, p_f, ncol = 1, align = "v", axis = "lr",
              labels = c("d", "e", "f"), label_size = 11),
    ncol = 2
  )
}

fig1   <- build_figure("Rhizosphere")
fig_s3 <- build_figure("Soil")

# View plots
fig1
fig_s3

# Save plots
save_plot(file.path(RESULTS_DIR, "Fig1_rhizosphere_diversity.pdf"), fig1,
          base_height = 6, base_width = 7)
save_plot(file.path(RESULTS_DIR, "FigS3_bulk_soil_diversity.pdf"), fig_s3,
          base_height = 6, base_width = 7)
