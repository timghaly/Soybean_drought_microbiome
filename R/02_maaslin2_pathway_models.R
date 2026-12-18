###############################################################################
# 02 — Community-level HUMAnN 3 pathway responses to drought and rewetting
#      (MaAsLin2)
#
# Three models are fit to community-level (unstratified) HUMAnN 3 pathway
# relative abundances from rhizosphere samples:
#
#   drought  T0-T3  Treatment + Time + Treatment x Time
#   recovery T3-T6  as above, with Time re-zeroed at T3
#   endpoint T6     Treatment alone
#
# Produces the pathway effect-size heatmap (Supplementary Fig. S4a) and the
# list of drought-responsive pathways used by script 04.
#
# Inputs:
#   humann3/All_pathabundance_unstratified.Rhizosphere.tsv
#
# Outputs (RESULTS_DIR):
#   maaslin2_drought_T0_T3/      MaAsLin2 output directory
#   maaslin2_recovery_T3_T6/
#   maaslin2_endpoint_T6/
#   maaslin2_drought_interaction_results.tsv
#   drought_responsive_pathways.tsv      <- consumed by script 04
#   pathway_effect_sizes_three_models.tsv
#   FigS4a_pathway_heatmap.pdf
###############################################################################

library(Maaslin2)
library(tidyverse)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

# Rhizosphere pathway profiles. The pathway models are fit on the rhizosphere
# only, so the bulk soil table is not read here.
HUMANN_FILE <- file.path(DATA_DIR, "humann3",
                         "All_pathabundance_unstratified.Rhizosphere.tsv")

Q_THRESHOLD <- 0.25        # MaAsLin2-recommended significance threshold
MIN_PREV    <- 0.1         # drop pathways present in fewer than 10% of samples

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
# Samples as rows, pathways as columns.
abund <- read_tsv(HUMANN_FILE, show_col_types = FALSE) %>%
  rename(Pathway = `# Pathway`) %>%
  filter(!grepl("UNMAPPED|UNINTEGRATED|UNGROUPED", Pathway)) %>%
  column_to_rownames("Pathway") %>%
  t() %>%
  as.data.frame() %>%
  `rownames<-`(sub("_Abundance-RELAB$", "", rownames(.)))

## -------------------------------------------------------------- metadata ---
# Sample identifiers encode compartment, treatment, time point and replicate,
# e.g. RC3A = Rhizosphere / Control / T3 / replicate A; RT0A is a baseline
meta <- tibble(SampleID = rownames(abund)) %>%
  mutate(TimePoint = as.numeric(str_extract(SampleID, "(?<=[A-Z]{2})\\d+")),
         Replicate = str_extract(SampleID, "[A-Z]$"))

stopifnot(!any(is.na(meta$TimePoint)),
          all(str_starts(meta$SampleID, "R")))

# The baseline (T0) samples serve as the shared starting point for both arms
baseline <- meta %>% filter(TimePoint == 0)

meta_final <- meta %>%
  filter(TimePoint > 0) %>%
  mutate(Treatment = if_else(str_starts(SampleID, "RC"), "Control", "Drought")) %>%
  bind_rows(baseline %>% mutate(Treatment = "Control"),
            baseline %>% mutate(Treatment = "Drought",
                                SampleID = paste0(SampleID, "_D"))) %>%
  mutate(Treatment = factor(Treatment, levels = c("Control", "Drought"))) %>%
  arrange(Treatment, TimePoint, Replicate)

abund_baseline_copy <- abund[baseline$SampleID, , drop = FALSE]
rownames(abund_baseline_copy) <- paste0(rownames(abund_baseline_copy), "_D")
abund_final <- rbind(abund, abund_baseline_copy)

stopifnot(all(meta_final$SampleID %in% rownames(abund_final)))

## --------------------------------------------------------------- modelling -
# MaAsLin2 fits main effects only, so the interaction is supplied explicitly as
# a product term.
prepare_metadata <- function(df, time_origin = 0) {
  out <- df %>%
    mutate(TimePoint = as.numeric(TimePoint) - time_origin,
           Treatment_x_Time = as.numeric(Treatment == "Drought") * TimePoint) %>%
    as.data.frame()
  rownames(out) <- out$SampleID
  out
}

run_maaslin <- function(sample_ids, metadata_df, fixed_effects, output_dir) {
  Maaslin2(
    input_data     = abund_final[sample_ids, , drop = FALSE],
    input_metadata = metadata_df[sample_ids, , drop = FALSE],
    output         = file.path(RESULTS_DIR, output_dir),
    fixed_effects  = fixed_effects,
    normalization  = "NONE",
    transform      = "LOG",
    min_abundance  = 0.0,
    min_prevalence = MIN_PREV,
    plot_heatmap   = FALSE,
    plot_scatter   = FALSE
  )
}

# Drought period, T0-T3.
drought_ids  <- meta_final %>% filter(TimePoint %in% 0:3) %>% pull(SampleID)
drought_meta <- prepare_metadata(filter(meta_final, SampleID %in% drought_ids))
fit_drought  <- run_maaslin(drought_ids, drought_meta,
                            c("Treatment", "TimePoint", "Treatment_x_Time"),
                            "maaslin2_drought_T0_T3")

# Recovery period, T3-T6, with T3 as the recovery baseline.
recovery_ids  <- meta_final %>% filter(TimePoint %in% 3:6) %>% pull(SampleID)
recovery_meta <- prepare_metadata(filter(meta_final, SampleID %in% recovery_ids),
                                  time_origin = 3)
fit_recovery  <- run_maaslin(recovery_ids, recovery_meta,
                             c("Treatment", "TimePoint", "Treatment_x_Time"),
                             "maaslin2_recovery_T3_T6")

# Recovery endpoint, T6 only: does a drought-associated legacy persist?
t6_ids  <- meta_final %>% filter(TimePoint == 6) %>% pull(SampleID)
t6_meta <- prepare_metadata(filter(meta_final, SampleID %in% t6_ids))
fit_t6  <- run_maaslin(t6_ids, t6_meta, "Treatment", "maaslin2_endpoint_T6")

## ------------------------------------------------------------ drought hits -
drought_results <- fit_drought$results %>%
  filter(metadata == "Treatment_x_Time") %>%
  arrange(qval) %>%
  mutate(direction = case_when(
    qval < Q_THRESHOLD & coef > 0 ~ "Enriched in drought",
    qval < Q_THRESHOLD & coef < 0 ~ "Depleted in drought",
    TRUE                          ~ "Not significant"))

responsive <- drought_results %>% filter(qval < Q_THRESHOLD)

message(sprintf("Drought-responsive pathways (q < %.2f): %d enriched, %d depleted",
                Q_THRESHOLD,
                sum(responsive$coef > 0), sum(responsive$coef < 0)))

write_tsv(drought_results,
          file.path(RESULTS_DIR, "maaslin2_drought_interaction_results.tsv"))
write_tsv(responsive %>% select(feature, coef, pval, qval, direction),
          file.path(RESULTS_DIR, "drought_responsive_pathways.tsv"))

## -------------------------------- effect sizes across the three model stages
effect_sizes <- bind_rows(
  drought_results %>%
    filter(feature %in% responsive$feature) %>%
    transmute(feature, coef, qval,
              Test = "Drought:\nTreatment x Time interaction"),
  fit_recovery$results %>%
    filter(metadata == "Treatment_x_Time", feature %in% responsive$feature) %>%
    transmute(feature, coef, qval,
              Test = "Recovery:\nTreatment x Time interaction"),
  fit_t6$results %>%
    filter(feature %in% responsive$feature) %>%
    transmute(feature, coef, qval,
              Test = "Recovery endpoint\n(T6 only)")
) %>%
  mutate(sig_label = if_else(qval < Q_THRESHOLD, "*", ""),
         Test = factor(Test, levels = c("Drought:\nTreatment x Time interaction",
                                        "Recovery:\nTreatment x Time interaction",
                                        "Recovery endpoint\n(T6 only)")))

# Order rows by similarity of their effect-size profile across the three tests.
effect_matrix <- effect_sizes %>%
  select(feature, Test, coef) %>%
  pivot_wider(names_from = Test, values_from = coef, values_fill = 0) %>%
  column_to_rownames("feature")

row_order <- rownames(effect_matrix)[hclust(dist(effect_matrix))$order]

# Rows are written in that order
effect_sizes <- effect_sizes %>%
  mutate(feature = factor(feature, levels = row_order)) %>%
  arrange(feature, Test)

write_tsv(effect_sizes %>% mutate(feature = as.character(feature)),
          file.path(RESULTS_DIR, "pathway_effect_sizes_three_models.tsv"))

## -------------------------------------------------------------------- plot -
pathway_heatmap <- ggplot(effect_sizes, aes(x = Test, y = feature, fill = coef)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sig_label), vjust = 0.8, size = 2, colour = "black") +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, name = "Effect size\n(drought vs control)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid   = element_blank(),
        axis.line    = element_line(colour = "black", linewidth = 0.1),
        axis.ticks   = element_line(colour = "black", linewidth = 0.1),
        axis.text.x  = element_text(size = 5, hjust = 0.5),
        axis.text.y  = element_text(size = 5),
        legend.title = element_text(size = 8, hjust = 0.5),
        legend.text  = element_text(size = 7))

# View plot
pathway_heatmap

# Save plot
save_plot(file.path(RESULTS_DIR, "FigS4a_pathway_heatmap.pdf"), pathway_heatmap,
          base_height = 8.5, base_width = 5)

