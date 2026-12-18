###############################################################################
# 03 — Selecting a single ribosomal marker gene as a representative OTU
#      classification
#
# Taxonomic diversity in this study is the mean across 14 universal ribosomal
# protein markers. OTU-level correlation analyses, however, need one marker.
# Each marker's per-sample Shannon diversity is therefore compared against the
# cross-marker mean, and the marker with the lowest root-mean-square error is
# taken as representative. In this dataset that marker is S5, which is the OTU
# table used by script 04.
#
# Produces Supplementary Fig. S2.
#
# Inputs:
#   sample_metadata.txt
#   OTU_tables/TSS_normalised_<marker>_OTU_table.txt   (14 files)
#
# Outputs (RESULTS_DIR):
#   marker_shannon_per_sample.tsv
#   marker_vs_average_shannon_comparison.tsv
#   FigS2_marker_vs_average_shannon.pdf
###############################################################################

library(tidyverse)
library(vegan)
library(data.table)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

META_FILE <- file.path(DATA_DIR, "sample_metadata.txt")
OTU_DIR   <- file.path(DATA_DIR, "OTU_tables")

MARKERS <- c("L11_rplK", "L14b_L23e_rplN", "L16_L10E_rplP", "L2_rplB",
             "L3_rplC", "L5_rplE", "L6_rplF", "S10_rpsJ", "S12_S23",
             "S15P_S13e", "S19_rpsS", "S2_rpsB", "S5", "S7")

# The marker is selected on the compartment used for the OTU-pathway
# correlations in script 04.
COMPARTMENT <- "Rhizosphere"

AVERAGE_METHOD <- "running"

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
metadata <- read.delim(META_FILE, stringsAsFactors = FALSE)
keep_samples <- metadata %>%
  filter(Sample_type == COMPARTMENT) %>%
  pull(Sample)

## ------------------------------------------- per-marker Shannon diversity --
marker_shannon <- map_dfr(MARKERS, function(marker) {
  path <- file.path(OTU_DIR, sprintf("TSS_normalised_%s_OTU_table.txt", marker))
  if (!file.exists(path)) stop("Missing OTU table: ", path)

  tab <- as.data.frame(fread(path))
  tab <- column_to_rownames(tab, var = names(tab)[1])

  present <- intersect(keep_samples, colnames(tab))
  mat <- t(as.matrix(tab[, present, drop = FALSE]))
  mat <- mat[, colSums(mat) > 0, drop = FALSE]

  tibble(Sample = rownames(mat),
         marker = marker,
         shannon = diversity(mat, index = "shannon"))
})

marker_wide <- marker_shannon %>%
  pivot_wider(names_from = marker, values_from = shannon)

# Reference value against which each individual marker is compared.
cross_marker_reference <- function(wide, markers, method) {
  if (method == "mean")
    return(rowMeans(as.matrix(wide[, markers]), na.rm = TRUE))

  acc <- wide[[markers[1]]]
  for (m in markers[-1])
    acc <- rowMeans(cbind(acc, wide[[m]]), na.rm = TRUE)
  acc
}

marker_wide <- marker_wide %>%
  mutate(average = cross_marker_reference(marker_wide, MARKERS, AVERAGE_METHOD))

message(sprintf("Cross-marker reference computed by method '%s'.", AVERAGE_METHOD))

write_tsv(marker_wide, file.path(RESULTS_DIR, "marker_shannon_per_sample.tsv"))

## ------------------------------------------- agreement with the cross-marker
# RMSE measures how far a marker sits from the cross-marker mean
marker_comparison <- map_dfr(MARKERS, function(m) {
  df <- marker_wide %>%
    select(Sample, marker = all_of(m), average) %>%
    filter(!is.na(marker), !is.na(average))
  r <- cor(df$marker, df$average, method = "pearson")
  tibble(marker     = m,
         n_samples  = nrow(df),
         rmse       = sqrt(mean((df$marker - df$average)^2)),
         pearson_r  = r,
         pearson_r2 = r^2)
}) %>%
  arrange(rmse)

print(marker_comparison, n = Inf)
write_tsv(marker_comparison,
          file.path(RESULTS_DIR, "marker_vs_average_shannon_comparison.tsv"))

best_marker <- marker_comparison$marker[1]
message(sprintf("Representative marker (lowest RMSE vs cross-marker mean): %s",
                best_marker))

## -------------------------------------------------------------------- plot -
scatter_data <- marker_wide %>%
  pivot_longer(all_of(MARKERS), names_to = "marker", values_to = "shannon") %>%
  mutate(marker = factor(marker, levels = marker_comparison$marker))

annotations <- marker_comparison %>%
  mutate(marker = factor(marker, levels = marker_comparison$marker),
         label  = sprintf("RMSE = %.4f", rmse))

marker_scatter <- ggplot(scatter_data, aes(x = average, y = shannon)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 0.8, alpha = 0.6, colour = "#0072B2") +
  geom_text(data = annotations, aes(label = label),
            x = -Inf, y = Inf, hjust = -0.1, vjust = 1.4,
            size = 2.2, inherit.aes = FALSE) +
  facet_wrap(~ marker, ncol = 4) +
  labs(x = "Cross-marker average Shannon diversity index",
       y = "Per-marker Shannon diversity index") +
  theme_bw(base_size = 9) +
  theme(panel.grid       = element_blank(),
        panel.border     = element_rect(linewidth = 0.2),
        strip.text       = element_text(size = 7),
        strip.background = element_rect(fill = alpha("grey85", 0.5), linewidth = 0.2),
        axis.text        = element_text(size = 7),
        axis.ticks       = element_line(linewidth = 0.1))

# View plot
marker_scatter

# Save plot
save_plot(file.path(RESULTS_DIR, "FigS2_marker_vs_average_shannon.pdf"),
          marker_scatter, base_height = 6, base_width = 7)


