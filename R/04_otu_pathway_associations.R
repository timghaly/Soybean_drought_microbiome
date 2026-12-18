###############################################################################
# 04 — Associations between S5 OTU abundances and drought-responsive pathways
#
# Spearman rank correlations between each S5 ribosomal marker OTU and each
# pathway found to respond to drought in script 02. Correlations are computed
# across the drought-arm rhizosphere samples (baseline T0 plus the drought and
# recovery samples of that arm).
#
# Produces the OTU-pathway correlation heatmap (Supplementary Fig. S4b) and the
# correlation table underlying the statement that drought-enriched pathways are
# underpinned by a narrow set of taxa, largely Burkholderiaceae and in
# particular the genus Trinickia.
#
# Run scripts 02 and 03 first: this script consumes
#   results/drought_responsive_pathways.tsv   (script 02)
# and uses the S5 marker selected in script 03.
#
# Inputs:
#   OTU_tables/TSS_normalised_S5_OTU_table.txt
#   humann3/All_pathabundance_unstratified.Rhizosphere.tsv
#   results/drought_responsive_pathways.tsv
#   results/pathway_effect_sizes_three_models.tsv   (for row order)
#
# Outputs (RESULTS_DIR):
#   otu_pathway_correlations.tsv
#   otu_pathway_correlations_summary.tsv
#   FigS4b_otu_pathway_heatmap.pdf
###############################################################################

library(tidyverse)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

# The representative marker selected in script 03.
MARKER <- "S5"

OTU_FILE <- file.path(DATA_DIR, "OTU_tables",
                      sprintf("TSS_normalised_%s_OTU_table.txt", MARKER))

# Rhizosphere pathway profiles
HUMANN_FILE  <- file.path(DATA_DIR, "humann3",
                          "All_pathabundance_unstratified.Rhizosphere.tsv")

PATHWAY_FILE <- file.path(RESULTS_DIR, "drought_responsive_pathways.tsv")
EFFECT_FILE  <- file.path(RESULTS_DIR, "pathway_effect_sizes_three_models.tsv")

# Rhizosphere samples of the drought arm: baseline (RT0*) and drought-treated
# (RD*).
SAMPLE_PREFIXES <- c("^RT", "^RD")

RHO_THRESHOLD <- 0.7       # retained as a strong positive association
Q_THRESHOLD   <- 0.25      # BH-adjusted, within each pathway

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
# MaAsLin2 replaces non-alphanumeric characters in feature names.
to_maaslin_name <- function(x) gsub("[^a-zA-Z0-9]", ".", x)

responsive <- read_tsv(PATHWAY_FILE, show_col_types = FALSE)

# Samples as rows, OTUs as columns. The first column holds the OTU identifier,
otu_raw <- read_tsv(OTU_FILE, show_col_types = FALSE)

otu_mat <- otu_raw %>%
  column_to_rownames(names(otu_raw)[1]) %>%
  t() %>%
  as.data.frame()

pathway_mat <- read_tsv(HUMANN_FILE, show_col_types = FALSE) %>%
  rename(Pathway = `# Pathway`) %>%
  filter(!grepl("UNMAPPED|UNINTEGRATED|UNGROUPED", Pathway)) %>%
  column_to_rownames("Pathway") %>%
  t() %>%
  as.data.frame() %>%
  `rownames<-`(sub("_Abundance-RELAB$", "", rownames(.)))

colnames(pathway_mat) <- to_maaslin_name(colnames(pathway_mat))

## ---------------------------------------------------------------- subset ---
treated <- rownames(otu_mat)[
  Reduce(`|`, lapply(SAMPLE_PREFIXES, grepl, x = rownames(otu_mat)))]

shared_samples <- intersect(treated, rownames(pathway_mat))

otu_sub <- otu_mat[shared_samples, , drop = FALSE]
otu_sub <- otu_sub[, colSums(otu_sub) > 0, drop = FALSE]

matched  <- intersect(responsive$feature, colnames(pathway_mat))
path_sub <- pathway_mat[shared_samples, matched, drop = FALSE]

message(sprintf("Samples: %d | OTUs: %d | pathways: %d",
                length(shared_samples), ncol(otu_sub), ncol(path_sub)))

## ------------------------------------------------------------ correlations -
otu_ranked  <- apply(as.matrix(otu_sub),  2, rank)
path_ranked <- apply(as.matrix(path_sub), 2, rank)

n <- nrow(otu_ranked)
rho_matrix <- cor(otu_ranked, path_ranked)
t_matrix   <- rho_matrix * sqrt((n - 2) / (1 - rho_matrix^2))
p_matrix   <- 2 * pt(-abs(t_matrix), df = n - 2)

correlations <- as.data.frame(as.table(rho_matrix)) %>%
  rename(otu_id = Var1, pathway = Var2, rho = Freq) %>%
  mutate(pval = as.vector(p_matrix)) %>%
  as_tibble() %>%
  group_by(pathway) %>%                       # FDR correction within pathway
  mutate(qval = p.adjust(pval, method = "BH")) %>%
  ungroup()

significant <- correlations %>%
  filter(qval < Q_THRESHOLD, rho > RHO_THRESHOLD) %>%
  arrange(pathway, qval)

message(sprintf(
  "Significant positive associations (q < %.2f, rho > %.1f): %d, spanning %d pathways and %d OTUs",
  Q_THRESHOLD, RHO_THRESHOLD, nrow(significant),
  n_distinct(significant$pathway), n_distinct(significant$otu_id)))

## ------------------------------------------------------ manuscript ordering
# Pathway rows keep the order used in the effect-size heatmap, which script 02
# writes as the order in which pathways first appear in its output file.
row_order <- read_tsv(EFFECT_FILE, show_col_types = FALSE) %>%
  pull(feature) %>%
  unique()

significant <- significant %>%
  mutate(pathway = as.character(pathway)) %>%
  select(pathway, otu_id, rho, pval, qval)

summary_table <- significant %>%
  group_by(pathway) %>%
  summarise(n_sig_otus = n(),
            top_otu    = otu_id[which.max(rho)],
            max_rho    = max(rho),
            min_qval   = min(qval),
            .groups    = "drop") %>%
  arrange(desc(n_sig_otus))

print(summary_table, n = Inf)

write_tsv(significant,   file.path(RESULTS_DIR, "otu_pathway_correlations.tsv"))
write_tsv(summary_table, file.path(RESULTS_DIR, "otu_pathway_correlations_summary.tsv"))

## -------------------------------------------------------------------- plot -
# OTUs are ordered by their total absolute correlation across pathways, so the
# most broadly associated taxa appear first.
otu_levels <- significant %>%
  group_by(otu_id) %>%
  summarise(total = sum(abs(rho)), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(otu_id) %>%
  as.character()

heatmap_long <- expand_grid(pathway = row_order, otu_id = otu_levels) %>%
  left_join(significant %>% mutate(otu_id = as.character(otu_id)),
            by = c("pathway", "otu_id")) %>%
  mutate(pathway = factor(pathway, levels = row_order),
         otu_id  = factor(otu_id,  levels = otu_levels))

otu_pathway_heatmap <- ggplot(heatmap_long,
                              aes(x = otu_id, y = pathway, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  scale_fill_viridis_c(option = "rocket", direction = -1,
                       na.value = "grey95", name = "Spearman's rho") +
  labs(x = sprintf("OTU (%s ribosomal marker)", MARKER), y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid      = element_blank(),
        axis.line       = element_line(colour = "black", linewidth = 0.1),
        axis.ticks      = element_line(colour = "black", linewidth = 0.1),
        axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1, size = 5),
        axis.text.y     = element_text(size = 5),
        axis.title.x    = element_text(size = 8),
        legend.title    = element_text(size = 8),
        legend.text     = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))

# View plot
otu_pathway_heatmap

# Save plot
save_plot(file.path(RESULTS_DIR, "FigS4b_otu_pathway_heatmap.pdf"),
          otu_pathway_heatmap, base_height = 8.5, base_width = 6)