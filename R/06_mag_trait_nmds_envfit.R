###############################################################################
# 06 — Functional traits associated with genome drought responses in the
#      rhizosphere (NMDS ordination with trait vector fitting)
#
# MAGs are ordinated by their absolute abundance profiles across rhizosphere
# samples (non-metric multidimensional scaling on Bray-Curtis dissimilarities),
# and functional traits with non-zero variance are fitted as vectors onto that
# ordination with envfit (999 permutations). For traits significantly
# correlated with the ordination space (BH-adjusted p < 0.05), Fisher's exact
# tests ask whether the proportion of genomes carrying each trait differs
# between the drought-increased and drought-decreased genomes.
#
# MAGs from the obligate symbiotic phyla Patescibacteriota (epibionts) and
# Babelota (intracellular parasites) are excluded, since their abundances are
# intrinsically host-dependent.
#
# Produces:
#   Fig. 3a  NMDS of MAGs with fitted trait vectors
#   Fig. 3b  proportion of drought-increased and drought-decreased genomes
#            carrying each significantly associated trait
#
# Run script 05 first: this script consumes
#   results/genome_response_classification.tsv
#
# Inputs:
#   Genome_abundances/genome_absolute_abundances.rhizo.tsv
#   genome_phyla.tsv                         GenomeID, Phylum
#   Genome_functions/FeGenie.operon_counts.filtered.tsv
#   Genome_functions/EcoFoldDB.genome_trait_matrix.tsv
#   results/genome_response_classification.tsv
#
# Outputs (RESULTS_DIR):
#   nmds_site_scores.tsv
#   nmds_stress.txt
#   envfit_results_all_traits.tsv
#   trait_enrichment_fisher.tsv
#   Fig3a_trait_nmds.pdf
#   Fig3b_trait_proportions.pdf
###############################################################################

library(tidyverse)
library(vegan)
library(cowplot)

## ----------------------------------------------------------------- config --
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

ABS_RHIZO     <- file.path(DATA_DIR, "Genome_abundances", "genome_absolute_abundances.rhizo.tsv")
PHYLA_FILE    <- file.path(DATA_DIR, "genome_phyla.tsv")
FEGENIE_FILE  <- file.path(DATA_DIR, "Genome_functions", "FeGenie.operon_counts.filtered.tsv")
ECOFOLD_FILE  <- file.path(DATA_DIR, "Genome_functions", "EcoFoldDB.genome_trait_matrix.tsv")
CLASS_FILE    <- file.path(RESULTS_DIR, "genome_response_classification.tsv")

EXCLUDE_PHYLA <- c("Patescibacteriota", "Babelota")
N_PERMUTATIONS <- 999
ALPHA          <- 0.05       # BH-adjusted, for both envfit and Fisher
SEED           <- 123
N_CORES        <- 1          # raise to use parallel permutations

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ input --
abundance <- read.delim(ABS_RHIZO, check.names = FALSE) %>%
  column_to_rownames("Genome")

phyla <- read.delim(PHYLA_FILE, stringsAsFactors = FALSE)
classification <- read_tsv(CLASS_FILE, show_col_types = FALSE) %>%
  filter(Sample_type == "Rhizosphere") %>%
  select(Genome, response)

## ---------------------------------------------------- trait presence matrix
# FeGenie reports operon counts, which are reduced to presence/absence so that
# both trait sources are on the same binary footing as the EcoFoldDB matrix.
fegenie <- read.delim(FEGENIE_FILE, stringsAsFactors = FALSE) %>%
  select(genome, category, operon_count) %>%
  pivot_wider(names_from = category, values_from = operon_count, values_fill = 0) %>%
  column_to_rownames("genome")
fegenie <- (as.matrix(fegenie) > 0) * 1

ecofold <- read.delim(ECOFOLD_FILE, stringsAsFactors = FALSE)
ecofold <- as.matrix(column_to_rownames(ecofold, colnames(ecofold)[1]))

# A genome absent from one source carries no traits from it, rather than
# dropping out of the combined matrix.
all_genomes <- union(rownames(fegenie), rownames(ecofold))

pad_to <- function(mat, genomes) {
  out <- matrix(0, length(genomes), ncol(mat),
                dimnames = list(genomes, colnames(mat)))
  out[rownames(mat), ] <- mat
  out
}

traits <- cbind(pad_to(fegenie, all_genomes), pad_to(ecofold, all_genomes))

## ------------------------------------------------------- align the matrices
excluded <- phyla %>% filter(Phylum %in% EXCLUDE_PHYLA) %>% pull(GenomeID)
message(sprintf("Excluding %d genomes from %s",
                length(excluded), paste(EXCLUDE_PHYLA, collapse = " and ")))

keep <- setdiff(rownames(abundance), excluded)
keep <- intersect(keep, rownames(traits))

abundance <- abundance[keep, , drop = FALSE]
traits    <- traits[keep, , drop = FALSE]

meta <- classification %>%
  filter(Genome %in% keep) %>%
  arrange(match(Genome, keep))

stopifnot(identical(meta$Genome, rownames(abundance)),
          identical(rownames(traits), rownames(abundance)))

message(sprintf("Genomes ordinated: %d; traits available: %d",
                nrow(abundance), ncol(traits)))

## ---------------------------------------------------------- NMDS ordination
set.seed(SEED)
nmds <- metaMDS(abundance, distance = "bray", k = 2, trymax = 100,
                parallel = N_CORES)

site_scores <- as.data.frame(scores(nmds, display = "sites")) %>%
  rownames_to_column("Genome") %>%
  left_join(meta, by = "Genome")

write_tsv(site_scores, file.path(RESULTS_DIR, "nmds_site_scores.tsv"))
writeLines(format(nmds$stress), file.path(RESULTS_DIR, "nmds_stress.txt"))

## ------------------------------------------------------------ vector fitting
# Traits absent from every genome, or present in all of them, carry no
# information for the fit and are dropped.
trait_sums <- colSums(traits)
traits_var <- traits[, trait_sums > 0 & trait_sums < nrow(traits), drop = FALSE]
message(sprintf("Dropped %d zero-variance traits",
                ncol(traits) - ncol(traits_var)))

fit <- envfit(nmds, traits_var, permutations = N_PERMUTATIONS, parallel = N_CORES)

arrow_scale <- ordiArrowMul(fit)
vectors <- as.data.frame(scores(fit, display = "vectors")) %>%
  rownames_to_column("trait") %>%
  mutate(r2    = fit$vectors$r,
         pval  = fit$vectors$pvals,
         p_adj = p.adjust(pval, method = "BH"),
         NMDS1 = NMDS1 * arrow_scale,
         NMDS2 = NMDS2 * arrow_scale)

write_tsv(vectors, file.path(RESULTS_DIR, "envfit_results_all_traits.tsv"))

envfit_sig <- filter(vectors, p_adj <= ALPHA)
message(sprintf("Traits significantly correlated with the ordination (BH p <= %.2f): %d",
                ALPHA, nrow(envfit_sig)))

## -------------------------------------------- trait enrichment, up vs down -
# Restricted to genomes that crossed a threshold in one direction only, so the
# contrast is between an increased and a decreased group.
contrast_genomes <- meta %>% filter(response %in% c("increased", "decreased"))
contrast_traits  <- traits_var[contrast_genomes$Genome, envfit_sig$trait, drop = FALSE]

fisher_results <- map_dfr(colnames(contrast_traits), function(trait_name) {
  present <- factor(contrast_traits[, trait_name], levels = c(0, 1))
  tbl <- table(response = contrast_genomes$response, present = present)
  test <- fisher.test(tbl)
  tibble(trait = trait_name,
         n_increased        = sum(contrast_genomes$response == "increased"),
         n_decreased        = sum(contrast_genomes$response == "decreased"),
         prop_increased     = mean(contrast_traits[contrast_genomes$response == "increased", trait_name]),
         prop_decreased     = mean(contrast_traits[contrast_genomes$response == "decreased", trait_name]),
         odds_ratio         = unname(test$estimate),
         fisher_p           = test$p.value)
}) %>%
  mutate(fisher_p_adj = p.adjust(fisher_p, method = "BH"))

trait_sig <- envfit_sig %>%
  left_join(fisher_results, by = "trait") %>%
  filter(fisher_p_adj <= ALPHA) %>%
  arrange(fisher_p_adj)

message(sprintf("Traits also enriched by Fisher's exact test (BH p <= %.2f): %d of %d",
                ALPHA, nrow(trait_sig), nrow(fisher_results)))
print(trait_sig %>% select(trait, r2, p_adj, prop_increased, prop_decreased,
                           fisher_p_adj))

write_tsv(trait_sig, file.path(RESULTS_DIR, "trait_enrichment_fisher.tsv"))

## ------------------------------------------------------------- Fig. 3a plot
response_colours <- c(increased = "#2166AC", decreased = "#B2182B",
                      both = "#762A83", none = "grey75")

site_scores <- site_scores %>%
  mutate(response = factor(response,
                           levels = c("increased", "decreased", "both", "none")))

fig3a <- ggplot() +
  geom_point(data = arrange(site_scores, desc(response)),
             aes(NMDS1, NMDS2, colour = response), size = 1.2, alpha = 0.7) +
  geom_segment(data = trait_sig,
               aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.2, "cm")),
               colour = "grey20", linewidth = 0.2, alpha = 0.5) +
  geom_text(data = trait_sig,
            aes(NMDS1 * 1.03, NMDS2 * 1.03, label = trait),
            size = 2.5, colour = "black", alpha = 0.6) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("Stress = ", round(nmds$stress, 3)),
           hjust = 1.1, vjust = 1.5, size = 2.5, fontface = "bold") +
  scale_colour_manual(values = response_colours, guide = "none") +
  coord_equal() +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line  = element_line(colour = "black", linewidth = 0.1),
        axis.ticks = element_line(colour = "black", linewidth = 0.1),
        axis.title = element_text(size = 7),
        axis.text  = element_text(size = 6))


## ------------------------------------------------------------- Fig. 3b plot
# Traits are grouped into the functional categories.
category_of <- function(trait) {
  case_when(
    trait %in% c("iron_aquisition-siderophore_transport",
                 "iron_aquisition-heme_transport",
                 "iron_aquisition-siderophore_synthesis")   ~ "Iron acquisition",
    trait %in% c("Pcyc.CP_lyase", "Pcyc.phosphatase")       ~ "P cycling",
    trait %in% c("Ncyc.urease", "Ncyc.nitrate_reduction_NAR") ~ "N cycling",
    trait %in% c("Scyc.sulphide_oxidation", "Scyc.soeABC",
                 "Scyc.Organic_S_mineralisation")           ~ "S cycling",
    trait %in% c("PGPT.Putresecine")                        ~ "Polyamine biosynthesis",
    TRUE                                                    ~ "Other")
}

CATEGORY_ORDER <- c("Iron acquisition", "P cycling", "N cycling", "S cycling",
                    "Polyamine biosynthesis", "Other")

trait_levels <- trait_sig %>%
  mutate(func_category = factor(category_of(trait), levels = CATEGORY_ORDER)) %>%
  arrange(func_category, p_adj) %>%
  pull(trait)

proportions_long <- trait_sig %>%
  mutate(func_category = factor(category_of(trait), levels = CATEGORY_ORDER)) %>%
  select(trait, func_category, prop_increased, prop_decreased) %>%
  pivot_longer(c(prop_increased, prop_decreased),
               names_to = "response", values_to = "proportion") %>%
  mutate(response = recode(response,
                           prop_increased = "increased",
                           prop_decreased = "decreased"),
         # With coord_flip, the second level is drawn above the first.
         response = factor(response, levels = c("decreased", "increased")),
         trait    = factor(trait, levels = rev(trait_levels)))

fig3b <- ggplot(proportions_long, aes(trait, proportion, fill = response)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  coord_flip() +
  facet_grid(func_category ~ ., scales = "free_y", space = "free", switch = "y") +
  scale_fill_manual(values = response_colours, guide = "none") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = "Proportion of genomes with trait present") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        axis.text          = element_text(size = 7, colour = "black"),
        axis.title         = element_text(size = 7),
        strip.placement    = "outside",
        strip.text.y.left  = element_text(angle = 0, size = 7, face = "bold"),
        panel.spacing.y    = unit(1.3, "lines"))

# View plots
fig3a
fig3b

# Save plots
save_plot(file.path(RESULTS_DIR, "Fig3b_trait_proportions.pdf"), fig3b,
          base_height = 5, base_width = 4.5)
save_plot(file.path(RESULTS_DIR, "Fig3a_trait_nmds.pdf"), fig3a,
          base_height = 4, base_width = 4.5)


