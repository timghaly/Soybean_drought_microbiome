# Soybean drought and rewetting — analysis code

Analysis code for Ghaly et al., *Drought and rewetting drive distinct microbial
responses across soil compartments and reveal Trinickia as a candidate genus
for soybean drought resilience*.

## Contents

| Script | Analysis | Manuscript output |
|---|---|---|
| `R/01_diversity_taxonomic_functional.R` | Alpha- and beta-diversity of taxonomic and functional composition, rhizosphere and bulk soil | Fig. 1a–f; Fig. S3 |
| `R/02_maaslin2_pathway_models.R` | Community-level HUMAnN 3 pathway responses (MaAsLin2) | Fig. S4a |
| `R/03_select_representative_marker.R` | Selection of a single ribosomal marker as representative OTU classification | Fig. S2 |
| `R/04_otu_pathway_associations.R` | Spearman associations between S5 OTUs and drought-responsive pathways | Fig. S4b |
| `R/05_mag_absolute_abundance_responses.R` | Per-genome log2FC from calibrated absolute MAG abundances; two-proportion z-tests between compartments | Fig. 2a, 2b |
| `R/06_mag_trait_nmds_envfit.R` | NMDS of absolute genome abundances with functional trait vector fitting | Fig. 3a, 3b |
| `R/07_trinickia_plant_biomass.R` | Time-adjusted association between *Trinickia* and plant host biomass | Fig. 5; Fig. S12 |

## Running order

Scripts 01, 02, 03 and 05 are independent. The remaining three consume outputs
written to `results/`:

```
02 ──> 04      drought_responsive_pathways.tsv, pathway_effect_sizes_three_models.tsv
03 ──> 04      identifies the representative marker (S5 in this dataset)
05 ──> 06      genome_response_classification.tsv
```

Each script reads from `data/` and writes to `results/`, both relative to the
working directory. Set `DATA_DIR` and `RESULTS_DIR` at the top of a script to
point elsewhere. No script calls `setwd()`.

## Expected input layout

```
R/data/
    sample_metadata.txt                    Sample, Sample_type, Treatment,
                                           Time_point, GWC_perc
    OTU_tables/
      TSS_normalised_<marker>_OTU_table.txt    14 ribosomal marker tables
    humann3/
      All_pathabundance_unstratified.Bulk_soil.tsv
      All_pathabundance_unstratified.Rhizosphere.tsv
    SingleM/
      All.prokaryotic_fraction.tsv
    Genome_abundances/
      genome_absolute_abundances.rhizo.tsv
      genome_absolute_abundances.soil.tsv
      genome_abund_metadata.txt
    Genome_functions/
      FeGenie.operon_counts.filtered.tsv
      EcoFoldDB.genome_trait_matrix.tsv
    genome_phyla.tsv                       GenomeID, Phylum
    Plant_growth_Trinickia_data.txt
```

Sample identifiers encode compartment, treatment arm, time point and
replicate: `R`/`S` for rhizosphere and bulk soil, `C`/`D` for control and
drought, `T0` for the pre-treatment baseline. For example `RD3A` is
rhizosphere, drought, T3, replicate A.
