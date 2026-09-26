# Code for protein co-expression network analysis

## MEGENA network construction

| Script or directory | Purpose |
|---|---|
| `build_megena_network_standardized.R` | Construct protein co-expression networks using MEGENA and identify modules and hub proteins. |

Run the following commands from this directory, replacing the example input paths with your own relative paths.

```bash
# CI+ group (n = 204)
Rscript build_megena_network_standardized.R root.dir=./ data.file=./data/CI_adjusted.csv

# Post-treatment group (n = 122)
Rscript build_megena_network_standardized.R root.dir=./ data.file=./data/post_adjusted.csv

# Mixed baseline group (n = 282)
Rscript build_megena_network_standardized.R root.dir=./ data.file=./data/mix_adjusted.csv
```

## Module enrichment and annotation

### Cell-type enrichment

| Script or directory | Purpose |
|---|---|
| `Enrichment/celltype` | Test modules for enrichment of cell-type markers from the Allen human brain dataset. |
| `Enrichment/Microglia subtype` | Test modules for enrichment of microglial subtype markers from the HuMicA dataset. |

### Functional enrichment

| Script or directory | Purpose |
|---|---|
| `Enrichment/Functional enrichment/Enrich_by_msigdb_v2_GOslim_standardized.R` | Characterize module functions using Gene Ontology biological process (GO BP) and GO Slim gene sets. |
| `Enrichment/Functional enrichment/plot_annotation_sunburst_merged_standardized.R` | Visualize module annotations and enrichment results as sunburst plots. |

## Module-based GSEA and ranking

### Module-based GSEA

| Script or directory | Purpose |
|---|---|
| `GSEA/co-expression module geneset` | Perform gene set enrichment analysis (GSEA) on ranked protein statistics using MEGENA modules as gene sets, and visualize the results as sunburst plots. |

### Module ranking

| Script or directory | Purpose |
|---|---|
| `Rank_MEGENA_network_modules/plot_gsea_ranking_acat_0907_standardized.R` | Combine GSEA FDR values across comparisons using ACAT to rank modules and visualize their enrichment patterns. |

## GSEA of pre- and post-treatment comparisons

| Script or directory | Purpose |
|---|---|
| `GSEA/functional protein gene set/interation` | Perform module-based GSEA for the time-by-modifier interaction only, and generate sunburst plots. |
| `GSEA/functional protein gene set/subgroup` | Perform GO BP GSEA on ranked protein statistics from subgroup analyses. |

## Hub-centered subnetwork analysis

| Script or directory | Purpose |
|---|---|
| `hub-centered network` | Extract and compare protein subnetworks centered on microglia-associated hubs, and characterize their functional and cell-type enrichment. |

## Code-to-figure mapping

| Figure | Script or directory | Purpose |
|---|---|---|
| Figure 3A, 3E | `plot_whole_network/plot_whole_network_standardized.R` | Visualize protein co-expression networks and their module organization. |
| Figure 3B; Extended Data Figure 8A | `Rank_MEGENA_network_modules/plot_gsea_ranking_acat_0907_standardized.R` | Rank modules using ACAT and visualize enrichment patterns across comparisons. |
| Figure 3C, 5A-C; Extended Data Figure 6A, 8B-G | `GSEA/co-expression module geneset` | Perform GSEA using MEGENA modules as gene sets and display the results as sunburst plots. |
| Figure 3D | `Enrichment/Functional enrichment` | Characterize module functions through enrichment analysis and visualize annotations as sunburst plots. |
| Figure 4A | `hub-centered network` | Extract, compare, and visualize hub-centered protein subnetworks. |
| Figure 4B, 4C | `Enrichment/Microglia subtype` | Assess module enrichment for HuMicA microglial subtype markers. |
| Figure 5A-C | `GSEA/co-expression module geneset/gsea_analysis_continuous_interaction_merged.R` | Perform module-based GSEA on ranked interaction statistics and visualize enrichment as sunburst plots. |
| Figure 5E | `GSEA/functional protein gene set/interation/gsea_analysis_continuous_interaction_beta123_merged.R` | Perform module-based GSEA for interaction effects only, and generate sunburst plots. |
| Figure 5F | `GSEA/functional protein gene set/subgroup/run_fgsea_full_gobp.R` | Compute GO BP enrichment from subgroup-specific protein rankings. |
| Figure 5G | `GSEA/microglia gsea` | Perform GSEA using HuMicA microglial subtype marker sets and visualize the results as lollipop plots. |
| Extended Data Figure 6B | `Enrichment/Functional enrichment` | Characterize the functional enrichment of three microglia-associated modules. |

## Running the code

Consult the directory-specific README files and the configuration sections in the scripts for required inputs, dependencies, and execution order. All paths in the tables are relative to this directory; runtime input and output paths are relative to the working directory specified by each workflow.

## Directory instructions

- [Enrichment](Enrichment/README.md)
- [Enrichment/celltype](Enrichment/celltype/README.md)
- [Enrichment/Functional enrichment](Enrichment/Functional%20enrichment/README.md)
- [Enrichment/Microglia subtype](Enrichment/Microglia%20subtype/README.md)
- [GSEA](GSEA/README.md)
- [GSEA/co-expression module geneset](GSEA/co-expression%20module%20geneset/README.md)
- [GSEA/functional protein gene set](GSEA/functional%20protein%20gene%20set/README.md)
- [GSEA/functional protein gene set/interation](GSEA/functional%20protein%20gene%20set/interation/README.md)
- [GSEA/functional protein gene set/subgroup](GSEA/functional%20protein%20gene%20set/subgroup/README.md)
- [GSEA/microglia gsea](GSEA/microglia%20gsea/README.md)
- [hub-centered network](hub-centered%20network/README.md)
- [plot_whole_network](plot_whole_network/README.md)
- [Rank_MEGENA_network_modules](Rank_MEGENA_network_modules/README.md)

Network construction requires R packages MEGENA, data.table, igraph, foreach, and doParallel. Run the commands above from this directory with an adjusted protein matrix; inspect the configuration section in `build_megena_network_standardized.R` for additional options.

## HuMicA marker data source

`41467_2025_56124_MOESM4_ESM.xlsx` is Supplementary Data 2 from:

Martins-Ferreira, R. et al. The Human Microglia Atlas (HuMicA) unravels changes in disease-associated microglia subsets across neurodegenerative conditions. *Nature Communications* **16**, 739 (2025). [Article and supplementary files](https://www.nature.com/articles/s41467-025-56124-1). DOI: [10.1038/s41467-025-56124-1](https://doi.org/10.1038/s41467-025-56124-1).

Download Supplementary Data 2 from the article page and retain the original filename. This workbook supplies the HuMicA cluster-specific markers used in the enrichment workflows. Please cite the source publication when using these marker data.
