# HuMicA microglial subtype enrichment

Run commands from this directory. Input and output paths are relative to this working directory. Study data are not included.

## Required inputs

`MEGENA_module.tsv` (`id`, `module`), `background_proteins.txt` (one identifier per line, no header), and `41467_2025_56124_MOESM4_ESM.xlsx`. The marker workbook requires Gene, cluster, p_val, avg_log2FC, and p_val_adj. Sunburst plotting also uses `MEGENA_module_table.txt` and `MEGENA_Sunburst_Allen_Celltype_merged.csv` from the Allen cell-type workflow. Place these inputs in this directory.

## Dependencies

R packages: dplyr, tidyr, tibble, stringr, readxl, openxlsx, ggplot2, org.Hs.eg.db, AnnotationDbi, RColorBrewer, and MEGENA.

## Execution order

```bash
Rscript humica_microglia_enrichment_merged_standardized.R
```

Run the Allen cell-type workflow first to obtain its annotation CSV. Configure inputs and marker thresholds at the top of this script. Its default marker thresholds differ from the separate HuMicA GSEA marker builder. Sunburst hierarchy repair is embedded.

## Outputs

`MEGENA_HuMicA_Microglia_Enrichment.xlsx`, `MEGENA_HuMicA_Microglia_Enrichment.csv`, `HuMicA_marker_sets_used.csv`, and Sunburst plots.

## HuMicA marker data source

`41467_2025_56124_MOESM4_ESM.xlsx` is Supplementary Data 2 from:

Martins-Ferreira, R. et al. The Human Microglia Atlas (HuMicA) unravels changes in disease-associated microglia subsets across neurodegenerative conditions. *Nature Communications* **16**, 739 (2025). [Article and supplementary files](https://www.nature.com/articles/s41467-025-56124-1). DOI: [10.1038/s41467-025-56124-1](https://doi.org/10.1038/s41467-025-56124-1).

Download Supplementary Data 2 from the article page and retain the original filename. This workbook supplies the HuMicA cluster-specific markers used in the enrichment workflows. Please cite the source publication when using these marker data.

Place the workbook in this directory alongside the enrichment script.
