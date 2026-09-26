# Allen cell-type enrichment

Run commands from this directory. Input and output paths are relative to this working directory. Study data are not included.

## Required inputs

`MEGENA_module.tsv` with `id` and `module` columns; `background_proteins.txt` with one measured protein identifier per line and no header; `MEGENA_module_table.txt` with the module hierarchy. Atlas files `data_Hodge2019.rda` and `metadata_Hodge2019.rda` belong in `allen_hodge2019_data/`.

## Dependencies

R packages: dplyr, tidyr, tibble, stringr, openxlsx, ggplot2, org.Hs.eg.db, AnnotationDbi, RColorBrewer, and MEGENA. The downloader uses base R and requires network access.

## Execution order

```bash
Rscript download_allen_hodge2019_data_standardized.R
Rscript cell_type_enrichment_merged_standardized.R
```

Skip the download step when the atlas files are already present. Marker selection settings are near the top of the enrichment script. Sunburst hierarchy repair is embedded.

## Outputs

Enrichment tables, marker tables, and PDF/PNG Sunburst figures in this directory. `MEGENA_Sunburst_Allen_Celltype_merged.csv` is used by the microglial subtype workflow.
