# GO BP and GO Slim enrichment

Run commands from this directory. Input and output paths are relative to this working directory. Study data are not included.

## Required inputs

`MEGENA_module.tsv` with `id` and `module` columns, `background_proteins.txt` with one identifier per line and no header, and `MEGENA_module_table.txt` for Sunburst plotting.

## Dependencies

R packages: clusterProfiler, org.Hs.eg.db, AnnotationDbi, dplyr, writexl, ggtree, biomaRt, ggplot2, enrichplot, GO.db, RColorBrewer, and MEGENA. Online Ensembl BioMart access is required for GO Slim annotations and some identifier conversions.

## Execution order

```bash
Rscript Enrich_by_msigdb_v2_GOslim_standardized.R
Rscript plot_annotation_sunburst_merged_standardized.R
```

The plotting script defaults to `GO_enrichment_results_GOslim/goslim/all_modules_GOSlim_BP.csv`; edit `enrich_file` to select another table. GO Slim retains all retrieved ontologies, despite the historical BP filenames. Sunburst hierarchy repair is embedded.

## Outputs

Enrichment tables under `GO_enrichment_results_GOslim/`, identifier mapping tables, annotation CSV files, and `Module_Pathway_Sunburst_clustered.pdf`.
