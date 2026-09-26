# Module ranking and enrichment visualization

Run commands from this directory. Input and output paths are relative to this working directory. Study data are not included.

## Required inputs

A GSEA result root with one subdirectory per comparison, each containing `gsea_module_results.csv` with Module, NES, and padj fields. Optional track-map and cell-annotation files can be provided through command-line options.

## Dependencies

R packages: optparse, dplyr, tidyr, purrr, readr, RColorBrewer, ACAT, and NetWeaver. Reading Excel annotations additionally requires readxl.

## Execution order

```bash
Rscript plot_gsea_ranking_acat_0907_standardized.R --gsea_dir ./gsea_results --output ./ranking_output
```

Run module GSEA before ranking. Replace `./gsea_results` with the relative path to those results. Use `--help` for display and annotation options. The script combines supplied GSEA padj values using ACAT.

## Outputs

ACAT ranking tables and fan plots under the requested output location.
