# HuMicA GSEA and lollipop plots

Run commands from this directory. All runtime paths are relative to the working directory. Study inputs are not included.

## Dependencies and configuration

Python packages: gseapy, pandas, numpy, and openpyxl. R packages: ggplot2, dplyr, readr, and scales. Edit config.py and config.R for relative paths and display settings.

## HuMicA microglial subtype GSEA and lollipop plot

From `microglia gsea/`, provide:

```text
config.py
config.R
data/
  41467_2025_56124_MOESM4_ESM.xlsx
  Olink_Each_Subgroup_Independent_PrePost_Effects_Summary.xlsx
  CrossSectional_CIpos_vs_CUneg_All_Proteins.xlsx
  0M vs 6MTreatment_MainEffect_PC1_Adjusted_All_Proteins.xlsx
```

Run in this order:

```bash
python build_humica_gmt.py
python run_humica_subgroup_gsea.py
Rscript plot_humica_lollipop.R
```

The marker builder reads the first Excel sheet with the second row as its header and expects `Gene`, `cluster`, `p_val`, `avg_log2FC`, and `p_val_adj`. It retains markers with **`avg_log2FC > 0.25` and `p_val_adj < 0.05`**, producing `fgsea_HuMicA/HuMicA_microglia_subtypes.gmt` and a gene-set-size table. If the GMT is already available, it can be placed at that path and the build step omitted.

The analysis runs the two extra whole-file comparisons plus eligible sheets from the subgroup workbook, skipping the audit sheet and subgroup sheets outside the configured comparisons. It writes per-comparison results, `fgsea_HuMicA_all.csv`, `fgsea_HuMicA_compact.csv`, and `NES_heatmap_HuMicA.csv` under `fgsea_HuMicA/`.

The plot reads the compact CSV and the group ordering, labels, and colors from `config.R`, exporting PNG/PDF and plotting data into `fgsea_HuMicA/HuMicA_lollipop/`. It displays the configured comparisons only. Existing p-value/FDR fields are not recomputed by the plot.

The HuMicA workflow uses GSEApy.

## HuMicA marker data source

`41467_2025_56124_MOESM4_ESM.xlsx` is Supplementary Data 2 from:

Martins-Ferreira, R. et al. The Human Microglia Atlas (HuMicA) unravels changes in disease-associated microglia subsets across neurodegenerative conditions. *Nature Communications* **16**, 739 (2025). [Article and supplementary files](https://www.nature.com/articles/s41467-025-56124-1). DOI: [10.1038/s41467-025-56124-1](https://doi.org/10.1038/s41467-025-56124-1).

Download Supplementary Data 2 from the article page and retain the original filename. This workbook supplies the HuMicA cluster-specific markers used in the enrichment workflows. Please cite the source publication when using these marker data.

Place the workbook in `data/` under this directory before running `build_humica_gmt.py`.
