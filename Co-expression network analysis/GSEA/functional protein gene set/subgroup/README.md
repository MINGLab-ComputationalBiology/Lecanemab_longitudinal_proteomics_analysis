# Full GO BP subgroup GSEA

Run commands from this directory. All runtime paths are relative to the working directory. Study inputs are not included.

## Dependencies and configuration

R packages: fgsea and openxlsx. Paths, six analysis sheets, and parameters are configured at the top of run_fgsea_full_gobp.R.

## Full GO BP subgroup GSEA

From `functional protein gene set/subgroup/`, provide:

```text
run_fgsea_full_gobp.R
data/
  Olink_Each_Subgroup_Independent_PrePost_Effects_Summary.xlsx
  c5.go.bp.v2024.1.Hs.symbols.gmt
```

```bash
Rscript run_fgsea_full_gobp.R
```

The six sheets are configured directly in `run_fgsea_full_gobp.R`: high/low Tau, stable-improve/decline MMSE, and fast/slow CL clearance. Each requires `Protein` and `t_value`. Duplicate proteins retain the row with the largest absolute t statistic, followed by descending signed-t ranking. No Python configuration is needed.

Outputs are written to `fgsea_full_GOBP/`, including per-sheet CSV files, combined CSV/Excel tables, and a workbook selected by nominal `pval <= 0.05`. The R implementation uses `fgseaSimple` with 1,000 permutations, seed 42, and gene-set sizes of 10-500. Its `padj` is BH-adjusted within each comparison. GSEApy and fgsea use different implementations; NES, P values, and FDR values are not expected to match exactly. GSEApy-specific FWER and percentage columns are not produced.
