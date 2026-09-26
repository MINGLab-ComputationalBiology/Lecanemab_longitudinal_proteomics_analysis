# Interaction-effect module GSEA

Run commands from this directory. All runtime paths are relative to the working directory. Study inputs are not included.

## Dependencies and configuration

R packages: optparse, data.table, dplyr, openxlsx, fgsea, ggplot2, readr, and RColorBrewer. Sunburst plots additionally require MEGENA and a module hierarchy table with module.id and module.parent; the repair helper is embedded.

## Interaction-effect module GSEA

From `functional protein gene set/interation/`, provide the effect workbook and module tables in `data/`:

```bash
Rscript gsea_analysis_continuous_interaction_beta123_merged.R --xlsx "./data/Olink_Time_MMSEChange_Interaction_LMM_All_Effects(1).xlsx" --module ./data/MEGENA_module_members.txt --module_table ./data/MEGENA_module_table.txt --output ./output_gsea_Time_MMSEChange
```

The default sheet is `Time_x_Change`. Automatic ranking selects `Interaction_Std_t`, `Interaction_Raw_t`, or `t_value`. Main-effect sheets are rejected; a generic `t_value` column must contain interaction statistics. The script also supports directory input through `--dep_dir`.

This script uses an ID/module membership table as its gene-set definition. Use the sibling subgroup directory for the included full-GO-BP subgroup analysis.

Module GSEA uses `set.seed(42)`, `minSize = 5`, `maxSize = 500`, and `nPermSimple = 10000`.
