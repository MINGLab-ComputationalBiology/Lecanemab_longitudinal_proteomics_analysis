# Module-based GSEA

Run commands from this directory. All runtime paths are relative to the working directory. Study inputs are not included.

## Dependencies and configuration

R packages: optparse, data.table, dplyr, openxlsx, fgsea, ggplot2, readr, and RColorBrewer. Sunburst plots additionally require MEGENA and a module hierarchy table with module.id and module.parent; the repair helper is embedded.

## Module GSEA from subgroup workbooks

From `co-expression module geneset/`, provide:

```text
data/
  Each_Subgroup_Independent_PrePost_Effects_Summary_MeanGroup.xlsx
  MEGENA_module_members.txt
  MEGENA_module_table.txt          # optional, for Sunburst
```

The workbook requires `Protein` and the selected ranking column (default `t_value`) in each analyzed sheet. Module membership is a two-column protein ID / module table; the reader names its first two columns `id` and `module`. The optional hierarchy requires `module.id` and `module.parent`.

```bash
Rscript gsea_analysis_DEPlist_merged.R --deplist ./data/Each_Subgroup_Independent_PrePost_Effects_Summary_MeanGroup.xlsx --module ./data/MEGENA_module_members.txt --module_table ./data/MEGENA_module_table.txt --output ./output_DEPlist
```

Use `--help` to inspect `--file_type`, `--include_sheets`, `--exclude_pattern`, and other options. Each comparison is exported to its own output subdirectory, with module GSEA results, significant modules when present, ranked proteins, input/meta tables, and optional figures. Cross-group summaries are written to the output root.

## Module GSEA from continuous-interaction workbooks

From `co-expression module geneset/`, place the interaction Excel files in `data/interaction/` and provide the same membership/hierarchy tables:

```bash
Rscript gsea_analysis_continuous_interaction_merged.R --dep_dir ./data/interaction --module ./data/MEGENA_module_members.txt --module_table ./data/MEGENA_module_table.txt --output ./output_continuous_interaction
```

The default ranking column is the interaction `t_value`. `--include_files` restricts the analyzed files. If `--reverse_nes_groups` is used, main outputs/plots reverse NES for the selected comparisons while `*_origin.*` retains original NES. Interpret direction using the selected options and originating model.
