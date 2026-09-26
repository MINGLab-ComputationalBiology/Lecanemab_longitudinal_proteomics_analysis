# Enrichment references

Reference files are not redistributed in this code package. The descriptions below are taken from the supplied analysis dependencies; external downloads were not revalidated during packaging.

## Cell and microglia analysis

| Reference | Acquisition and local location |
| --- | --- |
| Allen human middle temporal gyrus cell atlas | Install `hodge2019data`; the code uses `data_Hodge2019` and `metadata_Hodge2019` |
| ROSMAP multi-region microglia | Downloaded by `build_references()` into `references/cache/SunVictor2025_ROSMAP_microglia_clusterDEGs.txt` |
| Olah 2018 aged human microglia | Downloaded by `build_references()` into `references/cache/Olah2018_HuMi_Aged_SuppData1.xlsx` |
| Curated microglia states | Explicit gene sets are included in `R/cell_helpers.R` |
| Green et al., Nature 2024 Mic.1-Mic.16 | Provide `references/41586_2024_7871_MOESM4_ESM.xlsx` from the publication supplement |

The Green workbook must contain a `DEGs` sheet with `state`, `gene`, `avg_log2FC`, `p_val_adj` and `cell.type` columns. The code retains microglial states matching `Mic.<number>`, positive log fold changes and adjusted P < 0.05.

For the Allen atlas, markers are ranked by positive log2 mean-expression ratio with a 0.1 offset: up to 160 genes per broad class and 100 per subclass, requiring at least 5 cells in the group. ROSMAP markers retain positive effects and up to 80 genes per cluster, ranked by adjusted P and effect. Olah markers retain positive `Fold.Change` values, as in the source implementation.

The original automatic-download endpoints are retained in `R/cell_helpers.R`. For offline use, populate the cache with matching files first. Preserve exact reference snapshots and record checksums with any reproducibility archive.

## Optional anti-amyloid brain signatures

Set `config$run_anti_amyloid = TRUE` only after populating `references/anti_amyloid/`:

| Filename | Source label used in the original workflow |
| --- | --- |
| `natmed_fig4.xlsx` | Nature Medicine 2025 anti-amyloid immunization brain data, Figure 4 source data |
| `natmed_fig5.xlsx` | Same study, Figure 5 source data |
| `immunization_moesm2.xlsx` | Same study, supplementary workbook |
| `immunization_moesm4.xlsx` | Same study, supplementary workbook |
| `natneuro_fig4.xlsx` | Nature Neuroscience 2025 lecanemab study, Figure 4 source data |
| `lecanemab_fcgr.xlsx` | Same lecanemab study, `Table 4` |
| `lecanemab_modules.xlsx` | Same lecanemab study, module gene columns on the first sheet |
| `lecanemab_atm_pam.xlsx` | Same lecanemab study, first sheet containing `Set` and `Overlap` |

`natneuro_fig5.xlsx` is listed in the inherited configuration but is not read by the included signature builder. Exact sheet names and extraction rules are in `R/anti_amyloid_helpers.R`. The supplied scripts do not provide full bibliographic/download metadata for every renamed workbook; match the original reference files rather than substituting a similarly named publication. Missing sheets may be skipped by the inherited extraction functions, so inspect `Extracted_Signature_Genes` before interpreting this optional comparison.
