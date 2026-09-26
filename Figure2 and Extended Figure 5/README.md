# Paired longitudinal proteomics and enrichment analysis

R code for baseline-to-month-6 differential protein analysis on Olink and NuLISA, followed by Olink differential protein enrichment analysis.

This repository contains analysis code only. Participant-level data and reference workbooks are not bundled. The scripts require the preprocessed study inputs described in [data/README.md](data/README.md); they do not perform assay normalization or select the study's clinical eligibility cohort.

## Repository contents

| File | Purpose |
| --- | --- |
| `scripts/01_olink_differential.R` | Paired Olink mixed models, PC1 analysis, volcano plots and effect-size histogram |
| `scripts/02_nulisa_differential.R` | Paired NuLISA mixed models and corresponding outputs |
| `scripts/03_enrichment.R` | Olink GO biological process ORA, cell-type ORA and ranked enrichment; optional brain-signature comparison |
| `R/` | Bundled input validation, enrichment and plotting functions |
| `config.R` | Input/output paths and optional analysis settings |
| `install_packages.R` | CRAN and Bioconductor dependency installation |
| `references/README.md` | External reference requirements |
| `VALIDATION.md` | Validation performed and remaining limits |
| `CHANGES.md` | Packaging changes relative to the supplied scripts |

## Running the analyses

Use a separate R session for each command, with the working directory set to this repository's root.

```sh
Rscript install_packages.R
Rscript scripts/01_olink_differential.R
Rscript scripts/02_nulisa_differential.R
Rscript scripts/03_enrichment.R
```

Before running, supply the two longitudinal data files and protein-column lists, and obtain the reference files required for enrichment. Edit `config.R` if using other filenames. The enrichment input defaults to `outputs/olink/all_proteins.tsv`, produced by the Olink script. To analyze a previously generated table, set `config$enrichment_input` to its TSV path with the same column schema. Do not provide only significant proteins: the complete tested set is the enrichment background.

Package installation requires internet access. Compilation of packages may require platform-specific build tools and graphics libraries. `hodge2019data` and the cell reference matrices may require substantial memory. Package versions are not locked to the original analysis environment; each analysis saves `sessionInfo.txt` for the environment actually used.

## Differential protein analysis

1. Retain months 0 and 6, nonmissing participant identifiers, and rows with at least one measured protein. Olink additionally requires a nonmissing batch label.
2. Reject duplicate participant-time records. Retain participants with one measurement row at each time point.
3. Remove proteins with missing or zero overall standard deviation. Calculate protein PC1 using median imputation and scaled PCA on the retained global paired sample. Imputation is used for PCA only.
4. For each protein, retain complete model-variable records and require both time points again. Models require at least 15 rows, equivalent to at least 8 complete pairs. Proteins constant within that model sample are skipped.
5. Fit raw and standardized outcome models using maximum likelihood (`REML = FALSE`). Standardized outcomes use the mean and sample standard deviation within each protein's complete paired model sample.
6. Adjust the month-6 coefficient P values from the standardized models using Benjamini-Hochberg FDR within each platform's successfully fitted proteins. DAPs have FDR < 0.05; effect sign determines up/down regulation.

Olink model:

```r
Protein ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus +
  Protein_PC1 + Olink_Batch + (1 | HSID)
```

NuLISA uses the same formula without `Olink_Batch`. The standardized model replaces `Protein` with `Protein_scaled`. Month 0 is the reference, so a positive beta indicates a higher level at month 6. Raw beta retains the input assay scale; it is not automatically a fold change.

As in the supplied Olink script, a model that raises an error is retried without batch. This fallback now emits a warning; an error does not establish collinearity as its cause. A warning or singular-fit message alone does not trigger fallback. Failed protein models are skipped, so inspect the R console before interpreting results. The separate PC1 model uses REML and omits PC1 as a covariate. Its complete-case handling is inherited from `lmer`; it does not repeat the per-protein paired filtering after covariate missingness.

These models estimate within-participant pre/post associations. PC1 is a statistical summary of the protein matrix; the code does not establish its biological mechanism.

## Enrichment analysis

The supplied enrichment workflow is Olink-specific. It does not combine platforms or automatically run NuLISA enrichment.

- **Gene handling:** uppercase and trim protein labels, remove a terminal `_NPQ` suffix and numeric duplicate suffix, and normalize Greek alpha/beta characters. Where labels map to the same cleaned symbol, retain the row with the largest absolute rank statistic. This is label cleaning, not a general assay-ID-to-gene mapping service.
- **GO biological process ORA:** map human symbols to Entrez IDs using `org.Hs.eg.db`; build GO BP sets from `GOALL`; run `clusterProfiler::enricher` separately for all, up and down DAPs. The supplied universe is the mapped tested set; the effective universe also depends on GO annotation. Set sizes are 3-500, BH adjustment is used, and `pvalueCutoff = 1`. The original package-default `qvalueCutoff` is retained, so the returned table need not contain every tested term.
- **Cell-type ORA:** hypergeometric upper-tail tests against the cleaned tested-protein background. BH correction is applied separately within each DAP-set/reference-group combination.
- **Cell-type ranked enrichment:** `fgseaMultilevel`, using all background genes ranked by the model t statistic (standardized beta if t is missing), with set sizes 3-500. This step uses the full ranked list, not only DAPs. FDR < 0.25 is an exploratory export threshold inherited from the source script.
- **Optional anti-amyloid comparison:** set `run_anti_amyloid = TRUE` in `config.R` after providing the additional reference workbooks. The original overlap, rank and correlation functions are bundled. This exploratory module is disabled by default because it is separate from the requested GO/cell analyses.

GO plots display the top returned terms and are not restricted to FDR < 0.05. The barplot shows up to 8 terms; the treemap and its source sheet show up to 12. See the full tables for significance.

## Outputs

Outputs are written under `outputs/olink/`, `outputs/nulisa/` and `outputs/enrichment/` to prevent overwriting between platforms. Differential analyses save all-protein Excel/TSV tables, PC1 descriptive/model statistics, PC1 plots, two volcano plots and a standardized-beta histogram. Enrichment saves result/source-data workbooks and PDF/SVG/PNG/TIFF figures.

The principal differential table columns are `Protein`, `Raw_Beta`, `Raw_SE`, `Std_Beta`, `Std_SE`, `t_value`, `P`, `FDR` and `Group`.

## Data and repository preparation

Use study-approved de-identified data locally. The supplied package includes no subject records, author names, email addresses, institutional affiliations or personal filesystem paths. `.gitignore` excludes input data, downloaded references, generated outputs and R session files. This exclusion applies to Git operations; browser uploads still require selecting only the intended code/documentation files.

No reuse license or author/citation identity is assigned by this package. Repository maintainers can add the agreed license and article citation separately. Reproducing the publication requires the exact eligible cohort, preprocessing, assay-column lists, reference snapshots and analysis environment; those cannot be inferred from the scripts alone.
