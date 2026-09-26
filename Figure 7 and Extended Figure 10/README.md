# Figure 6: Olink and NULISA

Independent R workflows for the full Figure 6 analysis and selected boxplot panels. Each platform reads its own DEP table, fits its own models, and writes separate outputs. Each workflow includes model fitting, feature selection, trajectory classification and platform-specific figures. Selected boxplots use four columns per platform; a fixed random seed makes jitter reproducible within a run environment.

## Run

Run commands from this folder (R and Arial font required):

```sh
Rscript install_packages.R
Rscript Olink/01_full_figure.R
Rscript Olink/02_selected_boxplots.R
Rscript NULISA/01_full_figure.R
Rscript NULISA/02_selected_boxplots.R
```

The two platforms can be run independently. Dependencies are installed from CRAN only when missing; versions are not pinned. Each successful run writes `sessionInfo.txt`. Cairo/ragg may require operating-system graphics libraries.

## Inputs

Data are not included. Default inputs:

- `data/main.xlsx`: original combined analysis workbook, first sheet. Preserve the original column order: Olink proteins at columns 688–6088; NULISA proteins at 554–680, with `Aβ42/40` as an additional display marker. Required clinical fields include `HSID`, `Btherapy`, `ATherapy_Month`, `BFOLLOW`, `Diagnosis`, `AV45_visual`, `FOLLOW_Month`, `age`, `sex`, `edu`, `APOEstatus`; Olink additionally requires `Olink_Batch`.
- `data/olink_dep.xlsx` or `data/nulisa_dep.xlsx`: upstream Pre-versus-6M differential-protein results, first sheet, containing `Protein`, `P`, `FDR`, `Group`. This repository consumes those results; it does not recompute the upstream DEP analysis.

Override paths with positional arguments:

```sh
Rscript Olink/01_full_figure.R /path/main.xlsx /path/olink_dep.xlsx /path/output/full
Rscript Olink/02_selected_boxplots.R /path/output/full/analysis_results.xlsx /path/main.xlsx /path/olink_dep.xlsx /path/output/selected
```

Use the corresponding NULISA script and DEP file for NULISA. The selected NULISA workflow refits the prespecified Aβ42 display marker and therefore needs the main workbook and NULISA DEP table. Olink selected panels only need the analysis workbook; positions 2 and 3 are placeholders when overriding output.

An existing combined full-analysis workbook is also accepted by each selected-panel script. To replay selected panels directly from an existing selected-panel source workbook, pass it as argument 5 (no model refitting):

```sh
Rscript Olink/02_selected_boxplots.R unused unused unused outputs/Olink/selected /path/selected_source.xlsx
Rscript NULISA/02_selected_boxplots.R unused unused unused outputs/NULISA/selected /path/selected_source.xlsx
```

Replay requires sheets `Feature_Metadata` and `Plot_Source_Points`, as produced by a compatible selected-panel workflow or this package. Each script filters these sheets to its own platform.

## Outputs and interpretation

`outputs/<platform>/full/`: scatter, heatmap, trajectory, marker-boxplot, 12-month manuscript panels, 18-month longitudinal panels, all-DEP boxplot PDF, `analysis_results.xlsx`, and `summary_counts.csv`.

`outputs/<platform>/selected/`: v1/v2 selected boxplots in PDF, SVG, PNG and TIFF, `selected_source_data.xlsx`, and `selected_summary.csv`.

Models adjust for age, sex, education, APOE status and platform PC1, with Olink batch adjustment only for Olink. Repeated observations use a participant random intercept; the original linear-model fallback is retained. Significant DEP selection uses FDR < 0.05. Reference-aligned longitudinal scores are `(time - Pre) / (CU - Pre)` using model estimates.

The selected-panel plotting function retains the original behavior: missing display-adjusted values fall back to adjusted abundance, including values flagged by the IQR display rule. The full-panel display logic is unchanged. Statistical asterisks originate from upstream Pre-versus-6M results (or the ratio-specific fit); they are not new three-group omnibus tests. 

## Using Figure 2 differential results

The Figure 2 differential-analysis package exports an all-protein Excel workbook for each platform. Copy the Olink workbook into `data/olink_dep.xlsx` and the NuLISA workbook into `data/nulisa_dep.xlsx`, or provide their paths as command-line arguments. These workbooks must contain `Protein`, `P`, `FDR` and `Group` on the first sheet. Protein labels and the analyzed cohort must match the Figure 6 inputs. The Figure 2 protein-column lists do not replace the positional column schema required by these Figure 6 scripts.

## Validation

All R scripts passed syntax parsing during the current cleanup, and this cleanup changed only documentation and script header comments. Prior validation records report successful selected-panel execution/replay and figure spot checks; see `VALIDATION.md` for the distinction between earlier checks and the current cleanup. Full model fitting and the NuLISA selected-marker refit have not been validated end to end. Exact numerical equivalence to manuscript results has not been established.

## Uploading and data handling

Upload this directory's code and documentation to the repository root, preserving the `Olink/`, `NULISA/` and `data/` directory structure. The `README.md` file is the repository landing page. The archive contains no participant data, generated results, personal paths, account identifiers or R history files.

Place de-identified input workbooks in `data/` only in your local working copy. Generated source-data workbooks may contain participant-level records and should remain local unless approved for release. `.gitignore` excludes input data, outputs and local session files from ordinary Git operations; browser uploads require selecting the intended files manually.

No reuse license or author/citation identity is assigned. Repository maintainers can add the agreed license and article citation separately.
