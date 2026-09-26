# Hub-centered MEGENA / CoDiNA network workflow

This package compares existing baseline CI+ and post-treatment MEGENA planar filtered networks (PFNs), analyzes hub-centered neighborhoods, and reproduces the associated enrichment and TREM2 network figures. It does not build PFNs from protein abundance matrices or fit treatment models.

The scripts use relative paths. **Run all commands with this `hub-centered network` directory as the working directory.**

## 1. Required inputs

Place the following files in this directory structure before running:

```text
hub-centered network/
  README.md
  run_all.R
  run.sh
  run_codina.R
  analyze_figure_B_twohop_enrichment.R
  plot_figure_B_twohop_enrichment.R
  plot_figure_A_fullPFN_lookup.R
  plot_TREM2_FigureB_network.R
  plot_TREM2_horizontal_46.R
  test_neighborhood.R
  CI/
    MEGENA_Network.txt
  therapy_paired_post/
    MEGENA_Network.txt
  data/
    brain_enrichment.rds
  Time_0M6M_DeltaNPX_PC1_Adjusted_LMM_Results.xlsx
```

Input data are not included in this code-only package and are not downloaded automatically.

| Input | Required content |
|---|---|
| Both `MEGENA_Network.txt` files | Tab-separated `row`, `col`, and `weight` columns. Endpoints are protein/gene symbols; weights are finite signed correlations in [-1, 1]. Use consistent identifiers across networks and annotation files. |
| `data/brain_enrichment.rds` | An R object containing `$harm_coarse`, convertible to a data frame with `source`, `harmonized`, and `gene`. The original analysis uses harmonized Allen, PFC427, and SEA-AD marker libraries. This is not an enrichment-result table or the raw Allen atlas. |
| Treatment workbook | Worksheet **`Sheet 1`**, with unique `Protein` identifiers and columns `P`, `Raw_Beta`, and `FDR`. Every displayed TREM2-neighborhood protein must match. `Raw_Beta` is interpreted as 6 months minus baseline. This workbook is an external model result; it is not generated here. |

The files under `CI/` represent the **baseline CI+ cohort**, not the paired-pre cohort. CoDiNA's internal label `Pre` refers to this CI input. Node colors use the separate paired post-versus-pre treatment workbook.

## 2. R dependencies

Required packages across the full workflow:

```r
c("CoDiNA", "data.table", "igraph", "AnnotationDbi", "org.Hs.eg.db",
  "GO.db", "ggplot2", "ggrepel", "readxl", "patchwork", "svglite",
  "ragg", "pdftools", "scales")
```

`AnnotationDbi`, `org.Hs.eg.db`, and `GO.db` are Bioconductor packages. Use the original analysis environment/package versions when available. Annotation database versions can change enrichment results; this package does not supply a version lockfile. The CoDiNA wrapper modifies the loaded `MakeDiffNet` function locally to retain the specified cutoff and accommodate `data.table` grouping behavior, so run the supplied integration test with your CoDiNA version.

Figures request **Arial**, Cairo PDF support, and the SVG/raster devices supplied by the packages above. Missing/substituted fonts can affect layout and PDF text checks. Several plotting scripts enforce minimum effective font sizes and expected labels.

Check dependencies, file presence, Cairo support, and whether CoDiNA output directories are empty:

```bash
Rscript run_all.R --check
```

This preflight does not verify every input schema or reproduce a figure. Those checks run in the individual scripts. It never installs packages or downloads data.

## 3. Full workflow

Run the high-contrast final network variant:

```bash
Rscript run_all.R
```

Or select the pastel final network variant:

```bash
Rscript run_all.R --pastel
```

On Bash-compatible systems, `bash run.sh --pastel` runs the same workflow. On Windows, use the `Rscript` commands directly in PowerShell.

## 4. Step-by-step commands and dependencies

### Step 1: CoDiNA classifications and union two-hop candidate neighborhoods

```bash
Rscript run_codina.R --dir . --kind pfn --cutoff 0.33 --seeds TREM2 --hops 2 --neighbor-cutoff 0.33 --out codina_TREM2_2hop
Rscript run_codina.R --dir . --kind pfn --cutoff 0.33 --seeds CD163,CSF1R --hops 2 --neighbor-cutoff 0.33 --out codina_M93_2hop
Rscript run_codina.R --dir . --kind pfn --cutoff 0.33 --seeds TNFRSF1B,IL18BP,TNFRSF1A,TNFRSF4,CD74,SIRPB1 --hops 2 --neighbor-cutoff 0.33 --out codina_M90_2hop
```

The comparable node universe consists of endpoints observed in both PFNs. Neighborhood reachability uses the union of thresholded edges with **`abs(weight) > 0.33`**, not `>=`. Each output has a `pfn/` subdirectory containing candidate nodes, per-condition induced edges, node-universe audits, and CoDiNA edge classes. Induced edge exports can contain weights below the reachability threshold; subsequent analyses apply the threshold explicitly.

These are hub-defined neighborhoods, not restrictions to every member of the original M124/M93/M90 modules. `--modules` and `--module` are optional features of `run_codina.R`, but are not used by this reproduction workflow. `--target` exports incident classified edges; it does not replace `--seeds` neighborhood extraction.

### Step 2: Native condition-specific neighborhoods and enrichment

```bash
Rscript analyze_figure_B_twohop_enrichment.R
```

Requires all three Step 1 outputs, both full PFNs, and the brain marker library. Recomputes separate two-hop reachability in CI and Post, checks it against the full PFNs, then runs one-sided hypergeometric ORA for GO BP/CC/MF and brain cell markers. It also analyzes neighborhoods after removing the seeds.

Output directory: `Figure_B_twohop_enrichment/`. Key files:

- `native_twohop_nodes.csv` and `native_twohop_edges.csv`.
- `neighborhood_summary.csv` and node/background/mapping audits.
- `GO_ORA_all_terms.csv.gz`, `GO_ORA_FDR05.csv`.
- `celltype_ORA_all.csv`, `celltype_ORA_FDR05.csv`.
- `Figure_B_analysis.rds`, used by Step 3.

GO sets contain 5-500 ontology-annotated background proteins; marker sets require at least five measured markers. BH corrections retain both `FDR_within_neighborhood` and `FDR_across_six`. Across-six correction is performed separately by ontology or marker family and by inclusion/exclusion of seeds. Zero-overlap eligible sets remain in the tested families.

### Step 3: Figure B enrichment panel and its source data

```bash
Rscript plot_figure_B_twohop_enrichment.R
```

Requires `Figure_B_analysis.rds`. Exports main and seed-exclusion sensitivity panels in PDF/SVG/PNG/TIFF, plus `Figure_B_source_data.csv` and `Figure_B_without_seeds_source_data.csv`, in `Figure_B_twohop_enrichment/`.

**This step must precede Step 5**, which reads `Figure_B_source_data.csv`.

### Step 4: Full-PFN edge lookup on fixed protein sets

```bash
Rscript plot_figure_A_fullPFN_lookup.R
```

Requires the native nodes/edges from Step 2 and both full PFNs. For each hub group, fixes the union of the two native node sets, then looks up all qualifying edges between these nodes in both complete PFNs.

Output directory: `Figure_A_fullPFN_lookup/`. The key file for the final network is `edges_for_A_and_network.csv`; additional outputs include edge counts/audits and `Figure_A_fullPFN_lookup` figures. This step can run any time after Step 2.

### Step 5: TREM2 native-neighborhood plot and treatment node metadata

```bash
Rscript plot_TREM2_FigureB_network.R
```

Requires Step 2 native neighborhoods, **Step 3 source data**, and the treatment workbook. Creates the original two-lobe TREM2 figure and `TREM2_FigureB_PFN_network/nodes_with_treatment_effect.csv`, which is required by Step 6.

Node treatment status uses nominal `P <= 0.05` and the sign of `Raw_Beta`; it does not use FDR to determine node color and does not refit the treatment model.

### Step 6: Final horizontal TREM2 network

```bash
Rscript plot_TREM2_horizontal_46.R
# Optional alternate palette, using the same existing upstream outputs:
Rscript plot_TREM2_horizontal_46.R --pastel
```

Requires Step 4 edge classes and Step 5 node metadata. Outputs are placed in `TREM2_fullPFN_network_horizontal_46/` or `TREM2_fullPFN_network_horizontal_46_pastel/`. Each contains PDF/SVG/PNG/TIFF figures, node/edge source tables, and PDF text checks. The `46` filename refers to a 40:60 display allocation, not a 46-protein network.

## 5. Tests and reruns

```bash
Rscript test_neighborhood.R
```

Tests union-neighborhood extraction, seed parsing, restrictions, and a small CoDiNA integration fixture. The full test requires `CoDiNA` and `data.table`; fixture files are created in R's temporary directory, not in the production output folders.

`run_codina.R` refuses nonempty output directories. To rerun the whole workflow, use a fresh working copy containing the inputs, or explicitly archive the three existing CoDiNA output directories first. No script here deletes those production directories automatically. Downstream scripts can be rerun individually, but will overwrite outputs with the same names. To generate both palettes, run the final plotting script twice rather than rerunning the full pipeline.

## 6. Scope and interpretation

- The TREM2 plotting scripts reproduce a specific dataset: native neighborhoods have 14 CI proteins and 39 Post proteins, with 52 union proteins and 138 native union edges. The full-PFN display expects 162 edges: 62 shared, 48 CI+ only, and 52 Post only. Assertions and figure labels retain those values. A different dataset requires a separate analytical/figure update, not removal of the checks.
- `Shared`, `CI+ only`, and `Post only` in the final network describe full-PFN edge presence on fixed nodes. They are distinct from CoDiNA `Phi` sign-based classes and from shared edges of native extracted neighborhoods.
- Edge classes are descriptive, not differential-correlation hypothesis tests. Node treatment statistics come from a different paired analysis. Differences in ORA significance are not formal between-condition enrichment tests.
- GO database versions, marker libraries, and PFN inputs affect reproducibility. Keep the exported checksums and session information.
