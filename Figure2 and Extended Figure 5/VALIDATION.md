# Validation report

## Completed checks

- All packaged R files parsed successfully.
- Both differential analysis scripts completed on a synthetic dataset containing 40 participants, two visits and 12 proteins. Each produced 12 results with finite standardized coefficients and FDR values in [0, 1], plus figure/workbook exports.
- Cell ORA was checked against an explicit hypergeometric calculation. Cell ORA and GSEA completed on synthetic markers/ranks.
- The GO ORA helper completed on an explicit synthetic term-to-gene database.
- Requested helper definitions were extracted from the original dependencies and checked for completeness.
- Packaged text was scanned for personal usernames, personal filesystem paths, email addresses and Chinese text. No study data, generated analysis results or local execution logs are included.

## Validation environment

R 4.5.1; dplyr 1.1.4; lme4 1.1.38; lmerTest 3.1.3; ggplot2 4.0.1; ggrepel 0.9.6; openxlsx 4.2.8.1; fgsea 1.36.0; clusterProfiler 4.18.4.

Some installed packages reported that they were built under R 4.5.2, and the local process reported a locale warning. These did not prevent the completed checks. This environment is a packaging-validation environment, not a recovered record of the original manuscript analysis.

## Not validated

- Full execution on the original study data and equality with manuscript results.
- End-to-end reference acquisition and full enrichment figures using the published reference datasets.
- Execution of the optional anti-amyloid brain-signature module.
- Cross-platform package installation or an exact dependency lockfile.

Synthetic checks demonstrate execution of the tested paths; they do not validate the study's scientific findings, cohort definition or suitability of the model assumptions.
