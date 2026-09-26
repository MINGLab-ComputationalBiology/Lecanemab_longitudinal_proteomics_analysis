# Input data specification

No participant data are included. Supply de-identified, preprocessed study data locally.

## Longitudinal tables

Default filenames are `olink_longitudinal.csv` and `nulisa_longitudinal.csv`. Alternatively, point the corresponding configuration entry to an RDS data frame. Each row is one participant at one time point.

| Column | Type | Meaning |
| --- | --- | --- |
| `HSID` | Character or factor | De-identified participant key; identical at both visits |
| `ATherapy_Month` | Numeric | 0 for baseline, 6 for follow-up |
| `age` | Numeric | Age covariate in the analysis dataset |
| `sex` | Character or factor | Sex categories, coded consistently |
| `edu` | Numeric | Education covariate in the analysis dataset |
| `APOEstatus` | Character or factor | APOE status categories, coded consistently |
| `Olink_Batch` | Character or factor | Required for Olink only |
| Protein columns | Numeric | Preprocessed assay values; missing values allowed |

Use the same covariate definitions, coding and time-specific values as the intended study analysis. Do not supply names, contact details or direct identifiers. Additional clinical columns are unnecessary. CSV missing values may be empty or `NA`. Column names must be unique. Infinite numeric values are rejected.

## Explicit protein lists

Create `olink_protein_columns.txt` and `nulisa_protein_columns.txt`, each containing one exact protein column name per line, without a header. The list order determines the PCA input order. Select assay columns only, excluding clinical variables.

The original scripts selected Olink columns 688-6088 and NuLISA columns 554-680 from two different in-memory data objects. These positions are recorded only to help prepare matching lists from the original datasets; they are not safe defaults for a different table. The packaged scripts instead require explicit names. Preserve the original assay values and eligible cohort when preparing the files.

The source enrichment script referred to an Olink subset selected using NuLISA baseline availability. The differential scripts do not implement that clinical/subset selection. If that is the intended manuscript cohort, construct the matching input cohort before running these scripts; generic pairing alone does not reproduce it.

## Previously generated differential results

An enrichment TSV must contain `Protein`, `Raw_Beta`, `Std_Beta`, `t_value`, `P` and `FDR`, with one row per tested protein. Include nonsignificant proteins. Protein labels must be interpretable as human gene symbols after the documented cleaning; supply a validated mapping upstream if the labels are assay identifiers.
