# Input data

No study data are distributed with this repository. Supply de-identified workbooks locally, using the filenames below or command-line path overrides.

| File | Required content |
| --- | --- |
| `main.xlsx` | Combined study analysis table on the first sheet, preserving the original column order |
| `olink_dep.xlsx` | Olink differential-protein results on the first sheet |
| `nulisa_dep.xlsx` | NuLISA differential-protein results on the first sheet |

## Main workbook

The full workflows select Olink proteins from columns 688-6088 and NuLISA proteins from columns 554-680. The NuLISA workflow also uses `Aβ42/40` as a display marker. Preserve these exact positions and protein labels; reordering or deleting preceding columns changes the selected assays.

Required clinical fields are `HSID`, `Btherapy`, `ATherapy_Month`, `BFOLLOW`, `Diagnosis`, `AV45_visual`, `FOLLOW_Month`, `age`, `sex`, `edu` and `APOEstatus`. Olink additionally requires `Olink_Batch`. `HSID` must be a de-identified participant key that links repeated visits. Preserve study-specific category codes, covariate definitions and visit timing: the scripts use those codes for reference-group and treatment-group selection.

Avoid direct identifiers in any supplied workbook. To preserve the required positional schema while removing unnecessary identifier columns, replace their contents with empty values rather than shifting protein columns. Empty values are not appropriate for required model or group-selection fields.

## Differential-protein workbooks

Each workbook requires `Protein`, `P`, `FDR` and `Group`. Protein names must match the main workbook. The all-protein Excel outputs of the Figure 2 differential-analysis package use this schema. The scripts select significant proteins at FDR < 0.05; they do not rerun the upstream differential analysis.

## Selected-panel inputs

By default, selected-panel scripts consume the corresponding full-analysis output workbook. An optional replay mode consumes a source workbook with `Feature_Metadata` and `Plot_Source_Points` sheets and filters both to the requested platform. See the root README for command-line examples.

The repository's `.gitignore` excludes local inputs. Do not add these workbooks to the public code archive automatically.
