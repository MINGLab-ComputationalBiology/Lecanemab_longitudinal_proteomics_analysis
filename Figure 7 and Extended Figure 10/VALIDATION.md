# Validation

## Current release cleanup

- All five R scripts passed syntax parsing.
- Only documentation and script header comments were edited; no executable R code was changed.
- The release contains English code/documentation only, apart from scientific symbols used in variable and marker names.
- Personal-path, account-name, email-address and Chinese-text scans passed.
- Local filesystem metadata, R history, the redundant Chinese README, input data and generated outputs are absent from the upload archive.

## Previously recorded checks

The pre-existing validation record reports the following checks. They were not rerun during this documentation/privacy cleanup:

- Olink selected-panel execution from an existing full-analysis workbook completed.
- Olink and NuLISA selected-panel replay from an existing source workbook completed, exporting v1/v2 PDF, SVG, PNG and TIFF files.
- Platform-specific summaries matched the corresponding original summaries, with 32 selected panels per platform across v1/v2.
- Point-data exports contained only the requested platform.
- PNG spot checks of Olink v2 and NuLISA v1 showed readable labels without clipping.

## Limits

Full model pipelines and the NuLISA selected-marker refit were not validated end to end in the prior record because required upstream differential-protein inputs were unavailable. They were not rerun in the current cleanup. These checks do not establish numerical equality to the manuscript results or byte-identical image reproduction. Dependencies are not version-locked; the prior record also noted local package build-version warnings.
