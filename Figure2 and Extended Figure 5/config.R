# Run all commands from the repository root. Only edit paths in this file.
project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
config <- list(
  project_root = project_root,
  olink_input = file.path(project_root, "data/olink_longitudinal.csv"),
  nulisa_input = file.path(project_root, "data/nulisa_longitudinal.csv"),
  olink_proteins = file.path(project_root, "data/olink_protein_columns.txt"),
  nulisa_proteins = file.path(project_root, "data/nulisa_protein_columns.txt"),
  output_root = file.path(project_root, "outputs"),
  enrichment_input = file.path(project_root, "outputs/olink/all_proteins.tsv"),
  run_anti_amyloid = FALSE,
  seed = 20260819L
)
