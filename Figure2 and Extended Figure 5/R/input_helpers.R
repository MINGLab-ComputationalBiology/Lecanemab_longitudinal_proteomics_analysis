# Explicit input contracts replace session-specific objects and column positions.
read_analysis_input <- function(path) {
  if (!file.exists(path)) stop("Input file is missing; see data/README.md.")
  x <- if (grepl("\\.rds$", path, ignore.case = TRUE)) readRDS(path) else
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!is.data.frame(x) || anyDuplicated(names(x))) stop("Input must be a data frame with unique column names.")
  x
}
read_protein_columns <- function(path, data) {
  if (!file.exists(path)) stop("Protein-column list is missing; see data/README.md.")
  cols <- trimws(readLines(path, warn = FALSE))
  cols <- cols[nzchar(cols)]
  if (length(cols) < 2L || anyDuplicated(cols) || !all(cols %in% names(data)))
    stop("Provide at least two unique protein names matching input columns exactly.")
  cols
}
validate_analysis_input <- function(data, proteins, batch = FALSE) {
  required <- c("HSID", "ATherapy_Month", "age", "sex", "edu", "APOEstatus", if (batch) "Olink_Batch")
  if (!all(required %in% names(data))) stop("Missing required clinical columns; see data/README.md.")
  if (length(intersect(required, proteins))) stop("Clinical columns cannot be protein columns.")
  numeric_cols <- c("ATherapy_Month", "age", "edu", proteins)
  if (!all(vapply(data[numeric_cols], is.numeric, logical(1))))
    stop("Time, age, education and protein columns must be numeric.")
  if (any(vapply(data[numeric_cols], function(x) any(is.infinite(x)), logical(1))))
    stop("Numeric inputs must not contain infinite values.")
  invisible(TRUE)
}
