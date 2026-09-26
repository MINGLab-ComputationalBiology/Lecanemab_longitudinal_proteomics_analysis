packages <- c("Cairo", "dplyr", "emmeans", "ggplot2", "gridExtra", "lme4", "openxlsx", "patchwork", "purrr", "ragg", "readxl", "scales", "stringr", "svglite", "tidyr")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
