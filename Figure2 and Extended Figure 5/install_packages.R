# Install dependencies explicitly; analysis scripts never install packages.
cran <- c("dplyr", "lme4", "lmerTest", "openxlsx", "ggplot2", "ggrepel", "Cairo",
          "data.table", "readxl", "tidyr", "stringr", "forcats", "scales",
          "patchwork", "svglite", "ragg", "BiocManager")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("fgsea", "hodge2019data", "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "GO.db")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
