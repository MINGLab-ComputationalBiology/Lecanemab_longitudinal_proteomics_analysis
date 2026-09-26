#!/usr/bin/env Rscript
# Run from this script directory. All paths are relative to the working directory.
# Native R fgsea uses permutation P values and BH adjustment; results can differ
# from the previous GSEApy implementation, including NES and FDR estimates.

XLSX <- "./data/Olink_Each_Subgroup_Independent_PrePost_Effects_Summary.xlsx"
GMT_BP <- "./data/c5.go.bp.v2024.1.Hs.symbols.gmt"
OUT_FULL <- "./fgsea_full_GOBP"
SHEETS <- c(
  "Tau_Sub_High_Tau", "Tau_Sub_Low_Tau",
  "MMSE_Sub_Stable_Improve", "MMSE_Sub_Decline",
  "CL_Sub_Fast_Clear", "CL_Sub_Slow_Clear"
)
MIN_SIZE <- 10L
MAX_SIZE <- 500L
PERM <- 1000L
SEED <- 42L

make_rnk <- function(df) {
  if (!all(c("Protein", "t_value") %in% names(df))) {
    stop("Each sheet must contain Protein and t_value columns.")
  }
  d <- data.frame(Protein = trimws(as.character(df$Protein)),
                  t_value = suppressWarnings(as.numeric(df$t_value)))
  d <- d[!is.na(d$Protein) & !is.na(d$t_value), , drop = FALSE]
  if (any(!nzchar(d$Protein)) || any(!is.finite(d$t_value))) {
    stop("Protein identifiers must be nonempty and t statistics must be finite.")
  }
  d <- d[order(-abs(d$t_value), seq_len(nrow(d))), , drop = FALSE]
  d <- d[!duplicated(d$Protein), , drop = FALSE]
  sort(stats::setNames(d$t_value, d$Protein), decreasing = TRUE)
}

run_sheet <- function(sheet, pathways) {
  ranks <- make_rnk(openxlsx::read.xlsx(XLSX, sheet = sheet))
  if (!length(ranks)) stop("No valid ranked proteins in sheet: ", sheet)
  set.seed(SEED)
  res <- as.data.frame(fgsea::fgseaSimple(
    pathways = pathways, stats = ranks, nperm = PERM,
    minSize = MIN_SIZE, maxSize = MAX_SIZE, scoreType = "std",
    nproc = 4L, gseaParam = 1
  ))
  out <- data.frame(
    sheet = rep(sheet, nrow(res)), Term = res$pathway,
    ES = res$ES, NES = res$NES, pval = res$pval, padj = res$padj,
    matched_size = res$size,
    leading_edge = vapply(res$leadingEdge, paste, collapse = ";", character(1)),
    stringsAsFactors = FALSE
  )
  out[order(out$padj, out$pval, na.last = TRUE), , drop = FALSE]
}

safe_name <- function(x) gsub("[ /]", "_", x)
excel_name <- function(x) substr(gsub("/", "-", x, fixed = TRUE), 1L, 31L)

main <- function() {
  for (pkg in c("fgsea", "openxlsx")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required R package: ", pkg)
  }
  for (path in c(XLSX, GMT_BP)) if (!file.exists(path)) stop("Input not found: ", path)
  missing <- setdiff(SHEETS, openxlsx::getSheetNames(XLSX))
  if (length(missing)) stop("Sheets not found: ", paste(missing, collapse = ", "))
  pathways <- fgsea::gmtPathways(GMT_BP)
  dir.create(OUT_FULL, recursive = TRUE, showWarnings = FALSE)
  rows <- lapply(SHEETS, function(sheet) {
    message("Running full GO BP: ", sheet)
    res <- run_sheet(sheet, pathways)
    write.csv(res, file.path(OUT_FULL, paste0("fgsea_full_", safe_name(sheet), ".csv")), row.names = FALSE)
    res
  })
  all_res <- do.call(rbind, rows)
  write.csv(all_res, file.path(OUT_FULL, "fgsea_full_all_sheets.csv"), row.names = FALSE)
  names(rows) <- vapply(SHEETS, excel_name, character(1))
  openxlsx::write.xlsx(c(list(All_groups = all_res), rows),
                       file.path(OUT_FULL, "fgsea_full_GOBP_all.xlsx"), overwrite = TRUE)
  sig <- all_res[!is.na(all_res$pval) & all_res$pval <= 0.05, , drop = FALSE]
  sig <- sig[order(match(sig$sheet, SHEETS), sig$padj, sig$pval), , drop = FALSE]
  sig_rows <- lapply(SHEETS, function(sheet) sig[sig$sheet == sheet, , drop = FALSE])
  names(sig_rows) <- names(rows)
  counts <- data.frame(sheet = SHEETS,
                       n_pval_le_0.05 = vapply(sig_rows, nrow, integer(1)), row.names = NULL)
  counts <- counts[counts$n_pval_le_0.05 > 0, , drop = FALSE]
  openxlsx::write.xlsx(c(list(All_pval_le_0.05 = sig), sig_rows, list(counts = counts)),
                       file.path(OUT_FULL, "fgsea_full_GOBP_pval0.05.xlsx"), overwrite = TRUE)
  writeLines(c(paste0("sheets=", length(SHEETS)), paste0("rows=", nrow(all_res)),
               paste0("sig_pval_le_0.05=", nrow(sig))), file.path(OUT_FULL, "_DONE.txt"))
  message("DONE rows ", nrow(all_res), "; pval <= 0.05: ", nrow(sig))
}

if (sys.nframe() == 0L) main()
