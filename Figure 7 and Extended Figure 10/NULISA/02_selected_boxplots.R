#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
analysis_file <- if (length(args) >= 1) args[[1]] else "outputs/NULISA/full/analysis_results.xlsx"
main_file <- if (length(args) >= 2) args[[2]] else "data/main.xlsx"
nulisa_dep_file <- if (length(args) >= 3) args[[3]] else "data/nulisa_dep.xlsx"
out_dir <- if (length(args) >= 4) args[[4]] else "outputs/NULISA/selected"
cached_source <- if (length(args) >= 5) args[[5]] else ""
if (!nzchar(cached_source) && !file.exists(analysis_file)) stop("Run 01_full_figure.R first, or provide an existing analysis workbook.")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260820)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(openxlsx)
  library(lme4)
  library(emmeans)
  library(ggplot2)
  library(patchwork)
  library(Cairo)
  library(svglite)
  library(ragg)
})

try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)
options(stringsAsFactors = FALSE, warn = 1)




group3_levels <- c("CU", "Pre", "Post")
group3_axis_labels <- c("CU" = "CU-", "Pre" = "Pre", "Post" = "6M")
class_order <- c("Rescuing", "Overcompensating", "Diverging", "Unchanged")
fdr_cutoff <- 0.05

group_colors <- c(
  "CU" = "#73B66B",
  "Pre" = "#4E79A7",
  "Post" = "#E15759"
)

traj_colors <- c(
  "Rescuing" = "#2F7FB8",
  "Overcompensating" = "#F28E2B",
  "Diverging" = "#D73027",
  "Unchanged" = "#BDBDBD"
)

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

remove_outliers_iqr_vec <- function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  if (!is.finite(iqr) || iqr == 0) return(x)
  x[x < q1 - 1.5 * iqr | x > q3 + 1.5 * iqr] <- NA_real_
  x
}

stars_from_fdr <- function(fdr, p) {
  v <- ifelse(!is.na(fdr), fdr, p)
  dplyr::case_when(
    is.na(v) ~ "ns",
    v < 0.001 ~ "***",
    v < 0.01 ~ "**",
    v < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

add_display_values <- function(points) {
  points %>%
    group_by(Feature, Group3) %>%
    mutate(
      Adjusted_Abundance_Display = remove_outliers_iqr_vec(Adjusted_Abundance),
      Display_Kept = !is.na(Adjusted_Abundance_Display)
    ) %>%
    ungroup()
}

make_valid_cols <- function(df, protein_cols) {
  mat <- as.data.frame(lapply(df[, protein_cols, drop = FALSE], as_num), check.names = FALSE)
  sds <- vapply(mat, sd, numeric(1), na.rm = TRUE)
  protein_cols[!is.na(sds) & sds > 0]
}

add_platform_pc1 <- function(df, protein_cols) {
  mat <- as.data.frame(lapply(df[, protein_cols, drop = FALSE], as_num), check.names = FALSE)
  protein_cols <- make_valid_cols(mat, names(mat))
  mat <- mat[, protein_cols, drop = FALSE]
  imputed <- as.data.frame(lapply(mat, function(x) {
    med <- median(x, na.rm = TRUE)
    if (is.na(med)) med <- 0
    x[is.na(x)] <- med
    x
  }), check.names = FALSE)
  pca <- prcomp(as.matrix(imputed), scale. = TRUE)
  df[, protein_cols] <- mat
  df$Protein_PC1 <- pca$x[, 1]
  list(data = df, protein_cols = protein_cols)
}

first_clean_baseline <- function(df) {
  out <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      is.na(Btherapy) | !Btherapy %in% c(0, 1, 2, 3, 4),
      is.na(ATherapy_Month),
      is.na(BFOLLOW) | BFOLLOW != 2,
      Diagnosis == 0,
      AV45_visual == 0
    ) %>%
    mutate(
      FOLLOW_Month_numeric = as_num(FOLLOW_Month),
      .baseline_priority = case_when(
        !is.na(FOLLOW_Month_numeric) & FOLLOW_Month_numeric == 0 ~ 1,
        is.na(FOLLOW_Month_numeric) ~ 2,
        TRUE ~ 9
      )
    ) %>%
    filter(.baseline_priority < 9)

  out %>%
    mutate(
      .sort_a = ifelse(is.na(ATherapy_Month), Inf, ATherapy_Month),
      .sort_f = ifelse(is.na(FOLLOW_Month_numeric), Inf, FOLLOW_Month_numeric)
    ) %>%
    arrange(HSID, .sort_a, .sort_f) %>%
    group_by(HSID) %>%
    slice(1) %>%
    ungroup() %>%
    select(-.sort_a, -.sort_f, -FOLLOW_Month_numeric, -.baseline_priority)
}

prepare_nulisa_group3_data <- function(raw) {
  protein_cols <- names(raw)[554:680]
  df <- raw
  df$.valid_count <- rowSums(!is.na(df[, protein_cols, drop = FALSE]))
  cu <- first_clean_baseline(df) %>%
    mutate(Group3 = "CU")
  treatment <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      !is.na(ATherapy_Month),
      ATherapy_Month %in% c(0, 6)
    ) %>%
    mutate(Group3 = ifelse(ATherapy_Month == 0, "Pre", "Post"))
  dat <- bind_rows(cu, treatment) %>%
    mutate(
      Group3 = factor(Group3, levels = group3_levels),
      HSID = factor(HSID),
      sex = factor(sex),
      APOEstatus = factor(APOEstatus)
    ) %>%
    filter(!is.na(Group3), !is.na(age), !is.na(sex), !is.na(edu), !is.na(APOEstatus))
  pc <- add_platform_pc1(dat, protein_cols)
  list(data = pc$data, protein_cols = pc$protein_cols)
}

model_terms <- function(df, group_var) {
  c(group_var, "age", "sex", "edu", "APOEstatus", "Protein_PC1")
}

fit_model <- function(df, group_var) {
  df <- droplevels(df)
  terms <- model_terms(df, group_var)
  fixed_formula <- as.formula(paste("Protein ~", paste(terms, collapse = " + ")))
  use_random <- any(table(df$HSID) > 1)
  if (use_random) {
    mixed_formula <- as.formula(paste("Protein ~", paste(terms, collapse = " + "), "+ (1|HSID)"))
    fit <- tryCatch(
      lme4::lmer(
        mixed_formula,
        data = df,
        REML = FALSE,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          check.conv.singular = "ignore",
          check.conv.grad = "ignore"
        )
      ),
      error = function(e) NULL
    )
    if (!is.null(fit)) return(list(fit = fit, model_type = "lmer", terms = paste(terms, collapse = " + ")))
  }
  fit <- tryCatch(stats::lm(fixed_formula, data = df), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  list(fit = fit, model_type = "lm", terms = paste(terms, collapse = " + "))
}

fit_adjusted_points_one <- function(feature, dat, dep_tbl) {
  keep <- c("HSID", "Group3", "age", "sex", "edu", "APOEstatus", "Protein_PC1", feature)
  if (!all(keep %in% names(dat))) return(NULL)
  df <- dat[, keep, drop = FALSE] %>%
    rename(ProteinValue = all_of(feature)) %>%
    mutate(ProteinValue = as_num(ProteinValue)) %>%
    filter(!is.na(ProteinValue), !is.na(Protein_PC1), Group3 %in% group3_levels)
  if (nrow(df) < 20 || n_distinct(df$Group3) < length(group3_levels)) return(NULL)
  df$Group3 <- factor(df$Group3, levels = group3_levels)
  names(df)[names(df) == "ProteinValue"] <- "Protein"
  fit_obj <- fit_model(df, "Group3")
  if (is.null(fit_obj)) return(NULL)
  emm <- tryCatch(as.data.frame(emmeans::emmeans(fit_obj$fit, specs = "Group3")), error = function(e) NULL)
  if (is.null(emm)) return(NULL)
  value_col <- if ("emmean" %in% names(emm)) "emmean" else "estimate"
  emm_map <- emm %>%
    select(Group3, !!value_col)
  names(emm_map) <- c("Group3", "Group_Estimate")
  resid_vec <- tryCatch(stats::residuals(fit_obj$fit), error = function(e) rep(NA_real_, nrow(df)))
  df$Adjusted_Abundance <- as.numeric(resid_vec)
  stat <- dep_tbl %>% filter(Protein == !!feature) %>% slice(1)
  df %>%
    left_join(emm_map, by = "Group3") %>%
    transmute(
      HSID,
      Group3,
      Feature = feature,
      Display = feature,
      Raw_Abundance = Protein,
      Adjusted_Abundance = Adjusted_Abundance + Group_Estimate,
      FDR = if (nrow(stat)) stat$FDR[[1]] else NA_real_,
      P = if (nrow(stat)) stat$P[[1]] else NA_real_,
      Sig_Label = stars_from_fdr(FDR, P),
      DAP_Group = if (nrow(stat)) stat$Group[[1]] else "Display marker"
    )
}

fit_extra_nulisa_markers <- function(features) {
  features <- unique(features)
  message("Fitting display-only NULISA markers: ", paste(features, collapse = ", "))
  raw <- readxl::read_excel(main_file)
  raw <- as.data.frame(raw, check.names = FALSE)
  dep_tbl <- readxl::read_excel(nulisa_dep_file) %>% as.data.frame()
  prep <- prepare_nulisa_group3_data(raw)
  available <- intersect(features, prep$protein_cols)
  missing <- setdiff(features, available)
  if (length(missing) > 0) warning("Missing NULISA marker(s): ", paste(missing, collapse = ", "))
  bind_rows(lapply(available, fit_adjusted_points_one, dat = prep$data, dep_tbl = dep_tbl)) %>%
    add_display_values()
}

classify_from_means <- function(cu, pre, post, fdr) {
  if (is.na(fdr) || fdr >= fdr_cutoff) return("Unchanged")
  pre_minus_cu <- pre - cu
  post_minus_cu <- post - cu
  if (sign(pre_minus_cu) != sign(post_minus_cu)) return("Overcompensating")
  if (abs(post_minus_cu) < abs(pre_minus_cu)) return("Rescuing")
  if (abs(post_minus_cu) > abs(pre_minus_cu)) return("Diverging")
  "Unchanged"
}

standardize_points <- function(points, platform) {
  if (!"Display" %in% names(points)) points$Display <- points$Feature
  points %>%
    mutate(
      Platform = platform,
      Group3 = factor(as.character(Group3), levels = group3_levels),
      Feature = enc2utf8(as.character(Feature)),
      Display = enc2utf8(as.character(Display))
    )
}

make_base <- function(feature, platform) {
  if (platform == "NULISA") {
    return(str_remove(feature, "_NPQ$"))
  }
  feature
}

make_meta <- function(nulisa_traj, nulisa_points, ratio_stat, extra_points) {
  nulisa_meta <- nulisa_traj %>%
    transmute(
      Platform = "NULISA",
      Feature = enc2utf8(Protein),
      Base = enc2utf8(str_remove(Protein, "_NPQ$")),
      Display_Label = enc2utf8(Protein),
      Trajectory = as.character(Trajectory),
      P,
      FDR,
      Source = "Figure 2 DEP",
      Note = "NULISA labels retain _NPQ"
    )
  ratio_means <- nulisa_points %>%
    filter(Feature == "Aβ42/40") %>%
    group_by(Group3) %>%
    summarise(Estimate = mean(Adjusted_Abundance, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Group3, values_from = Estimate)
  ratio_fdr <- ratio_stat$FDR[[1]]
  ratio_traj <- classify_from_means(ratio_means$CU[[1]], ratio_means$Pre[[1]], ratio_means$Post[[1]], ratio_fdr)
  ratio_meta <- tibble(
    Platform = "NULISA",
    Feature = "Aβ42/40",
    Base = "Aβ42/40",
    Display_Label = "Aβ42/40",
    Trajectory = ratio_traj,
    P = ratio_stat$P[[1]],
    FDR = ratio_fdr,
    Source = "Aβ42/40 ratio",
    Note = "Ratio display marker; no _NPQ suffix"
  )
  extra_meta <- if (nrow(extra_points) > 0) {
    extra_points %>%
      distinct(Feature, P, FDR, DAP_Group) %>%
      mutate(
        Platform = "NULISA",
        Base = str_remove(Feature, "_NPQ$"),
        Display_Label = Feature,
        Trajectory = ifelse(!is.na(FDR) & FDR < fdr_cutoff, NA_character_, "Unchanged"),
        Source = "Prespecified display marker",
        Note = "NULISA labels retain _NPQ"
      ) %>%
      rowwise() %>%
      mutate(
        Trajectory = ifelse(
          is.na(Trajectory),
          classify_from_means(
            mean(extra_points$Adjusted_Abundance[extra_points$Feature == Feature & extra_points$Group3 == "CU"], na.rm = TRUE),
            mean(extra_points$Adjusted_Abundance[extra_points$Feature == Feature & extra_points$Group3 == "Pre"], na.rm = TRUE),
            mean(extra_points$Adjusted_Abundance[extra_points$Feature == Feature & extra_points$Group3 == "Post"], na.rm = TRUE),
            FDR
          ),
          Trajectory
        )
      ) %>%
      ungroup() %>%
      select(Platform, Feature, Base, Display_Label, Trajectory, P, FDR, Source, Note)
  } else {
    tibble(Platform = character(), Feature = character(), Base = character(), Display_Label = character(),
           Trajectory = character(), P = numeric(), FDR = numeric(), Source = character(), Note = character())
  }
  bind_rows(nulisa_meta, ratio_meta, extra_meta) %>%
    distinct(Platform, Feature, .keep_all = TRUE) %>%
    mutate(
      Trajectory = factor(Trajectory, levels = class_order),
      Title_Color = traj_colors[as.character(Trajectory)]
    )
}

item <- function(platform, feature, section, section_order) {
  tibble(Platform = platform, Feature = feature, Section = section, Section_Order = section_order)
}

make_panel_items <- function(meta, version) {
  shared_base_order <- c("GFAP", "IL18", "CCL3", "TNF", "IL10", "ENO2", "FCN2", "TREM2", "CCL4")
  shared_items <- imap_dfr(shared_base_order, function(base, i) {
    bind_rows(
      item("Olink", base, "Shared DEP", i),
      item("NULISA", paste0(base, "_NPQ"), "Shared DEP", i)
    )
  })

  v1_reps <- bind_rows(
    item("Olink", "ICAM1", "Representative markers", 101),
    item("Olink", "CD163", "Representative markers", 102),
    item("Olink", "SELE", "Representative markers", 103),
    item("NULISA", "pTau_217_NPQ", "Representative markers", 104),
    item("NULISA", "pTau_231_NPQ", "Representative markers", 105),
    item("NULISA", "BACE1_NPQ", "Representative markers", 106),
    item("Olink", "PFKFB2", "Representative markers", 201),
    item("Olink", "FASLG", "Representative markers", 202),
    item("Olink", "HMOX1", "Representative markers", 203),
    item("NULISA", "Aβ38_NPQ", "Representative markers", 204),
    item("NULISA", "SNCA_NPQ", "Representative markers", 205),
    item("Olink", "LAIR2", "Representative markers", 301),
    item("NULISA", "Aβ40_NPQ", "Representative markers", 302),
    item("NULISA", "Aβ42/40", "Representative markers", 303)
  )

  v2_reps <- bind_rows(
    item("Olink", "TNFSF13B", "Remaining representative markers", 101),
    item("Olink", "TPK1", "Remaining representative markers", 102),
    item("Olink", "HNMT", "Remaining representative markers", 103),
    item("Olink", "MARCO", "Remaining representative markers", 104),
    item("NULISA", "CXCL10_NPQ", "Remaining representative markers", 105),
    item("NULISA", "CCL13_NPQ", "Remaining representative markers", 106),
    item("NULISA", "BACE1_NPQ", "Remaining representative markers", 107),
    item("NULISA", "NEFH_NPQ", "Remaining representative markers", 108),
    item("Olink", "TNFRSF1B", "Remaining representative markers", 201),
    item("Olink", "GCNT1", "Remaining representative markers", 202),
    item("Olink", "SLAMF8", "Remaining representative markers", 203),
    item("Olink", "CD6", "Remaining representative markers", 204),
    item("Olink", "NAGK", "Remaining representative markers", 205),
    item("Olink", "GBP1", "Remaining representative markers", 206),
    item("NULISA", "SNCA_NPQ", "Remaining representative markers", 207),
    item("NULISA", "Oligo_SNCA_NPQ", "Remaining representative markers", 208),
    item("NULISA", "CRP_NPQ", "Remaining representative markers", 209),
    item("NULISA", "pSNCA_129_NPQ", "Remaining representative markers", 210),
    item("NULISA", "PTN_NPQ", "Remaining representative markers", 211),
    item("NULISA", "CSF2_NPQ", "Remaining representative markers", 212),
    item("Olink", "FCRLB", "Remaining representative markers", 301),
    item("Olink", "CRTAM", "Remaining representative markers", 302),
    item("Olink", "KLRD1", "Remaining representative markers", 303),
    item("Olink", "NPL", "Remaining representative markers", 304),
    item("Olink", "TLR1", "Remaining representative markers", 305),
    item("Olink", "CD300LF", "Remaining representative markers", 306),
    item("NULISA", "ARSA_NPQ", "Remaining representative markers", 307),
    item("NULISA", "HBA1_NPQ", "Remaining representative markers", 308),
    item("NULISA", "GDNF_NPQ", "Remaining representative markers", 309),
    item("NULISA", "Aβ42_NPQ", "Remaining representative markers", 310),
    item("NULISA", "CHIT1_NPQ", "Remaining representative markers", 311),
    item("NULISA", "HTT_NPQ", "Remaining representative markers", 312)
  )

  raw_items <- if (version == "v1") bind_rows(shared_items, v1_reps) else v2_reps
  raw_items %>%
    filter(Platform == "NULISA") %>%
    mutate(Panel_Version = version) %>%
    left_join(meta, by = c("Platform", "Feature")) %>%
    mutate(
      Trajectory_Sort = match(as.character(Trajectory), class_order),
      FDR_Significant = !is.na(FDR) & FDR < fdr_cutoff,
      In_Figure6_Trajectory = as.character(Trajectory) %in% c("Rescuing", "Overcompensating", "Diverging"),
      Force_Display = Platform == "NULISA" & Feature == "Aβ42_NPQ",
      Missing = is.na(Display_Label) | (!Force_Display & (!FDR_Significant | !In_Figure6_Trajectory))
    ) %>%
    arrange(Section_Order, Trajectory_Sort, Platform, Feature) %>%
    mutate(Panel_Order = row_number())
}

plot_one_box <- function(points, meta_row) {
  feature <- meta_row$Feature[[1]]
  platform <- meta_row$Platform[[1]]
  title_color <- meta_row$Title_Color[[1]]
  if (is.na(title_color)) title_color <- "#333333"
  df <- points %>%
    filter(Platform == platform, Feature == feature) %>%
    mutate(
      Group3 = factor(as.character(Group3), levels = group3_levels),
      y_display = ifelse(!is.na(Adjusted_Abundance_Display), Adjusted_Abundance_Display, Adjusted_Abundance)
    ) %>%
    filter(!is.na(y_display))
  if (nrow(df) == 0) {
    return(ggplot() + theme_void() + labs(title = paste(platform, feature, "missing")))
  }
  y_range <- range(df$y_display, na.rm = TRUE)
  yr <- diff(y_range)
  if (!is.finite(yr) || yr == 0) yr <- abs(y_range[2]) * 0.1 + 1
  y_star <- y_range[2] + 0.14 * yr
  n_label <- paste0(
    "n=",
    paste(table(df$Group3)[group3_levels], collapse = "/")
  )
  sig_label <- df$Sig_Label[which(!is.na(df$Sig_Label))[1]]
  if (length(sig_label) == 0 || is.na(sig_label)) sig_label <- "ns"

  ggplot(df, aes(Group3, y_display)) +
    geom_boxplot(
      aes(fill = Group3),
      width = 0.56,
      outlier.shape = NA,
      alpha = 0.76,
      colour = "black",
      linewidth = 0.25
    ) +
    geom_jitter(
      aes(colour = Group3),
      width = 0.11,
      size = 0.40,
      alpha = 0.34,
      show.legend = FALSE
    ) +
    annotate("text", x = 2.5, y = y_star, label = sig_label, fontface = "bold", size = 2.35) +
    annotate("text", x = 2.0, y = y_range[1] - 0.10 * yr, label = n_label, size = 1.65, colour = "#4D4D4D") +
    scale_x_discrete(labels = group3_axis_labels, drop = FALSE) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_colour_manual(values = group_colors, guide = "none") +
    coord_cartesian(ylim = c(y_range[1] - 0.16 * yr, y_range[2] + 0.30 * yr), clip = "off") +
    labs(
      title = meta_row$Display_Label[[1]],
      x = NULL,
      y = ifelse(feature == "Aβ42/40", "Adjusted ratio", "Adjusted abundance")
    ) +
    theme_classic(base_size = 5.7, base_family = "Arial") +
    theme(
      legend.position = "none",
      axis.line = element_line(linewidth = 0.22, colour = "black"),
      axis.ticks = element_line(linewidth = 0.20, colour = "black"),
      axis.text.x = element_text(size = 5.0, colour = "black"),
      axis.text.y = element_text(size = 4.7, colour = "black"),
      axis.title.y = element_text(size = 5.0, colour = "black"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 6.6, colour = title_color),
      plot.margin = margin(4, 4, 6, 4)
    )
}

make_panel_plot <- function(points, items, title) {
  keep <- items %>% filter(!Missing)
  plots <- lapply(seq_len(nrow(keep)), function(i) plot_one_box(points, keep[i, ]))
  wrap_plots(plots, ncol = 4) +
    plot_annotation(
      title = title,
      theme = theme(
        plot.title = element_text(family = "Arial", face = "bold", size = 10.5, hjust = 0)
      )
    )
}

save_pub <- function(plot, stem, width_mm = 250, height_mm = 156, dpi = 600) {
  pdf_file <- file.path(out_dir, paste0(stem, ".pdf"))
  svg_file <- file.path(out_dir, paste0(stem, ".svg"))
  png_file <- file.path(out_dir, paste0(stem, ".png"))
  tiff_file <- file.path(out_dir, paste0(stem, ".tiff"))
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  Cairo::CairoPDF(pdf_file, width = w, height = h, family = "Arial")
  print(plot)
  dev.off()
  svglite::svglite(svg_file, width = w, height = h)
  print(plot)
  dev.off()
  ragg::agg_png(png_file, width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()
  ragg::agg_tiff(tiff_file, width = w, height = h, units = "in", res = dpi, background = "white", compression = "lzw")
  print(plot)
  dev.off()
}


if (nzchar(cached_source)) {
  # Optional replay from an existing selected-panel source workbook.
  plot_points <- read.xlsx(cached_source, sheet = "Plot_Source_Points") %>%
    filter(Platform == "NULISA") %>% standardize_points("NULISA")
  meta <- read.xlsx(cached_source, sheet = "Feature_Metadata") %>%
    filter(Platform == "NULISA") %>%
    mutate(Trajectory = factor(Trajectory, levels = class_order),
           Title_Color = traj_colors[as.character(Trajectory)])
} else {

nulisa_points <- read.xlsx(analysis_file, sheet = "NULISA_Boxplot_Source") %>% standardize_points("NULISA")
nulisa_traj <- read.xlsx(analysis_file, sheet = "NULISA_Trajectory_Class") %>% mutate(Protein = enc2utf8(as.character(Protein)))
ratio_stat <- read.xlsx(analysis_file, sheet = "NULISA_Abeta42_40_Stat")
extra_points <- fit_extra_nulisa_markers(c("Aβ42_NPQ")) %>% mutate(Platform = "NULISA")
plot_points <- bind_rows(nulisa_points, extra_points)
meta <- make_meta(nulisa_traj, nulisa_points, ratio_stat, extra_points)

}

v1_items <- make_panel_items(meta, "v1")
v2_items <- make_panel_items(meta, "v2")
for (version in c("v1", "v2")) {
 items <- if (version == "v1") v1_items else v2_items
 if (any(items$Missing)) warning("Unavailable or excluded markers: ", paste(items$Feature[items$Missing], collapse = ", "))
 if (!any(!items$Missing)) stop("No eligible markers for ", version)
 plot <- make_panel_plot(plot_points, items, paste("Figure 6", "NULISA", version))
 save_pub(plot, paste0("Figure6_NULISA_selected_", version), width_mm = 150,
          height_mm = max(65, ceiling(sum(!items$Missing) / 4) * 34 + 12))
}
used <- bind_rows(v1_items, v2_items) %>% filter(!Missing) %>% distinct(Platform, Feature)
write.xlsx(list(Panel_V1_Order = v1_items, Panel_V2_Order = v2_items,
 Feature_Metadata = meta, Plot_Source_Points = semi_join(plot_points, used, by = c("Platform", "Feature"))),
 file.path(out_dir, "selected_source_data.xlsx"), overwrite = TRUE)
write.csv(bind_rows(v1_items, v2_items) %>% filter(!Missing) %>% count(Panel_Version, Platform, Trajectory, name = "N"),
 file.path(out_dir, "selected_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
