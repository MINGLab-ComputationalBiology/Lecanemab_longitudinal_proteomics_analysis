#!/usr/bin/env Rscript
# Figure 6: NULISA analysis and figures.
# Run from the repository root. Arguments override portable defaults.
args <- commandArgs(trailingOnly = TRUE)
main_file <- if (length(args) >= 1) args[[1]] else "data/main.xlsx"
nulisa_dep_file <- if (length(args) >= 2) args[[2]] else "data/nulisa_dep.xlsx"
out_dir <- if (length(args) >= 3) args[[3]] else "outputs/NULISA/full"
for (f in c(main_file, nulisa_dep_file)) if (!file.exists(f)) stop("Missing input: ", f)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260820)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(openxlsx)
  library(lme4)
  library(emmeans)
  library(ggplot2)
  library(patchwork)
  library(gridExtra)
  library(grid)
  library(Cairo)
  library(svglite)
  library(ragg)
  library(scales)
})

try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)

options(stringsAsFactors = FALSE, warn = 1)

fig6_cores <- as.integer(Sys.getenv("FIG6_CORES", "4"))

if (is.na(fig6_cores) || fig6_cores < 1) fig6_cores <- 1

fig6_cores <- min(fig6_cores, max(1, parallel::detectCores(logical = TRUE) - 1))

fdr_cutoff <- 0.05

group3_levels <- c("CU", "Pre", "Post")

group3_axis_labels <- c("CU" = "CU-", "Pre" = "Pre", "Post" = "6M")

long_levels_12m <- c("CU", "CI", "Pre", "6M", "12M")

long_levels_18m <- c("CU", "CI", "Pre", "6M", "12M", "18M")

long_axis_labels <- c("CU" = "CU-", "CI" = "CI+", "Pre" = "Pre", "6M" = "6M", "12M" = "12M", "18M" = "18M")

class_order <- c("Rescuing", "Overcompensating", "Diverging", "Unchanged")

focus_classes <- c("Rescuing", "Overcompensating", "Diverging")

group_colors <- c(
  "CU" = "#73B66B",
  "Pre" = "#4E79A7",
  "Post" = "#E15759",
  "CI" = "#7F7F7F",
  "6M" = "#E15759",
  "12M" = "#B07AA1",
  "18M" = "#F28E2B"
)

traj_colors <- c(
  "Rescuing" = "#2F7FB8",
  "Overcompensating" = "#F28E2B",
  "Diverging" = "#D73027",
  "Unchanged" = "#CFCFCF"
)

theme_set(
  theme_classic(base_size = 6.5, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.25, colour = "black"),
      axis.ticks = element_line(linewidth = 0.25, colour = "black"),
      axis.text = element_text(colour = "black"),
      legend.title = element_text(size = 6.2),
      legend.text = element_text(size = 5.8),
      strip.background = element_blank(),
      strip.text = element_text(size = 6.2, face = "bold"),
      plot.title = element_text(size = 7.2, face = "bold", hjust = 0),
      panel.grid = element_blank()
    )
)

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

clean_label <- function(x) {
  x <- gsub("_NPQ$", "", x)
  x <- gsub("_", " ", x)
  x
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

stars_from_fdr <- function(fdr, p) {
  v <- ifelse(!is.na(fdr), fdr, p)
  case_when(
    is.na(v) ~ "ns",
    v < 0.001 ~ "***",
    v < 0.01 ~ "**",
    v < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

remove_outliers_iqr_vec <- function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  if (!is.finite(iqr) || iqr == 0) return(x)
  x[x < q1 - 1.5 * iqr | x > q3 + 1.5 * iqr] <- NA_real_
  x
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

first_clean_baseline <- function(df, require_batch = FALSE) {
  out <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      is.na(Btherapy) | !Btherapy %in% c(0, 1, 2, 3, 4),
      is.na(ATherapy_Month),
      is.na(BFOLLOW) | BFOLLOW != 2,
      Diagnosis == 0,
      AV45_visual == 0
    )
  if (require_batch) out <- out %>% filter(!is.na(Olink_Batch))
  out <- out %>%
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

first_clean_reference <- function(df, require_batch = FALSE) {
  out <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      is.na(Btherapy) | !Btherapy %in% c(0, 1, 2, 3, 4),
      is.na(ATherapy_Month),
      is.na(BFOLLOW) | BFOLLOW != 2,
      (Diagnosis == 0 & AV45_visual == 0) | (Diagnosis == 1 & AV45_visual == 1)
    )
  if (require_batch) out <- out %>% filter(!is.na(Olink_Batch))
  out <- out %>%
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
      GroupLong = ifelse(Diagnosis == 0 & AV45_visual == 0, "CU", "CI"),
      .sort_a = ifelse(is.na(ATherapy_Month), Inf, ATherapy_Month),
      .sort_f = ifelse(is.na(FOLLOW_Month_numeric), Inf, FOLLOW_Month_numeric)
    ) %>%
    arrange(HSID, .sort_a, .sort_f) %>%
    group_by(HSID) %>%
    slice(1) %>%
    ungroup() %>%
    select(-.sort_a, -.sort_f, -FOLLOW_Month_numeric, -.baseline_priority)
}

prepare_group3_data <- function(raw, platform, start_col, end_col, require_batch) {
  protein_cols <- names(raw)[start_col:end_col]
  df <- raw
  df$.valid_count <- rowSums(!is.na(df[, protein_cols, drop = FALSE]))
  cu <- first_clean_baseline(df, require_batch = require_batch) %>%
    mutate(Group3 = "CU")
  treatment <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      !is.na(ATherapy_Month),
      ATherapy_Month %in% c(0, 6)
    )
  if (require_batch) treatment <- treatment %>% filter(!is.na(Olink_Batch))
  treatment <- treatment %>%
    mutate(Group3 = ifelse(ATherapy_Month == 0, "Pre", "Post"))
  dat <- bind_rows(cu, treatment) %>%
    mutate(
      Platform = platform,
      Group3 = factor(Group3, levels = group3_levels),
      HSID = factor(HSID),
      sex = factor(sex),
      APOEstatus = factor(APOEstatus)
    )
  if (require_batch) dat$Olink_Batch <- factor(dat$Olink_Batch)
  dat <- dat %>%
    filter(!is.na(Group3), !is.na(age), !is.na(sex), !is.na(edu), !is.na(APOEstatus))
  pc <- add_platform_pc1(dat, protein_cols)
  list(
    data = pc$data,
    protein_cols = pc$protein_cols,
    sample_counts = pc$data %>%
      count(Group3, name = "N") %>%
      mutate(Platform = platform, Context = "Group3")
  )
}

prepare_long_data <- function(raw, platform, protein_cols, require_batch) {
  df <- raw
  df$.valid_count <- rowSums(!is.na(df[, protein_cols, drop = FALSE]))
  ref <- first_clean_reference(df, require_batch = require_batch)
  treatment <- df %>%
    filter(
      .valid_count > 0,
      !is.na(HSID),
      !is.na(ATherapy_Month),
      ATherapy_Month %in% c(0, 6, 12, 18)
    ) %>%
    mutate(
      GroupLong = case_when(
        ATherapy_Month == 0 ~ "Pre",
        ATherapy_Month == 6 ~ "6M",
        ATherapy_Month == 12 ~ "12M",
        ATherapy_Month == 18 ~ "18M",
        TRUE ~ NA_character_
      )
    )
  if (require_batch) treatment <- treatment %>% filter(!is.na(Olink_Batch))
  dat <- bind_rows(ref, treatment) %>%
    mutate(
      Platform = platform,
      GroupLong = factor(GroupLong, levels = long_levels_18m),
      HSID = factor(HSID),
      sex = factor(sex),
      APOEstatus = factor(APOEstatus)
    )
  if (require_batch) dat$Olink_Batch <- factor(dat$Olink_Batch)
  dat <- dat %>%
    filter(!is.na(GroupLong), !is.na(age), !is.na(sex), !is.na(edu), !is.na(APOEstatus))
  pc <- add_platform_pc1(dat, protein_cols)
  list(
    data = pc$data,
    protein_cols = pc$protein_cols,
    sample_counts = pc$data %>%
      count(GroupLong, name = "N") %>%
      mutate(Platform = platform, Context = "Longitudinal_18M")
  )
}

model_terms <- function(df, group_var, require_batch) {
  terms <- c(group_var, "age", "sex", "edu", "APOEstatus", "Protein_PC1")
  if (require_batch && "Olink_Batch" %in% names(df) && nlevels(droplevels(df$Olink_Batch)) > 1) {
    terms <- c(terms, "Olink_Batch")
  }
  terms
}

fit_model <- function(df, group_var, require_batch) {
  df <- droplevels(df)
  terms <- model_terms(df, group_var, require_batch)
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

fit_emmeans_one <- function(protein, dat, group_var, levels, require_batch) {
  keep <- c("HSID", group_var, "age", "sex", "edu", "APOEstatus", "Protein_PC1", protein)
  if (require_batch) keep <- c(keep, "Olink_Batch")
  df <- dat[, keep, drop = FALSE] %>%
    rename(Protein = all_of(protein)) %>%
    mutate(Protein = as_num(Protein)) %>%
    filter(!is.na(Protein), !is.na(Protein_PC1), .data[[group_var]] %in% levels)
  if (nrow(df) < 20 || n_distinct(df[[group_var]]) < length(levels)) return(NULL)
  df[[group_var]] <- factor(df[[group_var]], levels = levels)
  fit_obj <- fit_model(df, group_var, require_batch)
  if (is.null(fit_obj)) return(NULL)
  emm <- tryCatch(as.data.frame(emmeans::emmeans(fit_obj$fit, specs = group_var)), error = function(e) NULL)
  if (is.null(emm)) return(NULL)
  value_col <- if ("emmean" %in% names(emm)) "emmean" else "estimate"
  emm <- emm %>% select(all_of(group_var), !!value_col)
  names(emm) <- c("Group", "Estimate")
  wide <- emm %>%
    filter(Group %in% levels) %>%
    mutate(Group = as.character(Group)) %>%
    pivot_wider(names_from = Group, values_from = Estimate)
  if (!all(levels %in% names(wide))) return(NULL)
  out <- data.frame(
    Protein = protein,
    N_Total = nrow(df),
    Model = fit_obj$model_type,
    Terms = fit_obj$terms,
    stringsAsFactors = FALSE
  )
  out <- bind_cols(out, wide[, levels, drop = FALSE])
  for (lv in levels) {
    out[[paste0("N_", lv)]] <- sum(df[[group_var]] == lv, na.rm = TRUE)
  }
  out
}

fit_emmeans_many <- function(proteins, dat, group_var, levels, require_batch, label) {
  proteins <- unique(proteins)
  message("Fitting adjusted ", label, " means for ", length(proteins), " features using ", fig6_cores, " core(s)...")
  if (length(proteins) == 0) return(tibble())
  if (fig6_cores > 1) {
    res <- parallel::mclapply(
      proteins,
      fit_emmeans_one,
      dat = dat,
      group_var = group_var,
      levels = levels,
      require_batch = require_batch,
      mc.cores = fig6_cores
    )
  } else {
    res <- lapply(proteins, fit_emmeans_one, dat = dat, group_var = group_var, levels = levels, require_batch = require_batch)
  }
  bind_rows(res)
}

classify_trajectories <- function(estimates, dep_tbl, platform) {
  estimates %>%
    left_join(dep_tbl, by = "Protein") %>%
    mutate(
      Platform = platform,
      Pre_minus_CU = Pre - CU,
      Post_minus_CU = Post - CU,
      DAP = !is.na(FDR) & FDR < fdr_cutoff,
      Trajectory = case_when(
        !DAP ~ "Unchanged",
        sign(Pre_minus_CU) != sign(Post_minus_CU) ~ "Overcompensating",
        abs(Post_minus_CU) < abs(Pre_minus_CU) ~ "Rescuing",
        abs(Post_minus_CU) > abs(Pre_minus_CU) ~ "Diverging",
        TRUE ~ "Unchanged"
      ),
      Trajectory = factor(Trajectory, levels = class_order),
      Direction = case_when(
        DAP & Raw_Beta > 0 ~ "Post higher than Pre",
        DAP & Raw_Beta < 0 ~ "Post lower than Pre",
        TRUE ~ "Not significant"
      )
    )
}

fit_adjusted_points_one <- function(feature, dat, group_var, levels, require_batch, dep_tbl) {
  keep <- c("HSID", group_var, "age", "sex", "edu", "APOEstatus", "Protein_PC1", feature)
  if (require_batch) keep <- c(keep, "Olink_Batch")
  if (!all(keep %in% names(dat))) return(NULL)
  df <- dat[, keep, drop = FALSE] %>%
    rename(ProteinValue = all_of(feature)) %>%
    mutate(ProteinValue = as_num(ProteinValue)) %>%
    filter(!is.na(ProteinValue), !is.na(Protein_PC1), .data[[group_var]] %in% levels)
  if (nrow(df) < 20 || n_distinct(df[[group_var]]) < length(levels)) return(NULL)
  df[[group_var]] <- factor(df[[group_var]], levels = levels)
  names(df)[names(df) == "ProteinValue"] <- "Protein"
  fit_obj <- fit_model(df, group_var, require_batch)
  if (is.null(fit_obj)) return(NULL)
  emm <- tryCatch(as.data.frame(emmeans::emmeans(fit_obj$fit, specs = group_var)), error = function(e) NULL)
  if (is.null(emm)) return(NULL)
  value_col <- if ("emmean" %in% names(emm)) "emmean" else "estimate"
  emm_map <- emm %>%
    select(all_of(group_var), !!value_col)
  names(emm_map) <- c(group_var, "Group_Estimate")
  resid_vec <- tryCatch(stats::residuals(fit_obj$fit), error = function(e) rep(NA_real_, nrow(df)))
  df$Adjusted_Abundance <- as.numeric(resid_vec)
  df <- df %>%
    left_join(emm_map, by = group_var) %>%
    mutate(
      Adjusted_Abundance = Adjusted_Abundance + Group_Estimate,
      Feature = feature,
      Display = clean_label(feature)
    )
  stat <- dep_tbl %>% filter(Protein == !!feature) %>% slice(1)
  df$FDR <- if (nrow(stat)) stat$FDR[[1]] else NA_real_
  df$P <- if (nrow(stat)) stat$P[[1]] else NA_real_
  df$Sig_Label <- stars_from_fdr(df$FDR, df$P)
  df$DAP_Group <- if (nrow(stat)) stat$Group[[1]] else "Display marker"
  names(df)[names(df) == "Protein"] <- "Raw_Abundance"
  df %>%
    select(HSID, all_of(group_var), Feature, Display, Raw_Abundance, Adjusted_Abundance, FDR, P, Sig_Label, DAP_Group)
}

fit_adjusted_points <- function(features, dat, group_var, levels, require_batch, dep_tbl, label) {
  features <- unique(features)
  message("Fitting adjusted point distributions for ", label, " (", length(features), " features)...")
  if (fig6_cores > 1) {
    res <- parallel::mclapply(
      features,
      fit_adjusted_points_one,
      dat = dat,
      group_var = group_var,
      levels = levels,
      require_batch = require_batch,
      dep_tbl = dep_tbl,
      mc.cores = fig6_cores
    )
  } else {
    res <- lapply(features, fit_adjusted_points_one, dat = dat, group_var = group_var, levels = levels, require_batch = require_batch, dep_tbl = dep_tbl)
  }
  bind_rows(res)
}

compute_prepost_stat_one <- function(feature, dat, require_batch, adjustment_family_p = NULL) {
  keep <- c("HSID", "Group3", "age", "sex", "edu", "APOEstatus", "Protein_PC1", feature)
  if (require_batch) keep <- c(keep, "Olink_Batch")
  if (!all(keep %in% names(dat))) return(NULL)
  df <- dat[, keep, drop = FALSE] %>%
    filter(Group3 %in% c("Pre", "Post")) %>%
    rename(ProteinRaw = all_of(feature)) %>%
    mutate(
      ProteinRaw = as_num(ProteinRaw),
      Group3 = factor(as.character(Group3), levels = c("Pre", "Post"))
    ) %>%
    filter(!is.na(ProteinRaw), !is.na(Protein_PC1))
  if (nrow(df) < 15 || n_distinct(df$Group3) < 2) return(NULL)

  df_raw <- df %>% rename(Protein = ProteinRaw)
  fit_raw <- fit_model(df_raw, "Group3", require_batch)
  if (is.null(fit_raw)) return(NULL)

  df_std <- df %>%
    mutate(Protein = as.numeric(scale(ProteinRaw))) %>%
    select(-ProteinRaw)
  fit_std <- fit_model(df_std, "Group3", require_batch)
  if (is.null(fit_std)) return(NULL)

  contrast_one <- function(fit) {
    emm <- emmeans::emmeans(fit$fit, specs = "Group3")
    as.data.frame(summary(emmeans::contrast(emm, method = list(Post_minus_Pre = c(-1, 1)))))
  }
  raw_con <- tryCatch(contrast_one(fit_raw), error = function(e) NULL)
  std_con <- tryCatch(contrast_one(fit_std), error = function(e) NULL)
  if (is.null(raw_con) || is.null(std_con)) return(NULL)

  p_val <- std_con$p.value[1]
  fdr_val <- if (!is.null(adjustment_family_p)) {
    tail(p.adjust(c(adjustment_family_p, p_val), method = "fdr"), 1)
  } else {
    p_val
  }

  data.frame(
    Protein = feature,
    Raw_Beta = raw_con$estimate[1],
    Raw_SE = raw_con$SE[1],
    Std_Beta = std_con$estimate[1],
    Std_SE = std_con$SE[1],
    t_value = if ("t.ratio" %in% names(std_con)) std_con$`t.ratio`[1] else std_con$statistic[1],
    P = p_val,
    FDR = fdr_val,
    Group = case_when(
      fdr_val < fdr_cutoff & raw_con$estimate[1] > 0 ~ "Up-regulated (Positive)",
      fdr_val < fdr_cutoff & raw_con$estimate[1] < 0 ~ "Down-regulated (Negative)",
      TRUE ~ "Display marker"
    ),
    stringsAsFactors = FALSE
  )
}

move_nulisa_abeta_to_front <- function(features) {
  match_first <- function(patterns) {
    for (pattern in patterns) {
      hit <- grep(pattern, features, ignore.case = TRUE, value = TRUE)
      if (length(hit) > 0) return(hit[1])
    }
    character(0)
  }
  front <- unique(c(
    match_first(c("38.*NPQ", "NPQ.*38")),
    match_first(c("40.*NPQ", "NPQ.*40")),
    match_first(c("42.*NPQ", "NPQ.*42")),
    if ("Aβ42/40" %in% features) "Aβ42/40" else character(0)
  ))
  c(front, setdiff(features, front))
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

plot_one_box <- function(points, feature, n_pairs = NA_integer_) {
  df <- points %>% filter(Feature == !!feature, Display_Kept)
  if (nrow(df) == 0) return(nullGrob())
  meta <- points %>% filter(Feature == !!feature) %>% slice(1)
  y_range <- range(df$Adjusted_Abundance_Display, na.rm = TRUE)
  yr <- diff(y_range)
  if (!is.finite(yr) || yr == 0) yr <- abs(y_range[2]) * 0.1 + 1
  y_star <- y_range[2] + 0.18 * yr
  y_n <- y_range[2] + 0.34 * yr
  n_label <- if (!is.na(n_pairs)) paste0("N=", n_pairs) else paste0("N=", n_distinct(df$HSID[df$Group3 %in% c("Pre", "Post")]))
  ggplot(df, aes(Group3, Adjusted_Abundance_Display)) +
    geom_boxplot(aes(fill = Group3), width = 0.58, outlier.shape = NA, alpha = 0.72, colour = "black", linewidth = 0.32) +
    geom_jitter(aes(colour = Group3), width = 0.12, size = 0.58, alpha = 0.42, show.legend = FALSE) +
    annotate("text", x = 2.5, y = y_star, label = meta$Sig_Label[1], fontface = "bold", size = 3.0) +
    annotate("text", x = 2.5, y = y_n, label = n_label, size = 2.3) +
    scale_x_discrete(labels = group3_axis_labels) +
    scale_fill_manual(values = group_colors[group3_levels], guide = "none") +
    scale_colour_manual(values = group_colors[group3_levels], guide = "none") +
    coord_cartesian(ylim = c(y_range[1], y_range[2] + 0.45 * yr), clip = "off") +
    labs(title = meta$Display[1], x = NULL, y = ifelse(feature == "Aβ42/40", "Adjusted ratio", "Adjusted abundance")) +
    theme_classic(base_size = 8, base_family = "Arial") +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 7),
      axis.text.y = element_text(size = 6.7),
      axis.title.y = element_text(size = 7),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 8),
      plot.margin = margin(4, 4, 4, 4)
    )
}

draw_boxplot_pages <- function(points, features, platform, page_title) {
  features <- features[features %in% unique(points$Feature)]
  if (length(features) == 0) return(invisible(NULL))
  chunks <- split(features, ceiling(seq_along(features) / 16))
  for (i in seq_along(chunks)) {
    chunk <- chunks[[i]]
    grobs <- lapply(chunk, function(f) plot_one_box(points, f))
    if (length(grobs) < 16) grobs <- c(grobs, rep(list(nullGrob()), 16 - length(grobs)))
    gridExtra::grid.arrange(
      grobs = grobs,
      ncol = 4,
      nrow = 4,
      top = grid::textGrob(
        paste0(page_title, " | page ", i, "/", length(chunks)),
        gp = grid::gpar(fontface = "bold", fontsize = 14, fontfamily = "Arial")
      )
    )
  }
}

write_boxplot_pdf <- function(points, features, platform, filename) {
  Cairo::CairoPDF(filename, width = 11, height = 8.5, family = "Arial")
  draw_boxplot_pages(points, features, platform, paste0(platform, " all Figure 2 DEP proteins: adjusted CU-, Pre, 6M"))
  dev.off()
}

save_pub <- function(plot, stem, width_mm, height_mm, dpi = 600) {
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

row_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

make_scatter_panel <- function(traj_df, platform) {
  traj_count <- traj_df %>%
    ungroup() %>%
    count(Trajectory, name = "N") %>%
    complete(Trajectory = factor(class_order, levels = class_order), fill = list(N = 0)) %>%
    ungroup()
  total_n <- sum(traj_count$N, na.rm = TRUE)
  traj_count <- traj_count %>%
    mutate(
      Percent = if (total_n > 0) .data[["N"]] / total_n * 100 else 0,
      Label = paste0(as.character(Trajectory), " (", N, ", ", sprintf("%.1f", Percent), "%)")
    )
  legend_labels <- setNames(traj_count$Label, as.character(traj_count$Trajectory))

  ggplot(traj_df, aes(Pre_minus_CU, Post_minus_CU)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", linewidth = 0.25, colour = "grey70") +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_point(data = traj_df %>% filter(Trajectory == "Unchanged"),
               aes(colour = Trajectory), size = 0.75, alpha = 0.30) +
    geom_point(data = traj_df %>% filter(Trajectory != "Unchanged"),
               aes(colour = Trajectory), size = 1.15, alpha = 0.85) +
    scale_colour_manual(values = traj_colors, labels = legend_labels, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(
      title = paste0(platform, " model-estimated trajectories"),
      x = "Model-estimated Pre difference from CU-",
      y = "Model-estimated 6M difference from CU-",
      colour = NULL
    ) +
    theme(legend.position = c(0.66, 0.17), legend.background = element_blank())
}

make_heatmap_df <- function(traj_df) {
  traj_df %>%
    filter(DAP, Trajectory %in% focus_classes) %>%
    arrange(Trajectory, FDR, P) %>%
    group_by(Trajectory) %>%
    mutate(Row = row_number()) %>%
    ungroup() %>%
    select(Protein, Trajectory, Row, CU, Pre, Post) %>%
    pivot_longer(c(CU, Pre, Post), names_to = "Group3", values_to = "Estimate") %>%
    group_by(Protein) %>%
    mutate(Z = row_z(Estimate)) %>%
    ungroup() %>%
    mutate(Group3 = factor(Group3, levels = group3_levels))
}

make_heatmap_panel <- function(traj_df, platform) {
  heatmap_df <- make_heatmap_df(traj_df)
  trajectory_labels <- heatmap_df %>%
    distinct(Trajectory, Protein) %>%
    count(Trajectory, name = "N") %>%
    mutate(Label = paste0(as.character(Trajectory), "\nn=", .data[["N"]]))
  label_map <- setNames(trajectory_labels$Label, as.character(trajectory_labels$Trajectory))
  heatmap_df <- heatmap_df %>%
    mutate(
      Trajectory_Label = factor(
        label_map[as.character(Trajectory)],
        levels = label_map[focus_classes[focus_classes %in% names(label_map)]]
      )
    )

  ggplot(heatmap_df, aes(Group3, Row, fill = Z)) +
    geom_tile(width = 0.98, height = 0.98) +
    facet_grid(Trajectory_Label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_discrete(labels = group3_axis_labels) +
    scale_fill_gradient2(low = "#3D5A9A", mid = "white", high = "#B7303B", limits = c(-1.8, 1.8), oob = squish) +
    scale_y_reverse(expand = c(0, 0)) +
    labs(title = paste0(platform, " DAP adjusted abundance"), x = NULL, y = NULL, fill = "Row Z") +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "top",
      panel.spacing.y = unit(0.75, "mm"),
      strip.placement = "outside",
      strip.background.y = element_rect(fill = "#F3F3F3", colour = "grey75", linewidth = 0.25),
      strip.text.y.left = element_text(angle = 0, size = 5.4, face = "bold", margin = margin(r = 2))
    )
}

make_spaghetti_panel <- function(traj_df, platform) {
  spag_df <- make_heatmap_df(traj_df) %>%
    mutate(GroupIndex = as.numeric(Group3))
  spag_mean <- spag_df %>%
    group_by(Trajectory, Group3, GroupIndex) %>%
    summarise(Z = mean(Z, na.rm = TRUE), .groups = "drop")

  ggplot(spag_df, aes(GroupIndex, Z, group = Protein, colour = Trajectory)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_line(alpha = 0.22, linewidth = 0.35) +
    geom_point(alpha = 0.35, size = 0.55) +
    geom_line(data = spag_mean, aes(GroupIndex, Z, group = Trajectory), colour = "black", linewidth = 0.55, inherit.aes = FALSE) +
    geom_point(data = spag_mean, aes(GroupIndex, Z), colour = "black", size = 0.85, inherit.aes = FALSE) +
    facet_wrap(~Trajectory, nrow = 1) +
    scale_colour_manual(values = traj_colors, guide = "none") +
    scale_x_continuous(breaks = 1:3, labels = group3_axis_labels[group3_levels]) +
    labs(title = paste0(platform, " model-estimated trajectory spaghetti"), x = NULL, y = "Row Z-score") +
    theme(strip.text = element_text(size = 6.0))
}

select_marker_features <- function(platform, traj_df, box_features) {
  if (identical(platform, "Olink")) {
    preferred <- c(
      "PFKFB2", "TREM2", "FASLG", "HMOX1",
      "IL18", "TNFRSF1B", "FCRLB", "LAIR2",
      "ICAM1", "GCNT1", "SLAMF8", "CCL3",
      "CRTAM", "CCL4", "CD6", "KLRD1"
    )
  } else {
    preferred <- c(
      "Aβ40_NPQ", "Aβ42/40", "TREM2_NPQ", "Aβ38_NPQ",
      "FCN2_NPQ", "CCL3_NPQ", "IL18_NPQ", "CCL4_NPQ",
      "GFAP_NPQ", "TNF_NPQ", "ENO2_NPQ", "ARSA_NPQ",
      "SNCA_NPQ", "pTau_217_NPQ", "Oligo_SNCA_NPQ", "pTau_231_NPQ"
    )
  }
  selected <- preferred[preferred %in% box_features]
  if (length(selected) < 16) {
    fill <- traj_df %>%
      filter(DAP) %>%
      arrange(FDR, P) %>%
      pull(Protein)
    selected <- unique(c(selected, fill[fill %in% box_features]))
  }
  selected[seq_len(min(16, length(selected)))]
}

plot_adjusted_marker_boxes <- function(points, features, platform) {
  plot_df <- points %>%
    filter(Feature %in% features, Display_Kept) %>%
    mutate(Display = factor(Display, levels = clean_label(features)))
  annot <- plot_df %>%
    group_by(Feature, Display) %>%
    summarise(
      Sig_Label = first(Sig_Label),
      y = max(Adjusted_Abundance_Display, na.rm = TRUE) + 0.08 * diff(range(Adjusted_Abundance_Display, na.rm = TRUE)),
      .groups = "drop"
    )
  ggplot(plot_df, aes(Group3, Adjusted_Abundance_Display, fill = Group3)) +
    geom_boxplot(width = 0.45, outlier.shape = NA, linewidth = 0.25, alpha = 0.72, colour = "black") +
    geom_jitter(aes(colour = Group3), width = 0.12, size = 0.34, alpha = 0.55, show.legend = FALSE) +
    geom_text(data = annot, aes(x = 2.5, y = y, label = Sig_Label), inherit.aes = FALSE, size = 2.0, fontface = "bold") +
    facet_wrap(~Display, ncol = 4, scales = "free_y") +
    scale_x_discrete(labels = group3_axis_labels) +
    scale_fill_manual(values = group_colors[group3_levels], guide = "none") +
    scale_colour_manual(values = group_colors[group3_levels], guide = "none") +
    labs(title = paste0(platform, " DAP proteins: adjusted CU-, Pre, 6M"), x = NULL, y = "Adjusted abundance") +
    theme(
      strip.text = element_text(size = 5.8, face = "bold"),
      axis.text.x = element_text(size = 5.8),
      axis.text.y = element_text(size = 5.4),
      panel.spacing = unit(0.8, "mm")
    )
}

make_aligned_scores <- function(long_est, traj_df, levels_keep) {
  long_est %>%
    left_join(traj_df %>% select(Protein, Trajectory, FDR, P, DAP), by = "Protein") %>%
    filter(DAP, Trajectory %in% focus_classes) %>%
    mutate(
      CU_Reference = CU,
      Pre_Reference = Pre,
      Denominator = CU_Reference - Pre_Reference,
      Valid_Align = !is.na(Denominator) & abs(Denominator) > 1e-8
    ) %>%
    filter(Valid_Align) %>%
    pivot_longer(all_of(levels_keep), names_to = "GroupLong", values_to = "Adjusted_Estimate") %>%
    mutate(
      GroupLong = factor(GroupLong, levels = levels_keep),
      Reference_Aligned_Score = (Adjusted_Estimate - Pre_Reference) / Denominator,
      Trajectory = factor(Trajectory, levels = focus_classes)
    )
}

plot_reference_aligned <- function(aligned_scores, sample_counts, platform, levels_keep, title_suffix) {
  label_df <- sample_counts %>%
    filter(as.character(GroupLong) %in% levels_keep) %>%
    mutate(
      GroupLong = factor(as.character(GroupLong), levels = levels_keep),
      Lab = paste0(long_axis_labels[as.character(GroupLong)], "\nn=", N)
    )
  long_label_map <- setNames(label_df$Lab, label_df$GroupLong)
  long_summary <- aligned_scores %>%
    group_by(Trajectory, GroupLong) %>%
    summarise(
      Median = median(Reference_Aligned_Score, na.rm = TRUE),
      Q1 = quantile(Reference_Aligned_Score, 0.25, na.rm = TRUE),
      Q3 = quantile(Reference_Aligned_Score, 0.75, na.rm = TRUE),
      N_Proteins = n_distinct(Protein),
      .groups = "drop"
    )
  ggplot(aligned_scores, aes(GroupLong, Reference_Aligned_Score, group = Protein)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 2.5, linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_line(colour = "grey78", alpha = 0.40, linewidth = 0.30) +
    geom_point(colour = "grey70", alpha = 0.30, size = 0.35) +
    geom_errorbar(
      data = long_summary,
      aes(x = GroupLong, y = Median, ymin = Q1, ymax = Q3, group = Trajectory),
      inherit.aes = FALSE,
      width = 0.08,
      linewidth = 0.35,
      colour = "black"
    ) +
    geom_line(
      data = long_summary,
      aes(x = GroupLong, y = Median, group = Trajectory),
      inherit.aes = FALSE,
      linewidth = 0.70,
      colour = "black"
    ) +
    geom_point(data = long_summary, aes(x = GroupLong, y = Median), inherit.aes = FALSE, size = 0.95, colour = "black") +
    facet_wrap(~Trajectory, nrow = 1) +
    scale_x_discrete(labels = long_label_map) +
    coord_cartesian(ylim = c(-2, 3)) +
    labs(
      title = paste0(platform, " reference-aligned dynamic trajectories ", title_suffix),
      x = NULL,
      y = "Reference-aligned score"
    ) +
    theme(
      strip.text = element_text(size = 6.5, face = "bold"),
      axis.text.x = element_text(size = 5.4),
      panel.spacing = unit(4, "mm")
    )
}

message("Reading updated workbook and DEP lists...")

raw_data <- readxl::read_excel(main_file, .name_repair = "minimal")

nulisa_dep <- readxl::read_excel(nulisa_dep_file, .name_repair = "minimal")

message("Preparing Group3 model data...")

nulisa <- prepare_group3_data(raw_data, "NULISA", 554, 680, require_batch = FALSE)

nulisa_dap_features <- nulisa_dep %>%
  filter(FDR < fdr_cutoff) %>%
  arrange(FDR, P) %>%
  pull(Protein) %>%
  intersect(nulisa$protein_cols)

nulisa_all_features <- nulisa_dep %>%
  arrange(FDR, P) %>%
  pull(Protein) %>%
  unique() %>%
  intersect(nulisa$protein_cols)

ratio_feature <- "Aβ42/40"

ratio_stat <- NULL

if (ratio_feature %in% names(nulisa$data)) {
  message("Fitting NULISA Aβ42/40 display statistic...")
  ratio_stat <- compute_prepost_stat_one(
    ratio_feature,
    nulisa$data,
    require_batch = FALSE,
    adjustment_family_p = nulisa_dep$P
  )
}

nulisa_dep_for_points <- if (!is.null(ratio_stat)) bind_rows(nulisa_dep, ratio_stat) else nulisa_dep

nulisa_box_features <- unique(c(nulisa_dap_features, if (ratio_feature %in% names(nulisa$data)) ratio_feature else character(0)))

nulisa_box_features <- move_nulisa_abeta_to_front(nulisa_box_features)

nulisa_points <- fit_adjusted_points(
  nulisa_box_features,
  nulisa$data,
  "Group3",
  group3_levels,
  require_batch = FALSE,
  dep_tbl = nulisa_dep_for_points,
  label = "NULISA all DEP plus Aβ42/40"
) %>%
  mutate(Group3 = factor(Group3, levels = group3_levels)) %>%
  add_display_values()

message("Writing all-DEP boxplot PDFs...")

nulisa_box_pdf <- file.path(out_dir, "Figure6S_NULISA_all_DEP_plus_Abeta42_40_adjusted_boxplots_CU_Pre_6M.pdf")

write_boxplot_pdf(nulisa_points, nulisa_box_features, "NULISA", nulisa_box_pdf)

message("Fitting Group3 adjusted means for full trajectory backgrounds...")

nulisa_est <- fit_emmeans_many(nulisa_all_features, nulisa$data, "Group3", group3_levels, FALSE, "NULISA full Group3")

nulisa_traj <- classify_trajectories(nulisa_est, nulisa_dep, "NULISA")

nulisa_marker_features <- select_marker_features("NULISA", nulisa_traj, unique(nulisa_points$Feature))

p_nulisa_scatter <- make_scatter_panel(nulisa_traj, "NULISA")

p_nulisa_heatmap <- make_heatmap_panel(nulisa_traj, "NULISA")

p_nulisa_spaghetti <- make_spaghetti_panel(nulisa_traj, "NULISA")

p_nulisa_marker_boxes <- plot_adjusted_marker_boxes(nulisa_points, nulisa_marker_features, "NULISA")

save_pub(p_nulisa_scatter, "Figure6S_A_NULISA_model_estimated_scatter", 72, 58)

save_pub(p_nulisa_heatmap, "Figure6S_B_NULISA_adjusted_heatmap", 52, 58)

save_pub(p_nulisa_spaghetti, "Figure6S_C_NULISA_spaghetti", 110, 58)

save_pub(p_nulisa_marker_boxes, "Figure6S_D_NULISA_adjusted_marker_boxes", 125, 95)

message("Preparing 12M and 18M reference-aligned longitudinal data...")

nulisa_long <- prepare_long_data(raw_data, "NULISA", names(raw_data)[554:680], require_batch = FALSE)

nulisa_long_features <- nulisa_traj %>%
  filter(DAP, Trajectory %in% focus_classes) %>%
  pull(Protein) %>%
  intersect(nulisa_long$protein_cols)

nulisa_long_est_12m <- fit_emmeans_many(
  nulisa_long_features,
  nulisa_long$data,
  "GroupLong",
  long_levels_12m,
  FALSE,
  "NULISA 12M longitudinal"
)

nulisa_long_est_18m <- fit_emmeans_many(
  nulisa_long_features,
  nulisa_long$data,
  "GroupLong",
  long_levels_18m,
  FALSE,
  "NULISA 18M longitudinal"
)

nulisa_long_scores_12m <- make_aligned_scores(nulisa_long_est_12m, nulisa_traj, long_levels_12m)

nulisa_long_scores_18m <- make_aligned_scores(nulisa_long_est_18m, nulisa_traj, long_levels_18m)

message("Building 12M manuscript longitudinal panels...")

p_nulisa_12m <- plot_reference_aligned(nulisa_long_scores_12m, nulisa_long$sample_counts, "NULISA", long_levels_12m, "through 12 months")

figure6s_nulisa_main <- (p_nulisa_scatter + p_nulisa_heatmap + p_nulisa_spaghetti + plot_layout(widths = c(1.05, 0.95, 1.55))) /
  p_nulisa_marker_boxes /
  p_nulisa_12m +
  plot_layout(heights = c(1.0, 1.82, 1.08)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 8))

save_pub(p_nulisa_12m, "Figure6S_F_NULISA_reference_aligned_longitudinal_to12M", 183, 68)

save_pub(figure6s_nulisa_main, "Figure6S_NULISA_main_to12M_combined", 245, 300)

message("Building 18M rebuttal longitudinal panels...")

p_nulisa_18m <- plot_reference_aligned(nulisa_long_scores_18m, nulisa_long$sample_counts, "NULISA", long_levels_18m, "through 18 months")

save_pub(p_nulisa_18m, "Figure6_Rebuttal_NULISA_reference_aligned_longitudinal_to18M", 183, 68)

message("Writing source-data workbook...")

# Platform-specific source data; keep generated subject-level data local.
summary_counts <- data.frame(
 Platform = "NULISA", Trajectory_Background_Features = length(nulisa_all_features),
 Figure2_DEP_FDR_lt_0_05 = length(nulisa_dap_features), Boxplot_Features = n_distinct(nulisa_points$Feature),
 Rescuing = sum(nulisa_traj$Trajectory == "Rescuing", na.rm = TRUE),
 Overcompensating = sum(nulisa_traj$Trajectory == "Overcompensating", na.rm = TRUE),
 Diverging = sum(nulisa_traj$Trajectory == "Diverging", na.rm = TRUE),
 Unchanged = sum(nulisa_traj$Trajectory == "Unchanged", na.rm = TRUE),
 Longitudinal_12M_Features = n_distinct(nulisa_long_scores_12m$Protein),
 Longitudinal_18M_Features = n_distinct(nulisa_long_scores_18m$Protein))
sheets <- list(Summary_Counts = summary_counts)
sheets[["NULISA_Boxplot_Source"]] <- nulisa_points
sheets[["NULISA_Trajectory_Class"]] <- nulisa_traj
sheets[["NULISA_12M_Longitudinal"]] <- nulisa_long_scores_12m
sheets[["NULISA_18M_Longitudinal"]] <- nulisa_long_scores_18m
sheets[["Sample_Counts"]] <- bind_rows(nulisa$sample_counts, nulisa_long$sample_counts %>% rename(Group3 = GroupLong))
if (!is.null(ratio_stat)) sheets[["NULISA_Abeta42_40_Stat"]] <- ratio_stat
write.xlsx(sheets, file.path(out_dir, "analysis_results.xlsx"), overwrite = TRUE)
write.csv(summary_counts, file.path(out_dir, "summary_counts.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
