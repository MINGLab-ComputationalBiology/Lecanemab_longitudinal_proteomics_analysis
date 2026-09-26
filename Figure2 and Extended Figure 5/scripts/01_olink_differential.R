# Olink: paired baseline-to-month-6 differential protein analysis.
# Run from the repository root with Rscript scripts/01_olink_differential.R
source("config.R")
source("R/input_helpers.R")
local({
set.seed(config$seed)
out_dir <- file.path(config$output_root, "olink")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
old_wd <- setwd(out_dir)
on.exit(setwd(old_wd), add = TRUE)
# ==============================================================================
# Treatment Effect Analysis (Nature-Style, Pre-vs-Post 0M/6M Dual-Track with PC1 & Batch)
# ==============================================================================

library(dplyr)
library(lme4)
library(lmerTest)
library(openxlsx)
library(ggplot2)
library(grid)
library(ggrepel)
library(Cairo)

# 1. Load data and retain strictly paired observations.
data <- read_analysis_input(config$olink_input)
protein_cols_all <- read_protein_columns(config$olink_proteins, data)
validate_analysis_input(data, protein_cols_all, batch = TRUE)

data <- data %>% 
  filter(!is.na(ATherapy_Month), !is.na(HSID), !is.na(Olink_Batch))

data <- data %>% 
  filter(ATherapy_Month %in% c(0, 6))


valid_protein_counts_per_row <- rowSums(!is.na(data[, protein_cols_all, drop = FALSE]))

data <- data[valid_protein_counts_per_row > 0, ]

duplicate_hsid_time <- data %>%
  count(HSID, ATherapy_Month, name = "n_rows") %>%
  filter(n_rows > 1)

if(nrow(duplicate_hsid_time) > 0){
  # Participant identifiers are not printed.
  stop("Duplicate participant-time records detected; check input data.")
}

paired_hsid <- data %>%
  group_by(HSID) %>%
  summarise(
    Has_0M = any(ATherapy_Month == 0),
    Has_6M = any(ATherapy_Month == 6),
    .groups = "drop"
  ) %>%
  filter(Has_0M & Has_6M) %>%
  select(HSID)

data <- data %>%
  semi_join(paired_hsid, by = "HSID") %>%
  arrange(HSID, ATherapy_Month)

if(nrow(data) != 2L * n_distinct(data$HSID)){
  stop("Each participant must have exactly one baseline and one month-6 record.")
}


data$sex         <- as.factor(data$sex)
data$APOEstatus  <- as.factor(data$APOEstatus)
data$HSID        <- as.factor(data$HSID)
data$Olink_Batch <- as.factor(data$Olink_Batch)

data$ATherapy_Month_Factor <- factor(data$ATherapy_Month, levels = c("0", "6"))

# 2. Remove zero-variance proteins and calculate protein PC1.

protein_matrix_raw <- as.matrix(data[, protein_cols_all])
protein_matrix_num <- apply(protein_matrix_raw, 2, function(x) as.numeric(as.character(x)))

column_sds <- apply(protein_matrix_num, 2, function(x) sd(x, na.rm = TRUE))
valid_columns <- !is.na(column_sds) & column_sds > 0
protein_matrix_filtered <- protein_matrix_num[, valid_columns, drop = FALSE]
protein_cols <- colnames(protein_matrix_filtered)

if (ncol(protein_matrix_filtered) < 2L) stop("At least two nonconstant proteins are required for PCA.")
protein_z <- scale(protein_matrix_filtered)
data$Mean_Standardized_Level <- rowMeans(protein_z, na.rm = TRUE)

protein_matrix_imputed <- apply(protein_matrix_filtered, 2, function(x) {
  x[is.na(x)] <- median(x, na.rm = TRUE)
  return(x)
})
pca_result <- prcomp(protein_matrix_imputed, scale. = TRUE)
data$Protein_PC1 <- pca_result$x[, "PC1"]

# 3. Model and plot longitudinal PC1.

fit_pc1 <- tryCatch({
  lmer(Protein_PC1 ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + Olink_Batch + (1|HSID), data = data)
}, error = function(e) {
  warning("Batch-adjusted model failed; retrying without batch: ", conditionMessage(e))
  lmer(Protein_PC1 ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + (1|HSID), data = data)
})
summary_pc1 <- summary(fit_pc1)

pc1_stats <- data %>%
  group_by(ATherapy_Month_Factor) %>%
  summarise(
    Mean = mean(Protein_PC1, na.rm = TRUE),
    SD = sd(Protein_PC1, na.rm = TRUE),
    SEM = sd(Protein_PC1, na.rm = TRUE) / sqrt(n()),
    Median = median(Protein_PC1, na.rm = TRUE),
    Count = n(),
    .groups = 'drop'
  )

lmm_coefs <- as.data.frame(summary_pc1$coefficients)
lmm_coefs$Term <- rownames(lmm_coefs)
lmm_coefs <- lmm_coefs %>% select(Term, everything())

wb_pc1 <- createWorkbook()
addWorksheet(wb_pc1, "Descriptive_Stats")
writeData(wb_pc1, "Descriptive_Stats", pc1_stats)
addWorksheet(wb_pc1, "LMM_Regression_Results")
writeData(wb_pc1, "LMM_Regression_Results", lmm_coefs)
saveWorkbook(wb_pc1, "0M vs 6M_PrePost_PC1_Statistical_Results.xlsx", overwrite = TRUE)

nature_palette <- c("0" = "#E64B35", "6" = "#4DBBD5")

p_pc1_nature <- ggplot(data, aes(x = ATherapy_Month_Factor, y = Protein_PC1)) +
  geom_line(aes(group = HSID), color = "grey70", linewidth = 0.5, alpha = 0.4) +
  geom_boxplot(aes(fill = ATherapy_Month_Factor), width = 0.3, outlier.shape = NA, alpha = 0.5, color = "#222222", linewidth = 0.6) +
  geom_jitter(aes(color = ATherapy_Month_Factor), shape = 16, width = 0.08, size = 2, alpha = 0.75) +
  scale_fill_manual(values = nature_palette) + 
  scale_color_manual(values = nature_palette) + 
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.line = element_line(linewidth = 0.6, color = "black"), 
    axis.ticks = element_line(linewidth = 0.6, color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(
    x = "Treatment Duration (Months)", 
    y = "Protein PC1", 
    title = "Pre- vs Post-Treatment Protein PC1"
  )

ggsave("0M vs 6M_PC1_Trend_Nature.pdf", p_pc1_nature, width = 5, height = 5.5, device = Cairo::CairoPDF)

# 4. Fit raw and standardized protein mixed models.

results_list <- list()
target_term <- "ATherapy_Month_Factor6" 

for(protein in protein_cols){
  
  df_model <- data %>%
    select(HSID, ATherapy_Month_Factor, age, sex, edu, APOEstatus, Protein_PC1, Olink_Batch, all_of(protein)) %>%
    rename(Protein = all_of(protein)) %>%
    filter(if_all(everything(), ~ !is.na(.x))) %>%
    group_by(HSID) %>%
    filter(
      n() == 2L,
      n_distinct(ATherapy_Month_Factor) == 2L,
      all(c("0", "6") %in% as.character(ATherapy_Month_Factor))
    ) %>%
    ungroup() %>%
    arrange(HSID, ATherapy_Month_Factor)
  
  if(nrow(df_model) < 15) next
  if (!is.finite(sd(df_model$Protein)) || sd(df_model$Protein) == 0) next 
  
  # Standardize within the complete, protein-specific paired sample.
  df_model$Protein_scaled <- as.numeric(scale(df_model$Protein))
  
  fit_raw <- tryCatch({
    lmer(Protein ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + Protein_PC1 + Olink_Batch + (1|HSID), data = df_model, REML = FALSE)
  }, error = function(e) {
  warning("Batch-adjusted model failed; retrying without batch: ", conditionMessage(e))
    tryCatch({
      lmer(Protein ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + Protein_PC1 + (1|HSID), data = df_model, REML = FALSE)
    }, error = function(e2) NULL)
  })
  
  fit_std <- tryCatch({
    lmer(Protein_scaled ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + Protein_PC1 + Olink_Batch + (1|HSID), data = df_model, REML = FALSE)
  }, error = function(e) {
  warning("Batch-adjusted model failed; retrying without batch: ", conditionMessage(e))
    tryCatch({
      lmer(Protein_scaled ~ ATherapy_Month_Factor + age + sex + edu + APOEstatus + Protein_PC1 + (1|HSID), data = df_model, REML = FALSE)
    }, error = function(e2) NULL)
  })
  
  if(is.null(fit_raw) | is.null(fit_std)) next
  
  coef_raw <- summary(fit_raw)$coefficients
  coef_std <- summary(fit_std)$coefficients
  
  if(target_term %in% rownames(coef_raw) & target_term %in% rownames(coef_std)){
    results_list[[protein]] <- data.frame(
      Protein = protein,
      Raw_Beta = coef_raw[target_term, "Estimate"],
      Raw_SE   = coef_raw[target_term, "Std. Error"],
      Std_Beta = coef_std[target_term, "Estimate"], 
      Std_SE   = coef_std[target_term, "Std. Error"],
      t_value  = coef_std[target_term, "t value"], 
      P        = coef_std[target_term, "Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }
}

if (!length(results_list)) stop("No protein models produced usable results.")
results_df <- bind_rows(results_list) %>% filter(!is.na(P))
results_df$FDR <- p.adjust(results_df$P, method = "fdr")

# 5. Plot effect sizes and their distribution.

volcano_df <- results_df %>%
  mutate(
    Group = case_when(
      FDR < 0.05 & Std_Beta > 0 ~ "Up-regulated (Positive)",
      FDR < 0.05 & Std_Beta < 0 ~ "Down-regulated (Negative)",
      TRUE ~ "Not Significant"
    )
  )

top10_proteins <- volcano_df %>%
  filter(Group != "Not Significant") %>%
  arrange(FDR) %>%
  head(10)

if(nrow(top10_proteins) == 0){ top10_proteins <- volcano_df %>% arrange(P) %>% head(10) }

p_volcano_std <- ggplot(volcano_df, aes(x = Std_Beta, y = -log10(FDR))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_point(aes(fill = Group), shape = 21, size = 2.5, color = "white", stroke = 0.2, alpha = 0.65) +
  scale_fill_manual(values = c("Up-regulated (Positive)" = "#E64B35", "Down-regulated (Negative)" = "#4DBBD5", "Not Significant" = "#CCCCCC")) +
  geom_text_repel(data = top10_proteins, aes(label = Protein), size = 3.5, fontface = "bold",
                  box.padding = unit(0.4, "lines"), point.padding = unit(0.3, "lines"),
                  segment.color = "black", segment.size = 0.4, max.overlaps = Inf) +
  theme_classic(base_size = 14) +
  theme(
    legend.title = element_blank(), legend.position = "top",
    axis.line = element_line(linewidth = 0.6, color = "black"), axis.ticks = element_line(linewidth = 0.6, color = "black"),
    axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(x = "Standardized Effect Size (Standardized Beta)", y = "-log10 (False Discovery Rate)",
       title = "Proteomic Shifts (0M vs 6M, Standardized)")

ggsave("0M vs 6MTreatment_MainEffect_PC1_Adjusted_Volcano_Standardized.pdf", 
       p_volcano_std, width = 7.5, height = 6.5, device = Cairo::CairoPDF)

p_volcano_raw <- ggplot(volcano_df, aes(x = Raw_Beta, y = -log10(FDR))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
  geom_point(aes(fill = Group), shape = 21, size = 2.5, color = "white", stroke = 0.2, alpha = 0.65) +
  scale_fill_manual(values = c("Up-regulated (Positive)" = "#E64B35", "Down-regulated (Negative)" = "#4DBBD5", "Not Significant" = "#CCCCCC")) +
  geom_text_repel(data = top10_proteins, aes(label = Protein), size = 3.5, fontface = "bold",
                  box.padding = unit(0.4, "lines"), point.padding = unit(0.3, "lines"),
                  segment.color = "black", segment.size = 0.4, max.overlaps = Inf) +
  theme_classic(base_size = 14) +
  theme(
    legend.title = element_blank(), legend.position = "top",
    axis.line = element_line(linewidth = 0.6, color = "black"), axis.ticks = element_line(linewidth = 0.6, color = "black"),
    axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(x = "Raw Effect Size (Raw Beta)", y = "-log10 (False Discovery Rate)",
       title = "Proteomic Shifts (0M vs 6M, Raw Scale)")

ggsave("0M vs 6MTreatment_MainEffect_PC1_Adjusted_Volcano_Raw.pdf", 
       p_volcano_raw, width = 7.5, height = 6.5, device = Cairo::CairoPDF)

std_beta_range <- range(volcano_df$Std_Beta, na.rm = TRUE)
std_beta_binwidth <- diff(std_beta_range) / 40
if(!is.finite(std_beta_binwidth) || std_beta_binwidth <= 0){
  std_beta_binwidth <- 0.05
}

sig_hist_df <- volcano_df %>%
  filter(Group %in% c("Up-regulated (Positive)", "Down-regulated (Negative)"))

n_up_hist <- sum(volcano_df$Group == "Up-regulated (Positive)", na.rm = TRUE)
n_down_hist <- sum(volcano_df$Group == "Down-regulated (Negative)", na.rm = TRUE)

p_std_beta_histogram <- ggplot() +
  geom_histogram(
    data = volcano_df,
    aes(x = Std_Beta),
    binwidth = std_beta_binwidth,
    boundary = 0,
    fill = "#CFCFCF",
    color = "white",
    linewidth = 0.25,
    alpha = 0.90
  ) +
  geom_histogram(
    data = sig_hist_df,
    aes(x = Std_Beta, fill = Group),
    binwidth = std_beta_binwidth,
    boundary = 0,
    position = "identity",
    color = "white",
    linewidth = 0.25,
    alpha = 0.95
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Up-regulated (Positive)" = "#E64B35",
      "Down-regulated (Negative)" = "#4DBBD5"
    ),
    breaks = c("Up-regulated (Positive)", "Down-regulated (Negative)"),
    labels = c("Up-regulated", "Down-regulated"),
    drop = FALSE
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "top",
    axis.line = element_line(linewidth = 0.6, color = "black"),
    axis.ticks = element_line(linewidth = 0.6, color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11)
  ) +
  labs(
    x = "Standardized Treatment Effect (Std. Beta)",
    y = "Number of Proteins",
    title = "Distribution of Treatment-Associated Protein Effects",
    subtitle = paste0(
      "All proteins shown in grey; FDR < 0.05: ",
      n_up_hist, " up-regulated and ", n_down_hist, " down-regulated"
    )
  )

ggsave(
  "Olink_0M_vs_6M_Treatment_MainEffect_PC1_Batch_Adjusted_StdBeta_Histogram.pdf",
  p_std_beta_histogram,
  width = 7.5,
  height = 6.0,
  device = Cairo::CairoPDF
)

# 6. Export differential protein results.
# Export all tested proteins; enrichment uses this complete background.
final_output_df <- volcano_df %>% 
  select(Protein, Raw_Beta, Raw_SE, Std_Beta, Std_SE, t_value, P, FDR, Group) %>%
  arrange(FDR)

write.xlsx(final_output_df, "0M vs 6MTreatment_MainEffect_PC1_Adjusted_All_Proteins.xlsx", overwrite = TRUE)

cat("\n======================================================\n")
cat("======================================================\n")

write.table(final_output_df, "all_proteins.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
message("Analysis completed.")

})
