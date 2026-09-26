#!/usr/bin/env Rscript
# Portable GSEA workflow; see the package README.md for inputs and execution order.
# Run from this script directory. Data and output paths are relative to the working directory.
# Statistical settings, ranking rules, NES conventions, plot styles, and output names are preserved.
# Existing console messages and data labels are retained.

base_project <- "."
out_sub <- file.path(base_project, "fgsea_HuMicA")
out_jiaohu <- file.path(base_project, "fgsea_HuMicA_jiaohu")

pathway_order <- paste0("HuMicA_Mic.", 0:8)
pathway_lab <- setNames(paste0("Mic.", 0:8), pathway_order)

group_order_sub <- c(
  "CI_vs_CU", "Treatment_0M_vs_6M",
  "Tau_Sub_Low_Tau", "Tau_Sub_High_Tau",
  "MMSE_Sub_Decline", "MMSE_Sub_Stable_Improve",
  "CL_Sub_Slow_Clear", "CL_Sub_Fast_Clear"
)
group_lab_sub <- c(
  "CI_vs_CU" = "CI vs CU",
  "Treatment_0M_vs_6M" = "Tx 0M vs 6M",
  "Tau_Sub_Low_Tau" = "Low Tau",
  "Tau_Sub_High_Tau" = "High Tau",
  "MMSE_Sub_Decline" = "Decline",
  "MMSE_Sub_Stable_Improve" = "Stable/Improve",
  "CL_Sub_Slow_Clear" = "Slow Clear",
  "CL_Sub_Fast_Clear" = "Fast Clear"
)
group_col_sub <- c(
  "CI vs CU" = "#2C3E50",
  "Tx 0M vs 6M" = "#8E44AD",
  "Low Tau" = "#72B7B2",
  "High Tau" = "#F58518",
  "Decline" = "#E45756",
  "Stable/Improve" = "#54A24B",
  "Slow Clear" = "#B279A2",
  "Fast Clear" = "#FF9DA6"
)

group_order_jiaohu <- c("CL_change_x_Time", "Tau_x_Time_0vs6M", "MMSE_change_x_Time")
group_lab_jiaohu <- c(
  "CL_change_x_Time" = "CL change \u00d7 Time",
  "Tau_x_Time_0vs6M" = "Tau \u00d7 Time",
  "MMSE_change_x_Time" = "MMSE change \u00d7 Time"
)
group_col_jiaohu <- c(
  "CL change \u00d7 Time" = "#E45756",
  "Tau \u00d7 Time" = "#F58518",
  "MMSE change \u00d7 Time" = "#4C78A8"
)
