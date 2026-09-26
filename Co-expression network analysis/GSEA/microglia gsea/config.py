# Run from this script directory; all data paths are relative to the working directory.
# Original subgroup definitions, thresholds, permutation count, and seed are preserved.
"""Shared paths for 143-sample HuMicA GSEA pipeline."""
from pathlib import Path

BASE = Path(".")
OLD_BASE = Path(".")

SUB_XLSX = BASE / "data" / "Olink_Each_Subgroup_Independent_PrePost_Effects_Summary.xlsx"
INTER_DIR = BASE / "data" / "interation"
CI_XLSX = BASE / "data" / "CrossSectional_CIpos_vs_CUneg_All_Proteins.xlsx"
TX_XLSX = BASE / "data" / "0M vs 6MTreatment_MainEffect_PC1_Adjusted_All_Proteins.xlsx"

OUT_SUB = BASE / "fgsea_HuMicA"
OUT_JIAOHU = BASE / "fgsea_HuMicA_jiaohu"

MARKER_XLSX = OLD_BASE / "41467_2025_56124_MOESM4_ESM.xlsx"
GMT = OUT_SUB / "HuMicA_microglia_subtypes.gmt"

SKIP_SHEETS = {"Pairing_Audit", "APOE_Sub_0", "APOE_Sub_1"}

# Extra single-file comparisons (labels match previous HuMicA pipeline)
EXTRA_JOBS = [
    ("CI_vs_CU", CI_XLSX),
    ("Treatment_0M_vs_6M", TX_XLSX),
]

MIN_SIZE = 10
MAX_SIZE = 500
PERM = 1000
SEED = 42
LOGFC_CUT = 0.25
PADJ_CUT = 0.05

JIAOHU_JOBS = [
    ("CL_change_x_Time", INTER_DIR / "Time_CLChange0M6M_Fixed_LMM_Results.xlsx"),
    ("Tau_x_Time_0vs6M", INTER_DIR / "Tau_ShortTerm_0vs6M_Interaction_LMM_Results.xlsx"),
    ("MMSE_change_x_Time", INTER_DIR / "Time_MMSEChange0M6M_Fixed_LMM_Results.xlsx"),
]
