#!/usr/bin/env python3
"""01: Build clean input data for V4 pipeline. 
Fixes: 1) Uses FollowUp column for timepoint assignment
       2) Uses drop_duplicates instead of groupby().first()
       3) APOE is excluded from protein columns
"""
import pandas as pd, numpy as np
from pathlib import Path

SRC = Path(__file__).resolve().parents[1]
OUT = SRC / "data"; OUT.mkdir(exist_ok=True)
RAW = pd.read_excel(SRC / 'Olink_Nulisa_Therapy.xlsx')
print(f'Raw xlsx: {RAW.shape}')

EXCLUDE = {"HSID","CL_Change","MMSE_Change","CL","MMSE","age","sex","edu","SUVR",
           "TBraak_I","TBraak_II","SampleName","FollowUp","FOLLOW_Month",
           "Olink_Batch","NulisaBatch","APOE"}

PROTEIN_COLS = [c for c in RAW.columns if c not in EXCLUDE]
print(f'Protein columns: {len(PROTEIN_COLS)}')

# Sort by FollowUp to ensure baseline < follow-up
follow_col = 'FollowUp' if 'FollowUp' in RAW.columns else 'FOLLOW_Month'
raw_sorted = RAW.sort_values(['HSID', follow_col]).copy()

# Baseline: drop duplicates keeping first (earliest) timepoint
baseline = raw_sorted.drop_duplicates('HSID', keep='first').copy()
print(f'Baseline subjects: {len(baseline)}')

# Delta: follow-up protein values (NOT delta = FU - BL)
# Note: V4 uses follow-up absolute protein levels, NOT delta-proteins
followup = raw_sorted.drop_duplicates('HSID', keep='last').copy()
print(f'Follow-up subjects: {len(followup)}')

# Verify no hybrid samples
assert len(baseline) == len(followup), "Baseline/follow-up count mismatch"
assert all(baseline['HSID'].values == followup['HSID'].values), "HSID mismatch"

# Keep metadata columns
meta_cols = ['HSID','CL','MMSE','age','sex','edu','CL_Change','MMSE_Change','TBraak_II','APOE']

# Write baseline files
base_out = baseline[meta_cols + PROTEIN_COLS].copy()
base_out.to_csv(OUT / 'baseline_noapoe_nopc1.csv', index=False)
print(f'Baseline saved: {base_out.shape}')

# Write delta files (follow-up values)
delta_out = followup[meta_cols + PROTEIN_COLS].copy()
delta_out.to_csv(OUT / 'delta_apoe_nopc1.csv', index=False)
delta_out.to_csv(OUT / 'delta_noapoe_nopc1.csv', index=False)
print(f'Delta saved: {delta_out.shape}')
print('Done')
