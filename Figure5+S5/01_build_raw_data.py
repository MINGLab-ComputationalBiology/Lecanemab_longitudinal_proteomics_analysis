#!/usr/bin/env python3
"""Build raw data: exact protein columns from existing CSV, values from raw xlsx."""
import pandas as pd, numpy as np
from pathlib import Path

SRC = Path(__file__).resolve().parents[1]
RAW = pd.read_excel(SRC / 'Olink_Nulisa_Therapy.xlsx')
print(f'Raw xlsx: {RAW.shape}')

EXCLUDE = {"HSID","CL_Change","MMSE_Change","CL","MMSE","age","sex","edu","SUVR",
           "TBraak_I","TBraak_II","SampleName","FollowUp","FOLLOW_Month","Olink_Batch","NulisaBatch"}

# Get exact protein columns from existing data
base_csv = pd.read_csv(SRC / 'data' / 'baseline_noapoe_nopc1.csv')
delta_csv = pd.read_csv(SRC / 'data' / 'delta_noapoe_nopc1.csv')
PROTEIN_COLS = [c for c in base_csv.columns if c not in EXCLUDE]
print(f'Protein columns: {len(PROTEIN_COLS)}')

# Verify all proteins exist in raw xlsx
missing = [c for c in PROTEIN_COLS if c not in RAW.columns]
if missing:
    print(f'WARNING: {len(missing)} proteins missing from raw xlsx!')
    print(f'First 10: {missing[:10]}')
else:
    print('All proteins found in raw xlsx')

# Baseline: first row per HSID
raw_sorted = RAW.sort_values(['HSID','SampleName']).copy()
baseline_raw = raw_sorted.groupby('HSID', sort=False).first().reset_index()
baseline_raw = baseline_raw[['HSID'] + PROTEIN_COLS + ['Olink_Batch']]
print(f'Baseline raw: {baseline_raw.shape}')

# Delta: second row per HSID
delta_rows = []
for hid, grp in raw_sorted.groupby('HSID', sort=False):
    if len(grp) >= 2:
        delta_rows.append(grp[['HSID'] + PROTEIN_COLS + ['Olink_Batch']].iloc[1])
delta_raw = pd.DataFrame(delta_rows)
print(f'Delta raw: {delta_raw.shape}')

# Merge with existing for targets
base_out = baseline_raw.merge(base_csv[['HSID','CL','CL_Change','MMSE','MMSE_Change','age','sex','edu']], on='HSID', how='inner')
delta_out = delta_raw.merge(delta_csv[['HSID','CL','CL_Change','MMSE','MMSE_Change','age','sex','edu']], on='HSID', how='inner')
print(f'Merged: baseline {base_out.shape}, delta {delta_out.shape}')

# Verify Olink_Batch availability
for name, df in [('baseline', base_out), ('delta', delta_out)]:
    na = df['Olink_Batch'].isna().sum()
    if na > 0:
        print(f'WARNING: {name} has {na} NaN Olink_Batch!')

# Save
for dst_name in ['v3_precorrect', 'v3_foldcorrect']:
    dst = SRC / dst_name / 'data'; dst.mkdir(parents=True, exist_ok=True)
    base_out.to_csv(dst / 'baseline_noapoe_nopc1.csv', index=False)
    delta_out.to_csv(dst / 'delta_noapoe_nopc1.csv', index=False)
    print(f'Saved to {dst}')

print('\nDone.')
