#!/usr/bin/env python3
"""Generate Extended Figure 10C validation analyses.

The script compares covariate-only and full-model OOF Spearman correlations,
performs 5,000 permutations of the full OOF prediction vector and recalculates
performance after removing one participant at a time.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
V4 = ROOT / "v4_nested_dynamic_M"
SRC = ROOT / "source_data"
OUT = ROOT / "figures_final"
SRC.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

N_PERM = 5000
SEED = 42

def rho(a, b):
    return float(spearmanr(np.asarray(a, float), np.asarray(b, float)).statistic)


oof = pd.read_csv(V4 / "baselineCL" / "subject_averaged_oof_predictions.csv")
y = oof["y"].to_numpy(float)
base = oof["base_prediction"].to_numpy(float)
full = oof["full_prediction"].to_numpy(float)
n = len(oof)

rho_base = rho(y, base)
rho_full = rho(y, full)
increment = rho_full - rho_base

rng = np.random.RandomState(SEED)
null = np.asarray([rho(y, rng.permutation(full)) for _ in range(N_PERM)], dtype=float)
# Empirical one-sided permutation P value.
p_perm = (int(np.sum(null >= rho_full)) + 1) / (N_PERM + 1)

loo = np.asarray([
    rho(np.delete(y, i), np.delete(full, i))
    for i in range(n)
], dtype=float)

pd.DataFrame({
    "Participant_id": oof["HSID"],
    "observed_delta_CL": y,
    "covariate_only_OOF_prediction": base,
    "full_model_OOF_prediction": full,
}).to_csv(SRC / "ExtendedFigure10C_left_OOF.csv", index=False)

pd.DataFrame({
    "Permutation": np.arange(1, N_PERM + 1),
    "null_full_model_spearman": null,
}).to_csv(SRC / "ExtendedFigure10C_center_permutation.csv", index=False)

pd.DataFrame({
    "Participant_id_removed": oof["HSID"],
    "full_model_spearman": loo,
    "covariate_only_spearman": [rho(np.delete(y, i), np.delete(base, i)) for i in range(n)],
}).to_csv(SRC / "ExtendedFigure10C_right_leaveoneout.csv", index=False)

pd.DataFrame({
    "Metric": [
        "n_participants",
        "covariate_only_spearman",
        "full_model_spearman",
        "incremental_spearman",
        "full_model_permutation_p_value",
    ],
    "value": [n, rho_base, rho_full, increment, p_perm],
}).to_csv(SRC / "ExtendedFigure10C_summary.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
ax = axes[0]
ax.scatter(y, base, s=20, alpha=0.7, label=f"Covariates only ρ={rho_base:.3f}")
ax.scatter(y, full, s=20, alpha=0.7, label=f"Full model ρ={rho_full:.3f}")
ax.set_xlabel("Observed ΔCL")
ax.set_ylabel("OOF predicted ΔCL")
ax.legend(frameon=False, fontsize=8)

ax = axes[1]
ax.hist(null, bins=50, alpha=0.7)
ax.axvline(rho_full, linestyle="--", linewidth=1.5)
ax.set_xlabel("Spearman ρ under permutation")
ax.set_ylabel("Count")
ax.set_title(f"P = {p_perm:.4f}")

ax = axes[2]
ax.hist(loo, bins=15, alpha=0.7)
ax.axvline(rho_full, linewidth=1.5)
ax.set_xlabel("Leave-one-participant-out Spearman ρ")
ax.set_ylabel("Count")
ax.set_title(f"{loo.min():.3f}–{loo.max():.3f}")

for ax in axes:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "ExtendedFigure10C_validation.pdf", dpi=300, bbox_inches="tight")
plt.close(fig)

print(f"n={n}")
print(f"covariate-only rho={rho_base:.15f}")
print(f"full-model rho={rho_full:.15f}")
print(f"increment={increment:.15f}")
print(f"permutation P={p_perm:.15f}")
print(f"LOO range={loo.min():.15f} to {loo.max():.15f}")
