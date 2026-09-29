#!/usr/bin/env python3
"""Generate Figure 6A/D observed-versus-predicted ΔCL panels using Spearman correlation."""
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
from sklearn.linear_model import LinearRegression

ROOT = Path(__file__).resolve().parent
V4 = ROOT / "v4_nested_dynamic_M"
OUT = ROOT / "figures_final"
OUT.mkdir(parents=True, exist_ok=True)

SPECS = {
    "baselineCL": "Figure6A_baseline_OOF.pdf",
    "deltaCL": "Figure6D_longitudinal_OOF.pdf",
}

rows = []
for model, out_name in SPECS.items():
    df = pd.read_csv(V4 / model / "subject_averaged_oof_predictions.csv")
    y = df["y"].to_numpy(float)
    pred = df["full_prediction"].to_numpy(float)
    rho = float(spearmanr(y, pred).statistic)

    lr = LinearRegression().fit(y.reshape(-1, 1), pred)
    xline = np.linspace(float(np.min(y)), float(np.max(y)), 200)
    yline = lr.predict(xline.reshape(-1, 1))

    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    ax.scatter(y, pred, s=24, alpha=0.85)
    ax.plot(xline, yline, linewidth=1.2)
    ax.set_xlabel("Observed ΔCL")
    ax.set_ylabel("Predicted ΔCL")
    ax.text(0.05, 0.94, f"ρ = {rho:.3f}", transform=ax.transAxes,
            ha="left", va="top", fontsize=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / out_name, dpi=300, bbox_inches="tight")
    plt.close(fig)

    rows.append({"model": model, "n": len(df), "spearman_rho": rho})
    print(f"{model}: n={len(df)}, Spearman rho={rho:.12f}")

pd.DataFrame(rows).to_csv(OUT / "Figure6AD_performance.csv", index=False)
