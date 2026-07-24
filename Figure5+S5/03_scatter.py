#!/usr/bin/env python3
"""V4 scatter plots: blue dots + red fitted line + red dashed 95% CI + Pearson r + Spearman rho."""
import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
import matplotlib.pyplot as plt; import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr; from sklearn.linear_model import LinearRegression
from pathlib import Path

V4 = Path(__file__).resolve().parents[1] / "output"
OUT = V4 / "figures_final"; OUT.mkdir(exist_ok=True)
C_BLUE = "#2C7BB6"; C_RED = "#E41A1C"
LABEL = {"baselineCL":"CL","deltaCL":"CL Change","baselineMMSE":"MMSE","deltaMMSE":"MMSE Change"}

for model, target in LABEL.items():
    oof = pd.read_csv(V4 / model / "subject_averaged_oof_predictions.csv")
    yt, yp = oof["y"].values, oof["full_prediction"].values
    r_val, _ = pearsonr(yt, yp); rho_val, _ = spearmanr(yt, yp)
    n = len(yt)

    lr = LinearRegression().fit(yt.reshape(-1,1), yp)
    x_line = np.linspace(yt.min(), yt.max(), 100)
    y_pred = lr.predict(x_line.reshape(-1,1))
    residuals = yp - lr.predict(yt.reshape(-1,1))
    mse = np.sum(residuals**2) / (n - 2)
    x_mean = np.mean(yt)
    se = np.sqrt(mse * (1/n + (x_line - x_mean)**2 / np.sum((yt - x_mean)**2)))
    t_val = np.float64(2.0)
    try:
        from scipy.stats import t as tdist
        t_val = tdist.ppf(0.975, n - 2)
    except: pass
    ci_low = y_pred - t_val * se; ci_high = y_pred + t_val * se

    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(yt, yp, c=C_BLUE, s=50, edgecolors="white", linewidth=0.5, alpha=0.85, zorder=2)
    ax.plot(x_line, y_pred, color=C_RED, lw=2, zorder=4)
    ax.plot(x_line, ci_low, color=C_RED, ls="--", lw=1.2, alpha=0.8, zorder=3)
    ax.plot(x_line, ci_high, color=C_RED, ls="--", lw=1.2, alpha=0.8, zorder=3)
    # Harmonized axes + identity line
    lo = min(yt.min(), yp.min()); hi = max(yt.max(), yp.max())
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.plot([lo, hi], [lo, hi], color="grey", linestyle=":", lw=1.0, alpha=0.5)
    ax.set_xlabel(f"Observed {target}", fontsize=24, fontweight='bold')
    ax.set_ylabel(f"Predicted {target}", fontsize=24, fontweight='bold')
    tx, ty = (0.74, 0.10) if r_val < 0 else (0.04, 0.94)
    ax.text(tx, ty, f"r = {r_val:.3f}\n\u03C1 = {rho_val:.3f}", transform=ax.transAxes,
            fontsize=22, fontweight='bold', verticalalignment='top',
            bbox=dict(facecolor='white', edgecolor='#CCCCCC', alpha=0.85, pad=8, boxstyle='round,pad=0.3'))
    ax.tick_params(labelsize=18, width=1.0)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(1.0); ax.spines['bottom'].set_linewidth(1.0)
    fig.tight_layout(pad=0.5)
    fig.savefig(OUT / f"{model}_scatter.pdf", dpi=300, bbox_inches="tight")
    plt.close()
    print(f"{model}: r={r_val:.3f} rho={rho_val:.3f}")

print(f"\nSaved to {OUT}")
