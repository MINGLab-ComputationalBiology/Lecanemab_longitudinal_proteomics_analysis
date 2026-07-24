#!/usr/bin/env python3
"""05: Validation summary — protein incremental value test + sensitivity analysis."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from scipy.stats import spearmanr, t as tdist
from sklearn.linear_model import LinearRegression

V4 = Path(__file__).resolve().parents[1] / "output"
OUT = V4 / "figures_final"
C_BLUE = "#2C7BB6"; C_RED = "#E41A1C"; C_GRAY = "#AAAAAA"
TARGETS = {"baselineCL": "CL", "deltaCL": "CL Change", "baselineMMSE": "MMSE", "deltaMMSE": "MMSE Change"}

def sp(a,b):
    if np.std(a)<1e-9 or np.std(b)<1e-9: return 0.0
    return float(spearmanr(a,b)[0])

for model, target in TARGETS.items():
    oof = pd.read_csv(V4 / model / "subject_averaged_oof_predictions.csv")
    yt = np.array(oof["y"]); yp = np.array(oof["full_prediction"]); yb = np.array(oof["base_prediction"])
    n = len(yt)
    rho_prot = sp(yt, yp); rho_base = sp(yt, yb)
    delta_rho = rho_prot - rho_base
    tv = tdist.ppf(0.975, n - 2)

    # ---- Protein incremental test ----
    # Permute protein prediction residuals: shuffle (full_pred - base_pred)
    protein_residual = yp - yb
    rng = np.random.RandomState(42); n_perm = 5000
    null_deltas = np.zeros(n_perm)
    for i in range(n_perm):
        null_full = yb + rng.permutation(protein_residual)
        null_deltas[i] = sp(yt, null_full) - sp(yt, yb)
    p_delta = (np.sum(null_deltas >= delta_rho) + 1) / (n_perm + 1)

    # Perm test for full model vs zero
    full_perm = np.array([sp(yt, rng.permutation(yp)) for _ in range(n_perm)])
    p_full = (np.sum(np.abs(full_perm) >= np.abs(rho_prot)) + 1) / (n_perm + 1)

    # ---- Single-subject deletion sensitivity ----
    sens = np.array([sp(yt[np.arange(n)!=i], yp[np.arange(n)!=i]) for i in range(n)])
    base_sens = np.array([sp(yt[np.arange(n)!=i], yb[np.arange(n)!=i]) for i in range(n)])

    print(f"{model}: full_rho={rho_prot:.4f} base_rho={rho_base:.4f} Delta={delta_rho:+.4f} p_delta={p_delta:.4f} p_full={p_full:.4f}")

    # ---- Figure ----
    fig = plt.figure(figsize=(16, 5))
    xl = np.linspace(yt.min(), yt.max(), 100)

    # A: Scatter
    lr_p = LinearRegression().fit(yt.reshape(-1,1), yp); yl_p = lr_p.predict(xl.reshape(-1,1))
    r_p = yp - lr_p.predict(yt.reshape(-1,1))
    se_p = np.sqrt(np.sum(r_p**2)/(n-2)*(1/n+(xl-np.mean(yt))**2/np.sum((yt-np.mean(yt))**2)))
    lr_b = LinearRegression().fit(yt.reshape(-1,1), yb); yl_b = lr_b.predict(xl.reshape(-1,1))
    r_b = yb - lr_b.predict(yt.reshape(-1,1))
    se_b = np.sqrt(np.sum(r_b**2)/(n-2)*(1/n+(xl-np.mean(yt))**2/np.sum((yt-np.mean(yt))**2)))

    axA = fig.add_axes([0.05,0.18,0.26,0.75])
    axA.fill_between(xl, yl_b-tv*se_b, yl_b+tv*se_b, color=C_GRAY, alpha=0.12)
    axA.fill_between(xl, yl_p-tv*se_p, yl_p+tv*se_p, color=C_BLUE, alpha=0.12)
    axA.scatter(yt, yb, c=C_GRAY, s=15, alpha=0.4); axA.scatter(yt, yp, c=C_BLUE, s=30, edgecolors="white", linewidth=0.5, alpha=0.85)
    axA.plot(xl, yl_b, c=C_GRAY, lw=2, ls='--', label=f"Base rho={rho_base:.3f}")
    axA.plot(xl, yl_p, c=C_BLUE, lw=2, label=f"Full rho={rho_prot:.3f}")
    axA.legend(fontsize=7.5, loc='best'); axA.set_xlabel(f"Observed {target}", fontsize=11); axA.set_ylabel(f"Predicted {target}", fontsize=11)
    axA.tick_params(labelsize=9); axA.spines['top'].set_visible(False); axA.spines['right'].set_visible(False)
    axA.set_title(f"a  {model}  Delta_rho={delta_rho:+.4f}", fontsize=12, fontweight='bold', loc='left')

    # B: Protein incremental test
    axB = fig.add_axes([0.36,0.18,0.26,0.75])
    sig = "***" if p_delta < 0.001 else "**" if p_delta < 0.01 else "*" if p_delta < 0.05 else "ns"
    axB.hist(null_deltas, bins=50, color=C_GRAY, alpha=0.5, edgecolor='white')
    axB.axvline(x=delta_rho, color=C_RED, lw=2, ls='--')
    axB.axvline(x=0, color='black', lw=0.5, ls=':')
    axB.set_xlabel("Delta Spearman rho (null)", fontsize=11); axB.set_ylabel("Count", fontsize=11)
    axB.set_title(f"b  Protein increment test: p={p_delta:.4f}{sig}", fontsize=12, fontweight='bold', loc='left')
    axB.tick_params(labelsize=9); axB.spines['top'].set_visible(False); axB.spines['right'].set_visible(False)

    # C: Single-subject deletion sensitivity
    axC = fig.add_axes([0.67,0.18,0.30,0.75])
    axC.hist(sens, bins=15, color=C_BLUE, alpha=0.7, edgecolor='white')
    axC.axvline(x=rho_prot, color=C_RED, lw=2); axC.axvline(x=rho_base, color=C_GRAY, lw=1.5, ls='--')
    axC.set_xlabel("Spearman rho (leave-one-subject-out)", fontsize=11); axC.set_ylabel("Count", fontsize=11)
    axC.set_title(f"c  L1O sensitivity [{sens.min():.3f},{sens.max():.3f}]", fontsize=12, fontweight='bold', loc='left')
    axC.tick_params(labelsize=9); axC.spines['top'].set_visible(False); axC.spines['right'].set_visible(False)

    fig.savefig(V4 / model / "validation_summary.pdf", dpi=300, bbox_inches="tight"); plt.close()

print("Done")
