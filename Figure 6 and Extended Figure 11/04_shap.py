#!/usr/bin/env python3
"""Generate Figure 6B/C/E/F SHAP and coefficient panels."""
from __future__ import annotations

import importlib.util
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap

ROOT = Path(__file__).resolve().parent
V4 = ROOT / "v4_nested_dynamic_M"
DATA = ROOT / "data"
OUT = ROOT / "figures_final" / "shap"
SRC = ROOT / "source_data"
OUT.mkdir(parents=True, exist_ok=True)
SRC.mkdir(parents=True, exist_ok=True)

# Load classes used in the saved model bundles.
spec = importlib.util.spec_from_file_location("v4_model_module", ROOT / "02_nested_cv.py")
v4mod = importlib.util.module_from_spec(spec)
sys.modules["v4_model_module"] = v4mod
assert spec.loader is not None
spec.loader.exec_module(v4mod)
main_mod = sys.modules["__main__"]
for name in ("ProteinPreprocessor", "CovariatePreprocessor", "AdjustedFold", "HyperparameterSelection"):
    setattr(main_mod, name, getattr(v4mod, name))

SPECS = {
    "baselineCL": {
        "data_fn": "baseline_noapoe_nopc1.csv",
        "baseline_col": "CL",
        "panel": "baseline",
        "long_csv": "Figure6B_baseline_SHAP.csv",
        "contrib_csv": "Figure6C_baseline_contribution.csv",
    },
    "deltaCL": {
        "data_fn": "delta_apoe_nopc1.csv",
        "baseline_col": "CL",
        "panel": "longitudinal",
        "long_csv": "Figure6E_longitudinal_SHAP.csv",
        "contrib_csv": "Figure6F_longitudinal_contribution.csv",
    },
}


def get_shap_values(explainer, x):
    try:
        values = explainer.shap_values(x)
    except AttributeError:
        values = explainer(x).values
    return np.asarray(values, dtype=float)


for model, info in SPECS.items():
    with open(V4 / model / "final_model_bundle.pkl", "rb") as fh:
        bundle = pickle.load(fh)

    df = pd.read_csv(DATA / info["data_fn"], low_memory=False)
    protein_cols = [c for c in df.columns if c not in v4mod.EXCLUDE]
    x_raw = df[protein_cols].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    y = pd.to_numeric(df["CL_Change"], errors="coerce").to_numpy(float)
    keep = np.isfinite(y)
    x_raw = x_raw[keep]
    hsid = df.loc[keep, "HSID"].to_numpy()

    # Covariates used in the fitted model.
    c_raw = df.loc[keep, [info["baseline_col"], "age", "sex", "edu"]].apply(
        pd.to_numeric, errors="coerce"
    ).to_numpy(float)

    pp = bundle["protein_preprocessor"]
    cp = bundle["covariate_preprocessor"]
    x_cov = bundle["x_covariate_model"]
    ridge = bundle["ridge_model"]

    x_proc = pp.transform(x_raw)
    c_proc = cp.transform(c_raw)
    x_res = x_proc - x_cov.predict(c_proc)
    x_res = x_res[:, bundle["residual_keep_mask"]]
    x_res = bundle["residual_scaler"].transform(x_res)

    selected_idx = np.asarray(bundle["selected_indices"], dtype=int)
    x_sel = x_res[:, selected_idx]
    feature_names = np.asarray(bundle["post_adjustment_protein_names"], dtype=object)[selected_idx]

    explainer = shap.LinearExplainer(ridge, x_sel)
    shap_values = get_shap_values(explainer, x_sel)
    mean_abs = np.mean(np.abs(shap_values), axis=0)
    shap_order = np.argsort(mean_abs)[::-1]

    coef = np.asarray(ridge.coef_, dtype=float)
    contribution = np.abs(coef) / np.abs(coef).sum() * 100.0
    coef_order = np.argsort(np.abs(coef))[::-1]

    # Participant-level SHAP values.
    records = []
    for j in coef_order:
        for i, participant in enumerate(hsid):
            records.append({
                "Participant_id": participant,
                "feature": str(feature_names[j]),
                "SHAP_value": float(shap_values[i, j]),
                "feature_value_used_for_color": float(x_sel[i, j]),
            })
    pd.DataFrame(records).to_csv(SRC / info["long_csv"], index=False)

    contribution_df = pd.DataFrame({
        "Feature": feature_names[coef_order],
        "contribution_percentage_plotted": contribution[coef_order],
        "ridge_coefficient": coef[coef_order],
        "mean_abs_SHAP": mean_abs[coef_order],
    })
    contribution_df.to_csv(SRC / info["contrib_csv"], index=False)

    # SHAP summary ordered by mean absolute SHAP.
    pd.DataFrame({
        "SHAP_rank": np.arange(1, len(shap_order) + 1),
        "Feature": feature_names[shap_order],
        "mean_abs_SHAP": mean_abs[shap_order],
    }).to_csv(SRC / f"Figure6_{info['panel']}_SHAP_rank.csv", index=False)

    # Beeswarm ordered by mean absolute SHAP.
    plt.figure(figsize=(8, 6))
    shap.summary_plot(
        shap_values[:, shap_order],
        x_sel[:, shap_order],
        feature_names=list(feature_names[shap_order]),
        plot_type="dot",
        max_display=10,
        show=False,
    )
    plt.gcf().savefig(OUT / f"Figure6_{info['panel']}_SHAP_beeswarm.pdf", dpi=300, bbox_inches="tight")
    plt.close()

    # Contribution panel from normalized absolute Ridge coefficients.
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    names = feature_names[coef_order]
    vals = contribution[coef_order]
    y_pos = np.arange(len(names))
    ax.barh(y_pos, vals)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel("Contribution (%)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for yi, val in zip(y_pos, vals):
        ax.text(val, yi, f" {val:.2f}%", va="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / f"Figure6_{info['panel']}_ridge_contribution.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"{model}: M={bundle['selected_M']}, alpha={bundle['selected_alpha']}")
    print("  SHAP order:", list(feature_names[shap_order]))
    print("  coefficient order:", list(feature_names[coef_order]))

print(f"Saved figures to {OUT}")
print(f"Saved source tables to {SRC}")
