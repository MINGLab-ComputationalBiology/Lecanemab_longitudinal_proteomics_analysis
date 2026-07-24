#!/usr/bin/env python3
"""04: True SHAP on final V4 model. Contributions = mean(|SHAP|) across subjects."""
import pickle, numpy as np, pandas as pd, shap
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
import matplotlib.pyplot as plt; from matplotlib.cm import ScalarMappable
import matplotlib.colors as mcolors

V4 = Path(__file__).resolve().parents[1] / "output"
OUT = V4 / "figures_final" / "shap"; OUT.mkdir(parents=True, exist_ok=True)
C_BLUE = "#2C7BB6"; C_RED = "#E41A1C"
cmap = mcolors.LinearSegmentedColormap.from_list("br", [C_BLUE, C_RED])

SPECS = {"baselineCL": ("baseline_noapoe_nopc1.csv","CL","CL_Change"),
         "deltaCL": ("delta_apoe_nopc1.csv","CL","CL_Change"),
         "baselineMMSE": ("baseline_noapoe_nopc1.csv","MMSE","MMSE_Change"),
         "deltaMMSE": ("delta_noapoe_nopc1.csv","MMSE","MMSE_Change")}
DATA = Path(__file__).resolve().parents[1] / "data"
EXCLUDE = {"HSID","CL_Change","MMSE_Change","CL","MMSE","SUVR","TBraak_II","TBraak_I","age","sex","edu","APOE"}

for model_name in SPECS:
    with open(V4 / model_name / "final_model_bundle.pkl", "rb") as f:
        bundle = pickle.load(f)

    ridge_model = bundle["ridge_model"]
    selected_proteins = bundle["selected_proteins"]
    M = bundle["selected_M"]
    alpha = bundle["selected_alpha"]
    pp = bundle["protein_preprocessor"]
    x_cov_model = bundle["x_covariate_model"]
    y_cov_model = bundle["y_covariate_model"]
    cp = bundle["covariate_preprocessor"]

    fn, base_col, tgt = SPECS[model_name]
    df = pd.read_csv(DATA / fn, low_memory=False)
    protein_cols = [c for c in df.columns if c not in EXCLUDE]
    X_raw = df[protein_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    y = df[tgt].values.astype(float); keep = np.isfinite(y); X_raw, y = X_raw[keep], y[keep]
    # Build C matrix using the bundle's actual covariate columns
    covariate_cols = bundle["covariate_columns"]
    C_raw = df[covariate_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)[keep]

    # Match V4 preprocessing exactly
    X_proc = pp.transform(X_raw)
    C_proc = cp.transform(C_raw)
    X_res = X_proc - x_cov_model.predict(C_proc)  # residualize proteins vs covariates
    
    # Apply residual_keep_mask + residual_scaler (matches V4 pipeline)
    residual_keep = bundle.get("residual_keep_mask", np.arange(X_res.shape[1]))
    residual_scaler = bundle.get("residual_scaler", None)
    X_res = X_res[:, residual_keep]
    if residual_scaler is not None:
        X_res = residual_scaler.transform(X_res)
    
    # Use V4-selected indices directly
    selected_idx = bundle["selected_indices"]
    X_sel = X_res[:, selected_idx]
    feat_names = np.asarray(bundle["post_adjustment_protein_names"])[selected_idx]

    # TRUE SHAP
    explainer = shap.LinearExplainer(ridge_model, X_sel)
    shap_values = explainer.shap_values(X_sel)
    mean_abs_shap = np.mean(np.abs(shap_values), axis=0)
    pct = mean_abs_shap / mean_abs_shap.sum() * 100
    top_order = np.argsort(mean_abs_shap)[::-1][:10]
    features = [feat_names[i] for i in top_order]
    values = pct[top_order]; nf = len(features)
    print(f"  {model_name}: M={M} alpha={alpha} top10={features}", flush=True)

    # Contribution bar
    FS = 24
    norm = mcolors.Normalize(vmin=values.min(), vmax=values.max()); colors_v = cmap(norm(values))
    fig = plt.figure(figsize=(20, 15))
    lm, rm, bm, tm = 0.08, 0.08, 0.10, 0.10; cbw = 0.02; mal = lm + cbw + 0.04; maw = 1.0 - mal - rm
    ax_cb = fig.add_axes([lm, bm, cbw, 1.0 - bm - tm])
    ax_bar = fig.add_axes([mal, bm, maw, 1.0 - bm - tm])
    sm = ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, cax=ax_cb); cb.set_ticks([]); cb.outline.set_visible(False)
    ax_cb.text(0.5, 1.01, 'High', transform=ax_cb.transAxes, ha='center', va='bottom', fontsize=FS, weight='bold')
    ax_cb.text(0.5, -0.01, 'Low', transform=ax_cb.transAxes, ha='center', va='top', fontsize=FS, weight='bold')
    ax_cb.text(-1.4, 0.5, 'SHAP Contribution (%)', transform=ax_cb.transAxes, fontsize=FS, rotation=90, va='center', weight='bold')
    ax_bar.xaxis.tick_bottom(); ax_bar.invert_xaxis()
    ax_bar.barh(y=range(nf), width=values, color=colors_v, height=0.5); ax_bar.invert_yaxis()
    ax_bar.set_xlabel('SHAP Contribution (%)', size=FS, labelpad=20, weight='bold'); ax_bar.set_yticks([])
    ax_bar.spines[['left', 'top']].set_visible(False)
    ax_bar.spines['right'].set_position(('data', 0)); ax_bar.spines['bottom'].set_visible(True)
    ax_bar.tick_params(axis='x', which='major', direction='in', labelsize=FS, length=6, pad=8)
    for i, f in enumerate(features):
        ax_bar.text(max(values) * 0.02, i, f, ha='right', va='center', fontsize=FS, weight='bold')
    fig.savefig(OUT / f"{model_name}_shap_contribution.pdf", dpi=300, bbox_inches="tight"); plt.close()
    pd.DataFrame({"feature": list(reversed(features)), "shap_contribution_pct": list(reversed(values))}).to_csv(OUT / f"{model_name}_shap_importance.csv", index=False)

    # Beeswarm
    X_top = X_sel[:, top_order]
    plt.figure()
    shap.summary_plot(shap_values[:, top_order], X_top, feature_names=features, plot_type="dot", show=False, cmap=cmap, max_display=10)
    fig = plt.gcf(); fig.savefig(OUT / f"{model_name}_shap_beeswarm.pdf", dpi=300, bbox_inches="tight"); plt.close()
    print(f"  {model_name}: beeswarm saved", flush=True)

print(f"Done: {OUT}")
