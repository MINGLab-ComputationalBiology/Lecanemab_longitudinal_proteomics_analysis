#!/usr/bin/env python3
"""V4 SHAP: contribution bar (CKD layout) + beeswarm for all 4 models."""
import pickle, numpy as np, pandas as pd
from pathlib import Path; import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
import matplotlib.pyplot as plt; from matplotlib.cm import ScalarMappable
import matplotlib.colors as mcolors; import shap
from sklearn.impute import SimpleImputer; from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler; from sklearn.linear_model import LinearRegression, Ridge

V4 = Path(__file__).resolve().parents[1] / "v4_nested_dynamic_M"
OUT = V4 / "figures_final" / "shap"; OUT.mkdir(parents=True, exist_ok=True)
DATA = Path(__file__).resolve().parents[1] / "data"
C_BLUE = "#2C7BB6"; C_RED = "#E41A1C"
EXCLUDE = {"HSID","CL_Change","MMSE_Change","CL","MMSE","age","sex","edu","TBraak_II","TBraak_I","SUVR"}

class PP:
    def __init__(self): self.imp=SimpleImputer(strategy="median"); self.vf=VarianceThreshold(1e-8); self.sc=StandardScaler()
    def fit(self,Xtr): X_i=self.imp.fit_transform(Xtr); X_f=self.vf.fit_transform(X_i); self.sc.fit(X_f); return self
    def transform(self,X): return self.sc.transform(self.vf.transform(self.imp.transform(X)))

SPECS = {
    "baselineCL":  {"data_fn":"baseline_noapoe_nopc1.csv","base_col":"CL","tgt":"CL_Change"},
    "deltaCL":     {"data_fn":"delta_apoe_nopc1.csv",     "base_col":"CL","tgt":"CL_Change"},
    "baselineMMSE":{"data_fn":"baseline_noapoe_nopc1.csv","base_col":"MMSE","tgt":"MMSE_Change"},
    "deltaMMSE":   {"data_fn":"delta_noapoe_nopc1.csv",   "base_col":"MMSE","tgt":"MMSE_Change"},
}

for model, spec in SPECS.items():
    with open(V4 / model / "simple_bundle.pkl","rb") as f: sb = pickle.load(f)
    sel_proteins = sb["selected_proteins"]; alpha = sb["alpha"]; M = sb["M"]

    df = pd.read_csv(DATA / spec["data_fn"], low_memory=False)
    pc_full = [c for c in df.columns if c not in EXCLUDE]
    X_raw = df[pc_full].apply(pd.to_numeric, errors="coerce").values
    base_raw = df[spec["base_col"]].values.astype(float).reshape(-1,1)
    y = df[spec["tgt"]].values.astype(float)
    keep = ~np.isnan(y) & np.isfinite(base_raw).all(axis=1)
    X_raw,base_raw,y = X_raw[keep],base_raw[keep],y[keep]

    pp = PP().fit(X_raw); X_s = pp.transform(X_raw)
    ase_raw = df[["age","sex","edu"]].apply(pd.to_numeric,errors="coerce").values[keep]
    base_ase = np.hstack([base_raw, ase_raw])
    base_ase_i = SimpleImputer(strategy="median").fit_transform(base_ase)
    resid = y - LinearRegression().fit(base_ase_i, y).predict(base_ase_i).ravel()

    keep_idx = np.where(pp.vf.get_support())[0]; pp_names = [pc_full[i] for i in keep_idx]
    sel_idx = [i for i,name in enumerate(pp_names) if name in sel_proteins]
    X_sel = X_s[:, sel_idx]; names_sel = [pp_names[i] for i in sel_idx]

    model_r = Ridge(alpha=alpha).fit(X_sel, resid)
    coef = model_r.coef_; imp = np.abs(coef)
    top_order = np.argsort(imp)[::-1][:10]
    features = [names_sel[i] for i in top_order]
    pct = imp[top_order] / imp.sum() * 100; values = pct; nf = len(features)
    print(f"{model}: M={M} alpha={alpha} top10={features}", flush=True)

    # Contribution bar
    FS = 24
    cmap = mcolors.LinearSegmentedColormap.from_list("br", [C_BLUE, C_RED])
    norm = mcolors.Normalize(vmin=values.min(), vmax=values.max()); colors_v = cmap(norm(values))
    fig = plt.figure(figsize=(20, 15))
    lm,rm,bm,tm = 0.08,0.08,0.10,0.10; cbw = 0.02; mal = lm + cbw + 0.04; maw = 1.0 - mal - rm
    ax_cb = fig.add_axes([lm, bm, cbw, 1.0-bm-tm])
    ax_bar = fig.add_axes([mal, bm, maw, 1.0-bm-tm])
    sm = ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, cax=ax_cb); cb.set_ticks([]); cb.outline.set_visible(False)
    ax_cb.text(0.5,1.01,'High',transform=ax_cb.transAxes,ha='center',va='bottom',fontsize=FS,weight='bold')
    ax_cb.text(0.5,-0.01,'Low',transform=ax_cb.transAxes,ha='center',va='top',fontsize=FS,weight='bold')
    ax_cb.text(-1.4,0.5,'Contribution (%)',transform=ax_cb.transAxes,fontsize=FS,rotation=90,va='center',weight='bold')
    ax_bar.xaxis.tick_bottom(); ax_bar.xaxis.set_label_position("bottom"); ax_bar.invert_xaxis()
    ax_bar.barh(y=range(nf),width=values,color=colors_v,height=0.5); ax_bar.invert_yaxis()
    ax_bar.set_xlabel('Contribution (%)',size=FS,labelpad=20,weight='bold'); ax_bar.set_yticks([])
    ax_bar.spines[['left','top']].set_visible(False); ax_bar.spines['right'].set_position(('data',0)); ax_bar.spines['bottom'].set_visible(True)
    ax_bar.tick_params(axis='x',which='major',direction='in',labelsize=FS,length=6,pad=8)
    for i,f in enumerate(features): ax_bar.text(max(values)*0.02,i,f,ha='right',va='center',fontsize=FS,weight='bold')
    ins = min(maw,1.0-bm-tm)*0.80; ax_ri = fig.add_axes([0.02,bm+0.10,ins,ins],projection='polar'); ax_ri.patch.set_alpha(0)
    widths = (values/100)*2.88*np.pi; tl = [2.5+i*0.5 for i in range(nf)]; ih = [max(0,t-1.8) for t in tl]
    ic = ['#EAEAEA','#FFFFFF']*(nf//2+1); ic=ic[:nf]; thetas = np.cumsum([0]+widths[:-1].tolist())-np.pi/21
    ax_ri.bar(x=thetas,height=ih,width=widths,color=ic,align='edge',edgecolor='white',lw=1.5)
    ax_ri.bar(x=thetas,height=[1.8]*nf,width=widths,bottom=ih,color=colors_v,align='edge',edgecolor='white',lw=1.5)
    for i in range(nf): ax_ri.text(thetas[i]+widths[i]/2,tl[i]+0.4,f'{values[i]:.2f}%',ha='center',va='center',fontsize=18,weight='bold')
    ax_ri.set_yticklabels([]); ax_ri.set_xticklabels([]); ax_ri.spines['polar'].set_visible(False)
    ax_ri.grid(False); ax_ri.set_theta_zero_location('N'); ax_ri.set_theta_direction(-1); ax_ri.set_ylim(0,max(tl)+0.8)
    fig.savefig(OUT/f"{model}_shap_contribution.pdf",dpi=300,bbox_inches="tight"); plt.close()
    pd.DataFrame({"feature":list(reversed(features)),"importance_pct":list(reversed(values))}).to_csv(OUT/f"{model}_shap_importance.csv",index=False)

    # Beeswarm
    X_top = X_sel[:, top_order]
    model_bw = Ridge(alpha=alpha).fit(X_top, resid)
    explainer = shap.LinearExplainer(model_bw, X_top)
    sv = explainer.shap_values(X_top)
    plt.figure()
    shap.summary_plot(sv, X_top, feature_names=list(features), plot_type="dot", show=False, cmap=cmap, max_display=10)
    fig = plt.gcf(); fig.savefig(OUT/f"{model}_shap_beeswarm.pdf",dpi=300,bbox_inches="tight"); plt.close()
    print(f"  beeswarm saved", flush=True)

print(f"Done: {OUT}")
