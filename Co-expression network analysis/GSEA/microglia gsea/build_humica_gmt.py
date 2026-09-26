"""Build HuMicA microglia subtype GMT from marker table."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import GMT, LOGFC_CUT, MARKER_XLSX, OUT_SUB, PADJ_CUT  # noqa: E402


def to_num(x):
    if pd.isna(x):
        return np.nan
    if isinstance(x, (int, float, np.floating, np.integer)):
        return float(x)
    try:
        return float(str(x).replace(",", "."))
    except Exception:
        return np.nan


def main() -> None:
    if not MARKER_XLSX.exists():
        raise FileNotFoundError(MARKER_XLSX)
    OUT_SUB.mkdir(parents=True, exist_ok=True)

    df = pd.read_excel(MARKER_XLSX, sheet_name=0, header=1)
    for c in ["p_val", "avg_log2FC", "p_val_adj"]:
        df[c] = df[c].map(to_num)
    df["Gene"] = df["Gene"].astype(str).str.strip()

    sets: dict[str, list[str]] = {}
    rows = []
    for cl in sorted(df["cluster"].dropna().unique()):
        sub = df[df["cluster"] == cl]
        pos = sub[(sub["avg_log2FC"] > LOGFC_CUT) & (sub["p_val_adj"] < PADJ_CUT)]
        genes = sorted(set(pos["Gene"].tolist()))
        name = f"HuMicA_Mic.{int(cl)}"
        sets[name] = genes
        rows.append({"Term": name, "n_markers": len(genes), "cluster": int(cl)})

    pd.DataFrame(rows).to_csv(OUT_SUB / "HuMicA_gene_set_sizes.csv", index=False)
    with GMT.open("w", encoding="utf-8") as f:
        for name, genes in sets.items():
            f.write("\t".join([name, "HuMicA"] + genes) + "\n")
    print("Wrote GMT", len(sets), "sets ->", GMT.name)


if __name__ == "__main__":
    main()
