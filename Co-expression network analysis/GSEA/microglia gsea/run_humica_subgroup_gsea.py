"""HuMicA preranked GSEA for 143-sample binary subgroups."""
from __future__ import annotations

import sys
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (  # noqa: E402
    EXTRA_JOBS,
    GMT,
    MAX_SIZE,
    MIN_SIZE,
    OUT_SUB,
    PERM,
    SEED,
    SKIP_SHEETS,
    SUB_XLSX,
)


def load_gmt(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    with path.open(encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            sets[p[0]] = [g for g in p[2:] if g]
    return sets


def make_rnk(df: pd.DataFrame) -> pd.Series:
    d = df[["Protein", "t_value"]].dropna().copy()
    d["Protein"] = d["Protein"].astype(str).str.strip()
    d["t_value"] = pd.to_numeric(d["t_value"], errors="coerce")
    d = d.dropna(subset=["Protein", "t_value"])
    d["abs_t"] = d["t_value"].abs()
    return (
        d.sort_values("abs_t", ascending=False)
        .drop_duplicates("Protein", keep="first")
        .set_index("Protein")["t_value"]
        .sort_values(ascending=False)
    )


def standardize(res: pd.DataFrame, label: str, gene_sets: dict[str, list[str]], rnk: pd.Series) -> pd.DataFrame:
    out = res.copy()
    out.insert(0, "sheet", label)
    rename = {
        "NOM p-val": "pval",
        "FDR q-val": "padj",
        "FWER p-val": "FWER",
        "Lead_genes": "leading_edge",
        "Matched size": "matched_size",
        "Gene %": "gene_pct",
        "Tag %": "tag_pct",
    }
    out = out.rename(columns={k: v for k, v in rename.items() if k in out.columns})
    if "Name" in out.columns and "Term" in out.columns:
        out = out.drop(columns=["Name"])
    for c in ["NES", "ES", "pval", "padj", "FWER"]:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")
    ov = pd.DataFrame(
        [{"Term": n, "set_size": len(g), "olink_overlap": sum(x in rnk.index for x in g)} for n, g in gene_sets.items()]
    )
    if "Term" in out.columns:
        out = out.merge(ov, on="Term", how="left")
    return out


def run_one(label: str, rnk: pd.Series, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    pre = gp.prerank(
        rnk=rnk,
        gene_sets=gene_sets,
        outdir=None,
        min_size=MIN_SIZE,
        max_size=MAX_SIZE,
        permutation_num=PERM,
        seed=SEED,
        verbose=False,
        threads=4,
    )
    res = standardize(pre.res2d, label, gene_sets, rnk)
    safe = label.replace(" ", "_").replace("/", "_")
    res.to_csv(OUT_SUB / f"fgsea_{safe}.csv", index=False)
    return res


def main() -> None:
    if not SUB_XLSX.exists():
        raise FileNotFoundError(SUB_XLSX)
    if not GMT.exists():
        raise FileNotFoundError(f"Run build_humica_gmt.py first: {GMT}")
    OUT_SUB.mkdir(parents=True, exist_ok=True)
    gene_sets = load_gmt(GMT)

    jobs: list[tuple[str, pd.DataFrame]] = []
    for label, path in EXTRA_JOBS:
        if not path.exists():
            raise FileNotFoundError(path)
        jobs.append((label, pd.read_excel(path)))

    xl = pd.ExcelFile(SUB_XLSX)
    for sheet in xl.sheet_names:
        if sheet in SKIP_SHEETS:
            continue
        jobs.append((sheet, pd.read_excel(SUB_XLSX, sheet_name=sheet)))

    all_res = []
    for label, df in jobs:
        print("Running", label, flush=True)
        rnk = make_rnk(df)
        all_res.append(run_one(label, rnk, gene_sets))

    big = pd.concat(all_res, ignore_index=True)
    big.to_csv(OUT_SUB / "fgsea_HuMicA_all.csv", index=False)

    compact = big[
        [c for c in ["sheet", "Term", "NES", "pval", "padj", "olink_overlap", "leading_edge", "set_size"] if c in big.columns]
    ].copy()
    compact["sig_0.05"] = compact["padj"] < 0.05
    compact["sig_0.25"] = compact["padj"] < 0.25
    compact["direction"] = np.where(compact["NES"] > 0, "up", np.where(compact["NES"] < 0, "down", "NA"))
    compact.to_csv(OUT_SUB / "fgsea_HuMicA_compact.csv", index=False)

    compact.pivot_table(index="Term", columns="sheet", values="NES", aggfunc="first").to_csv(
        OUT_SUB / "NES_heatmap_HuMicA.csv"
    )
    print("DONE jobs", len(jobs), "rows", len(big), flush=True)


if __name__ == "__main__":
    main()
