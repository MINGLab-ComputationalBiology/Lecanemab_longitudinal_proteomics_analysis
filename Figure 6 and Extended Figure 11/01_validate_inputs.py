#!/usr/bin/env python3
"""Validate prepared input matrices for the ΔCL analyses."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

FILES = {
    "baselineCL": {"name": "baseline_noapoe_nopc1.csv", "n": 60},
    "deltaCL": {"name": "delta_apoe_nopc1.csv", "n": 58},
}

REQUIRED = {"HSID", "CL", "CL_Change", "age", "sex", "edu"}
MODEL_EXCLUDE = {
    "HSID", "CL_Change", "MMSE_Change", "CL", "MMSE", "SUVR",
    "TBraak_II", "TBraak_I", "age", "sex", "edu",
}
NONFEATURE_METADATA = {"SampleName", "FollowUp", "FOLLOW_Month", "Olink_Batch", "NulisaBatch"}


def validate_one(data_dir: Path, label: str, spec: dict) -> None:
    path = data_dir / spec["name"]
    if not path.exists():
        raise FileNotFoundError(f"Missing required input: {path}")

    df = pd.read_csv(path, low_memory=False)
    missing = sorted(REQUIRED - set(df.columns))
    if missing:
        raise ValueError(f"{path.name}: missing required columns: {missing}")
    if len(df) != spec["n"]:
        raise ValueError(f"{path.name}: expected n={spec['n']}, observed n={len(df)}")
    if df["HSID"].duplicated().any():
        raise ValueError(f"{path.name}: duplicated HSID values detected")

    nonfeature = sorted(NONFEATURE_METADATA & set(df.columns))
    if nonfeature:
        raise ValueError(
            f"{path.name}: metadata columns found in candidate feature set: {nonfeature}"
        )

    protein_cols = [c for c in df.columns if c not in MODEL_EXCLUDE]
    if len(protein_cols) != 5401:
        raise ValueError(
            f"{path.name}: expected 5401 candidate protein columns, observed {len(protein_cols)}"
        )

    print(f"{label}: n={len(df)} | candidate proteins={len(protein_cols)}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--data-dir", type=Path, default=Path(__file__).resolve().parent / "data"
    )
    args = parser.parse_args()
    for label, spec in FILES.items():
        validate_one(args.data_dir, label, spec)


if __name__ == "__main__":
    main()
