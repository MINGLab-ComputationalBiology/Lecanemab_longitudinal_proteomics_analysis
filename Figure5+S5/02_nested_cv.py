#!/usr/bin/env python3
"""
V4: leakage-safe nested CV for DATA-DRIVEN M selection in proteomic models.

Main design
-----------
1. M is NOT hard-coded. It is selected inside each outer-training set.
2. Inner selection uses repeated 3-fold OOF predictions and the standard
   one-standard-error (1-SE) rule:
       choose the SMALLEST M whose mean score is within 1 SE of the best M.
   This prevents an isolated large-M spike from automatically winning.
3. Protein preprocessing, covariate adjustment, protein ranking, M selection,
   and alpha selection are all re-fitted inside each inner-training fold.
4. Marker overlap is calculated only AFTER the two models independently select
   M. Overlap never influences M selection.
5. All models use Spearman correlation for both screening and inner-CV M
   selection, applied uniformly across baseline and longitudinal models.
"""

from __future__ import annotations

import argparse
import pickle
import warnings
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.feature_selection import VarianceThreshold
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)
from sklearn.model_selection import RepeatedKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("default")

SEED = 42
MS = tuple(range(10, 110, 10))
ALPHAS = (0.01, 0.1, 1.0, 10.0, 100.0)
OUTER_SPLITS = 3
INNER_SPLITS = 3
DEFAULT_OUTER_REPEATS = 100
DEFAULT_INNER_REPEATS = 10
VAR_THRESHOLD = 1e-8

EXCLUDE = {
    "HSID", "CL_Change", "MMSE_Change", "CL", "MMSE", "SUVR",
    "TBraak_II", "TBraak_I", "age", "sex", "edu", "APOE",
}
FORBIDDEN_FEATURES = {
    "Olink_Batch", "NulisaBatch", "SampleName",
    "FollowUp", "FOLLOW_Month",
}

MODEL_SPECS = {
    "baselineCL": {
        "data_fn": "baseline_noapoe_nopc1.csv",
        "baseline_col": "CL",
        "target_col": "CL_Change",
        "covariate_cols": ["CL", "age", "sex", "edu"],
    },
    "deltaCL": {
        "data_fn": "delta_noapoe_nopc1.csv",
        "baseline_col": "CL",
        "target_col": "CL_Change",
        "covariate_cols": ["CL", "age", "sex", "edu"],
    },
    "baselineMMSE": {
        "data_fn": "baseline_noapoe_nopc1.csv",
        "baseline_col": "MMSE",
        "target_col": "MMSE_Change",
        "covariate_cols": ["MMSE", "age", "sex", "edu", "APOE"],
    },
    "deltaMMSE": {
        "data_fn": "delta_noapoe_nopc1.csv",
        "baseline_col": "MMSE",
        "target_col": "MMSE_Change",
        "covariate_cols": ["MMSE", "age", "sex", "edu", "APOE"],
    },
}
SCREENING = "spearman"
SELECTION_METRIC = "spearman"


def _safe_std(x: np.ndarray) -> float:
    return float(np.nanstd(np.asarray(x, dtype=float)))


def spearman_score(y: np.ndarray, pred: np.ndarray) -> float:
    y = np.asarray(y, dtype=float)
    pred = np.asarray(pred, dtype=float)
    if _safe_std(y) < 1e-12 or _safe_std(pred) < 1e-12:
        return 0.0
    value = spearmanr(y, pred).statistic
    return 0.0 if not np.isfinite(value) else float(value)


def pearson_score(y: np.ndarray, pred: np.ndarray) -> float:
    y = np.asarray(y, dtype=float)
    pred = np.asarray(pred, dtype=float)
    if _safe_std(y) < 1e-12 or _safe_std(pred) < 1e-12:
        return 0.0
    value = np.corrcoef(y, pred)[0, 1]
    return 0.0 if not np.isfinite(value) else float(value)


def prediction_score(y: np.ndarray, pred: np.ndarray, metric: str) -> float:
    metric = metric.lower()
    if metric == "spearman":
        return spearman_score(y, pred)
    if metric == "pearson":
        return pearson_score(y, pred)
    if metric == "neg_rmse":
        return -float(np.sqrt(mean_squared_error(y, pred)))
    raise ValueError(f"Unsupported selection metric: {metric}")


def spearman_vector(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Column-wise Spearman correlation, with ties handled by average ranks."""
    y_rank = rankdata(y)
    X_rank = rankdata(X, axis=0)
    X_centered = X_rank - X_rank.mean(axis=0)
    y_centered = y_rank - y_rank.mean()
    denom = np.sqrt((X_centered ** 2).sum(axis=0) * (y_centered ** 2).sum())
    out = np.divide(
        (X_centered * y_centered[:, None]).sum(axis=0),
        denom,
        out=np.zeros(X.shape[1], dtype=float),
        where=denom > 0,
    )
    return np.nan_to_num(out, nan=0.0, posinf=0.0, neginf=0.0)


def pearson_vector(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Column-wise Pearson correlation without constructing a huge matrix."""
    Xc = X - X.mean(axis=0)
    yc = y - y.mean()
    denom = np.sqrt((Xc ** 2).sum(axis=0) * (yc ** 2).sum())
    out = np.divide(
        (Xc * yc[:, None]).sum(axis=0),
        denom,
        out=np.zeros(X.shape[1], dtype=float),
        where=denom > 0,
    )
    return np.nan_to_num(out, nan=0.0, posinf=0.0, neginf=0.0)


def screen_scores(X: np.ndarray, y: np.ndarray, method: str) -> np.ndarray:
    method = method.lower()
    if method == "spearman":
        return spearman_vector(X, y)
    if method == "pearson":
        return pearson_vector(X, y)
    raise ValueError(f"Unsupported screening method: {method}")


class ProteinPreprocessor:
    """Fold-specific protein preprocessing with feature-name tracking."""

    def __init__(self, variance_threshold: float = VAR_THRESHOLD):
        self.variance_threshold = variance_threshold
        self.nonempty_mask_: np.ndarray | None = None
        self.imputer_: SimpleImputer | None = None
        self.variance_: VarianceThreshold | None = None
        self.scaler_: StandardScaler | None = None

    def fit(self, X: np.ndarray) -> "ProteinPreprocessor":
        X = np.asarray(X, dtype=float)
        self.nonempty_mask_ = np.any(np.isfinite(X), axis=0)
        if not np.any(self.nonempty_mask_):
            raise ValueError("No protein has a finite value in this training fold.")

        X_nonempty = X[:, self.nonempty_mask_]
        self.imputer_ = SimpleImputer(strategy="median")
        X_imp = self.imputer_.fit_transform(X_nonempty)

        self.variance_ = VarianceThreshold(self.variance_threshold)
        X_var = self.variance_.fit_transform(X_imp)
        if X_var.shape[1] == 0:
            raise ValueError("No protein survives the variance filter.")

        self.scaler_ = StandardScaler()
        self.scaler_.fit(X_var)
        return self

    def transform(self, X: np.ndarray) -> np.ndarray:
        if any(v is None for v in (
            self.nonempty_mask_, self.imputer_, self.variance_, self.scaler_
        )):
            raise RuntimeError("ProteinPreprocessor must be fitted first.")
        X_nonempty = np.asarray(X, dtype=float)[:, self.nonempty_mask_]
        X_imp = self.imputer_.transform(X_nonempty)
        X_var = self.variance_.transform(X_imp)
        return self.scaler_.transform(X_var)

    def feature_names(self, original_names: Sequence[str]) -> np.ndarray:
        if self.nonempty_mask_ is None or self.variance_ is None:
            raise RuntimeError("ProteinPreprocessor must be fitted first.")
        names = np.asarray(original_names, dtype=object)[self.nonempty_mask_]
        return names[self.variance_.get_support()]


class CovariatePreprocessor:
    """Fold-specific imputation and scaling for model covariates."""

    def __init__(self):
        self.imputer_ = SimpleImputer(strategy="median")
        self.scaler_ = StandardScaler()

    def fit(self, C: np.ndarray) -> "CovariatePreprocessor":
        C_imp = self.imputer_.fit_transform(C)
        self.scaler_.fit(C_imp)
        return self

    def transform(self, C: np.ndarray) -> np.ndarray:
        return self.scaler_.transform(self.imputer_.transform(C))


@dataclass
class AdjustedFold:
    """All fold-specific objects required for adjusted protein prediction."""

    protein_pp: ProteinPreprocessor
    covariate_pp: CovariatePreprocessor
    y_covariate_model: LinearRegression
    x_covariate_model: LinearRegression
    residual_keep_mask: np.ndarray
    residual_scaler: StandardScaler
    protein_names: np.ndarray
    X_train_residual: np.ndarray
    X_eval_residual: np.ndarray
    y_train_residual: np.ndarray
    base_train_prediction: np.ndarray
    base_eval_prediction: np.ndarray
    ranking_scores: np.ndarray


def prepare_adjusted_fold(
    X_train_raw: np.ndarray,
    C_train_raw: np.ndarray,
    y_train: np.ndarray,
    X_eval_raw: np.ndarray,
    C_eval_raw: np.ndarray,
    protein_names: Sequence[str],
    screening: str,
) -> AdjustedFold:
    """
    Fit every preprocessing/adjustment step on training data only.

    C contains baseline CL, age, sex, and edu. C is unpenalized. Proteins are
    residualized against C and then entered into Ridge as the penalized block.
    """
    protein_pp = ProteinPreprocessor().fit(X_train_raw)
    X_train = protein_pp.transform(X_train_raw)
    X_eval = protein_pp.transform(X_eval_raw)
    names = protein_pp.feature_names(protein_names)

    covariate_pp = CovariatePreprocessor().fit(C_train_raw)
    C_train = covariate_pp.transform(C_train_raw)
    C_eval = covariate_pp.transform(C_eval_raw)

    # Unpenalized baseline model: prespecified clinical and demographic covariates.
    y_covariate_model = LinearRegression().fit(C_train, y_train)
    base_train = y_covariate_model.predict(C_train)
    base_eval = y_covariate_model.predict(C_eval)
    y_residual = y_train - base_train

    # Remove baseline/ASE-associated variation from every protein within fold.
    x_covariate_model = LinearRegression().fit(C_train, X_train)
    X_train_res = X_train - x_covariate_model.predict(C_train)
    X_eval_res = X_eval - x_covariate_model.predict(C_eval)

    # Remove proteins that become effectively constant after adjustment.
    residual_sd = np.std(X_train_res, axis=0)
    residual_keep = np.isfinite(residual_sd) & (residual_sd > VAR_THRESHOLD)
    if not np.any(residual_keep):
        raise ValueError("No protein survives covariate adjustment in this fold.")

    X_train_res = X_train_res[:, residual_keep]
    X_eval_res = X_eval_res[:, residual_keep]
    names = names[residual_keep]

    residual_scaler = StandardScaler().fit(X_train_res)
    X_train_res = residual_scaler.transform(X_train_res)
    X_eval_res = residual_scaler.transform(X_eval_res)

    ranking = screen_scores(X_train_res, y_residual, screening)

    return AdjustedFold(
        protein_pp=protein_pp,
        covariate_pp=covariate_pp,
        y_covariate_model=y_covariate_model,
        x_covariate_model=x_covariate_model,
        residual_keep_mask=residual_keep,
        residual_scaler=residual_scaler,
        protein_names=names,
        X_train_residual=X_train_res,
        X_eval_residual=X_eval_res,
        y_train_residual=y_residual,
        base_train_prediction=base_train,
        base_eval_prediction=base_eval,
        ranking_scores=ranking,
    )


def _prefer_larger_alpha_on_tie(values: np.ndarray) -> int:
    """Return best index; for numerical ties prefer stronger regularization."""
    best = np.nanmax(values)
    tied = np.flatnonzero(np.isclose(values, best, rtol=1e-10, atol=1e-12))
    return int(tied[-1])


@dataclass
class HyperparameterSelection:
    selected_m: int
    selected_alpha: float
    raw_best_m: int
    raw_best_alpha: float
    threshold_1se: float
    diagnostics: pd.DataFrame
    repeat_scores: np.ndarray


def select_m_and_alpha(
    X_raw: np.ndarray,
    C_raw: np.ndarray,
    y: np.ndarray,
    protein_names: Sequence[str],
    screening: str,
    selection_metric: str,
    inner_repeats: int,
    seed: int,
) -> HyperparameterSelection:
    """
    Repeated inner CV with complete fold-wise refitting.

    For every M, alpha is chosen by mean repeated-OOF score. M is then chosen
    by the standard 1-SE rule: the smallest M within 1 SE of the best M.
    """
    n = len(y)
    cv = RepeatedKFold(
        n_splits=INNER_SPLITS,
        n_repeats=inner_repeats,
        random_state=seed,
    )

    # Each repeat produces one complete OOF prediction vector for every M/alpha.
    pred_grid = np.full(
        (inner_repeats, len(MS), len(ALPHAS), n),
        np.nan,
        dtype=float,
    )

    for split_no, (train_idx, val_idx) in enumerate(cv.split(X_raw)):
        repeat_idx = split_no // INNER_SPLITS
        fold = prepare_adjusted_fold(
            X_train_raw=X_raw[train_idx],
            C_train_raw=C_raw[train_idx],
            y_train=y[train_idx],
            X_eval_raw=X_raw[val_idx],
            C_eval_raw=C_raw[val_idx],
            protein_names=protein_names,
            screening=screening,
        )

        order = np.argsort(np.abs(fold.ranking_scores))[::-1]
        for m_idx, m in enumerate(MS):
            k = min(m, len(order))
            selected = order[:k]
            Xtr = fold.X_train_residual[:, selected]
            Xva = fold.X_eval_residual[:, selected]

            for a_idx, alpha in enumerate(ALPHAS):
                ridge = Ridge(alpha=alpha, fit_intercept=False)
                ridge.fit(Xtr, fold.y_train_residual)
                pred = fold.base_eval_prediction + ridge.predict(Xva)
                pred_grid[repeat_idx, m_idx, a_idx, val_idx] = pred

    if np.isnan(pred_grid).any():
        raise RuntimeError("Inner OOF grid contains missing predictions.")

    repeat_scores = np.empty(
        (inner_repeats, len(MS), len(ALPHAS)), dtype=float
    )
    for repeat_idx in range(inner_repeats):
        for m_idx in range(len(MS)):
            for a_idx in range(len(ALPHAS)):
                repeat_scores[repeat_idx, m_idx, a_idx] = prediction_score(
                    y,
                    pred_grid[repeat_idx, m_idx, a_idx],
                    selection_metric,
                )

    mean_grid = repeat_scores.mean(axis=0)
    if inner_repeats > 1:
        se_grid = repeat_scores.std(axis=0, ddof=1) / np.sqrt(inner_repeats)
    else:
        se_grid = np.zeros_like(mean_grid)

    best_alpha_indices = np.array(
        [_prefer_larger_alpha_on_tie(mean_grid[m_idx]) for m_idx in range(len(MS))],
        dtype=int,
    )
    m_means = mean_grid[np.arange(len(MS)), best_alpha_indices]
    m_ses = se_grid[np.arange(len(MS)), best_alpha_indices]

    raw_best_m_idx = int(np.nanargmax(m_means))
    threshold = float(m_means[raw_best_m_idx] - m_ses[raw_best_m_idx])

    eligible = np.flatnonzero(m_means >= threshold)
    if len(eligible) == 0:
        raise RuntimeError("No M satisfies the 1-SE rule; check score calculations.")
    selected_m_idx = int(eligible[0])  # smallest M in the 1-SE set

    diagnostics = pd.DataFrame({
        "M": MS,
        "best_alpha_for_M": [ALPHAS[i] for i in best_alpha_indices],
        "mean_inner_score": m_means,
        "se_inner_score": m_ses,
        "within_1se": m_means >= threshold,
        "raw_best_M": MS[raw_best_m_idx],
        "threshold_1se": threshold,
        "selected_M_1se": MS[selected_m_idx],
        "selection_metric": selection_metric,
    })

    return HyperparameterSelection(
        selected_m=int(MS[selected_m_idx]),
        selected_alpha=float(ALPHAS[best_alpha_indices[selected_m_idx]]),
        raw_best_m=int(MS[raw_best_m_idx]),
        raw_best_alpha=float(ALPHAS[best_alpha_indices[raw_best_m_idx]]),
        threshold_1se=threshold,
        diagnostics=diagnostics,
        repeat_scores=repeat_scores,
    )


def fit_predict_selected_model(
    X_train_raw: np.ndarray,
    C_train_raw: np.ndarray,
    y_train: np.ndarray,
    X_eval_raw: np.ndarray,
    C_eval_raw: np.ndarray,
    protein_names: Sequence[str],
    screening: str,
    selected_m: int,
    selected_alpha: float,
    covariate_cols: Sequence[str],
) -> Tuple[np.ndarray, np.ndarray, pd.DataFrame, Dict[str, object]]:
    """Fit the selected model on all training data and predict evaluation data."""
    fold = prepare_adjusted_fold(
        X_train_raw=X_train_raw,
        C_train_raw=C_train_raw,
        y_train=y_train,
        X_eval_raw=X_eval_raw,
        C_eval_raw=C_eval_raw,
        protein_names=protein_names,
        screening=screening,
    )

    order = np.argsort(np.abs(fold.ranking_scores))[::-1]
    k = min(selected_m, len(order))
    selected_idx = order[:k]

    ridge = Ridge(alpha=selected_alpha, fit_intercept=False)
    ridge.fit(
        fold.X_train_residual[:, selected_idx],
        fold.y_train_residual,
    )
    full_prediction = (
        fold.base_eval_prediction
        + ridge.predict(fold.X_eval_residual[:, selected_idx])
    )

    ranking_table = pd.DataFrame({
        "protein": fold.protein_names,
        "screening_score": fold.ranking_scores,
        "abs_screening_score": np.abs(fold.ranking_scores),
    }).sort_values("abs_screening_score", ascending=False, ignore_index=True)
    ranking_table["rank"] = np.arange(1, len(ranking_table) + 1)
    ranking_table["selected"] = ranking_table["rank"] <= k

    bundle = {
        "protein_preprocessor": fold.protein_pp,
        "covariate_preprocessor": fold.covariate_pp,
        "y_covariate_model": fold.y_covariate_model,
        "x_covariate_model": fold.x_covariate_model,
        "residual_keep_mask": fold.residual_keep_mask,
        "residual_scaler": fold.residual_scaler,
        "post_adjustment_protein_names": fold.protein_names,
        "selected_indices": selected_idx,
        "selected_proteins": fold.protein_names[selected_idx].tolist(),
        "ridge_model": ridge,
        "selected_M": int(k),
        "selected_alpha": float(selected_alpha),
        "screening": screening,
        "covariate_columns": list(covariate_cols),
    }

    return (
        fold.base_eval_prediction,
        full_prediction,
        ranking_table,
        bundle,
    )


def metric_dict(y: np.ndarray, pred: np.ndarray) -> Dict[str, float]:
    return {
        "spearman": spearman_score(y, pred),
        "pearson": pearson_score(y, pred),
        "rmse": float(np.sqrt(mean_squared_error(y, pred))),
        "mae": float(mean_absolute_error(y, pred)),
        "r2": float(r2_score(y, pred)),
    }


def summarize_performance(y: np.ndarray, base: np.ndarray, full: np.ndarray) -> pd.DataFrame:
    base_metrics = metric_dict(y, base)
    full_metrics = metric_dict(y, full)
    rows = []
    for metric in base_metrics:
        rows.append({
            "metric": metric,
            "base_covariates": base_metrics[metric],
            "full_base_plus_proteins": full_metrics[metric],
            "full_minus_base": full_metrics[metric] - base_metrics[metric],
            "improvement_positive": (
                base_metrics[metric] - full_metrics[metric]
                if metric in {"rmse", "mae"}
                else full_metrics[metric] - base_metrics[metric]
            ),
        })
    return pd.DataFrame(rows)


def plot_selection_curve(diag: pd.DataFrame, output_path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 6))
    M_vals = diag["M"].values.astype(float)
    mean_scores = diag["mean_inner_score"].values
    threshold = float(diag["threshold_1se"].iloc[0])
    raw_best_m = int(diag["raw_best_M"].iloc[0])
    selected_m = int(diag["selected_M_1se"].iloc[0])
    best_score = float(diag[diag["M"] == raw_best_m]["mean_inner_score"].iloc[0])
    metric = diag["selection_metric"].iloc[0].capitalize()

    se = diag["se_inner_score"].values
    ymin = float(np.min(mean_scores - se * 1.5))
    ymax = float(np.max(mean_scores + se * 1.5))
    margin = (ymax - ymin) * 0.05
    ymin -= margin; ymax += margin

    ax.plot(M_vals, mean_scores, "o-", c="#2C7BB6", lw=2, ms=6, zorder=3)
    ax.axhspan(threshold, best_score, color="grey", alpha=0.12, zorder=0)
    ax.axvline(x=selected_m, color="#E41A1C", linestyle="--", lw=1.5, alpha=0.8, zorder=4)

    ax.set_xlabel("Number of proteins (M)", fontsize=13)
    ax.set_ylabel(f"Inner-CV {metric} ρ", fontsize=13)
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.set_xlim(5, 105)
    ax.set_ylim(ymin, ymax)
    ax.tick_params(labelsize=10)
    fig.tight_layout()
    fig.savefig(str(output_path).replace(".png", ".pdf"), dpi=300, bbox_inches="tight")
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def load_model_data(
    data_path: Path,
    baseline_col: str,
    target_col: str,
    covariate_cols: list,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, List[str]]:
    df = pd.read_csv(data_path, low_memory=False)

    required = {"HSID", baseline_col, target_col} | set(covariate_cols)
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Missing required columns in {data_path.name}: {missing}")

    protein_cols = [c for c in df.columns if c not in EXCLUDE]
    forbidden_found = sorted(FORBIDDEN_FEATURES & set(df.columns))
    if forbidden_found:
        raise ValueError(
            f"Forbidden columns found in {data_path.name}: {forbidden_found}. "
            "These should not appear as candidate protein predictors."
        )
    if not protein_cols:
        raise ValueError(f"No candidate protein columns found in {data_path.name}.")

    X_df = df[protein_cols].apply(pd.to_numeric, errors="coerce")
    X = X_df.to_numpy(dtype=float)
    baseline = pd.to_numeric(df[baseline_col], errors="coerce").to_numpy(dtype=float)
    y = pd.to_numeric(df[target_col], errors="coerce").to_numpy(dtype=float)
    C = df[covariate_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    ids = df["HSID"].to_numpy()

    keep = np.isfinite(y)
    X = X[keep]
    baseline = baseline[keep]
    y = y[keep]
    C = C[keep]
    ids = ids[keep]

    duplicated = pd.Series(ids).duplicated(keep=False)
    if duplicated.any():
        duplicated_ids = pd.Series(ids)[duplicated].nunique()
        raise ValueError(
            f"Detected {duplicated_ids} duplicated HSIDs. "
            "Use group-aware nested CV before running this analysis."
        )

    return X, C, y, ids, protein_cols


def run_one_model(
    model_name: str,
    spec: Dict[str, str],
    data_dir: Path,
    root: Path,
    outer_repeats: int,
    inner_repeats: int,
) -> Dict[str, object]:
    out = root / model_name
    out.mkdir(parents=True, exist_ok=True)

    X, C, y, ids, protein_names = load_model_data(
        data_dir / spec["data_fn"],
        baseline_col=spec["baseline_col"],
        target_col=spec["target_col"],
        covariate_cols=spec["covariate_cols"],
    )
    print(
        f"\n{'=' * 72}\n{model_name}: n={len(y)}, p={X.shape[1]}, "
        f"screen={SCREENING}, select={SELECTION_METRIC}\n"
        f"{'=' * 72}",
        flush=True,
    )

    outer_cv = RepeatedKFold(
        n_splits=OUTER_SPLITS,
        n_repeats=outer_repeats,
        random_state=SEED,
    )

    occurrence_rows: List[Dict[str, object]] = []
    selection_rows: List[Dict[str, object]] = []
    inner_curve_rows: List[pd.DataFrame] = []
    outer_marker_counts: Counter = Counter()

    for outer_no, (train_idx, test_idx) in enumerate(outer_cv.split(X), start=1):
        outer_repeat = (outer_no - 1) // OUTER_SPLITS + 1
        outer_fold = (outer_no - 1) % OUTER_SPLITS + 1

        selection = select_m_and_alpha(
            X_raw=X[train_idx],
            C_raw=C[train_idx],
            y=y[train_idx],
            protein_names=protein_names,
            screening=SCREENING,
            selection_metric=SELECTION_METRIC,
            inner_repeats=inner_repeats,
            seed=SEED + outer_no * 1009,
        )

        base_pred, full_pred, ranking, _ = fit_predict_selected_model(
            X_train_raw=X[train_idx],
            C_train_raw=C[train_idx],
            y_train=y[train_idx],
            X_eval_raw=X[test_idx],
            C_eval_raw=C[test_idx],
            protein_names=protein_names,
            screening=SCREENING,
            selected_m=selection.selected_m,
            selected_alpha=selection.selected_alpha,
            covariate_cols=spec["covariate_cols"],
        )

        selected_markers = ranking.loc[ranking["selected"], "protein"].tolist()
        outer_marker_counts.update(selected_markers)

        for local_i, subject_index in enumerate(test_idx):
            occurrence_rows.append({
                "HSID": ids[subject_index],
                "y": y[subject_index],
                "base_prediction": base_pred[local_i],
                "full_prediction": full_pred[local_i],
                "outer_repeat": outer_repeat,
                "outer_fold": outer_fold,
                "selected_M": selection.selected_m,
                "selected_alpha": selection.selected_alpha,
            })

        selection_rows.append({
            "outer_repeat": outer_repeat,
            "outer_fold": outer_fold,
            "selected_M_1se": selection.selected_m,
            "selected_alpha": selection.selected_alpha,
            "raw_best_M": selection.raw_best_m,
            "raw_best_alpha": selection.raw_best_alpha,
            "threshold_1se": selection.threshold_1se,
        })

        diag = selection.diagnostics.copy()
        diag.insert(0, "outer_fold", outer_fold)
        diag.insert(0, "outer_repeat", outer_repeat)
        inner_curve_rows.append(diag)

        if outer_no % 25 == 0 or outer_no == outer_repeats * OUTER_SPLITS:
            recent = [r["selected_M_1se"] for r in selection_rows]
            print(
                f"  outer {outer_no:3d}/{outer_repeats * OUTER_SPLITS}: "
                f"current M={selection.selected_m}, mode M={Counter(recent).most_common(1)[0][0]}",
                flush=True,
            )

    occurrences = pd.DataFrame(occurrence_rows)
    occurrences.to_csv(out / "outer_oof_occurrences.csv", index=False)

    # Every repeat gives one complete OOF prediction per subject.
    repeat_performance_rows = []
    for repeat_id, repeat_df in occurrences.groupby("outer_repeat"):
        base_metrics = metric_dict(
            repeat_df["y"].to_numpy(), repeat_df["base_prediction"].to_numpy()
        )
        full_metrics = metric_dict(
            repeat_df["y"].to_numpy(), repeat_df["full_prediction"].to_numpy()
        )
        row: Dict[str, object] = {"outer_repeat": int(repeat_id)}
        for metric in base_metrics:
            row[f"base_{metric}"] = base_metrics[metric]
            row[f"full_{metric}"] = full_metrics[metric]
        repeat_performance_rows.append(row)
    repeat_performance = pd.DataFrame(repeat_performance_rows)
    repeat_performance.to_csv(out / "performance_by_outer_repeat.csv", index=False)

    # Repeated-CV ensemble summary: average each subject's 100 OOF predictions.
    subject_oof = (
        occurrences.groupby("HSID", as_index=False)
        .agg(
            y=("y", "first"),
            base_prediction=("base_prediction", "mean"),
            full_prediction=("full_prediction", "mean"),
        )
    )
    subject_oof.to_csv(out / "subject_averaged_oof_predictions.csv", index=False)
    performance = summarize_performance(
        subject_oof["y"].to_numpy(),
        subject_oof["base_prediction"].to_numpy(),
        subject_oof["full_prediction"].to_numpy(),
    )
    performance.to_csv(out / "performance_comparison.csv", index=False)

    selections = pd.DataFrame(selection_rows)
    selections.to_csv(out / "selected_hyperparameters_by_outer_fold.csv", index=False)
    pd.concat(inner_curve_rows, ignore_index=True).to_csv(
        out / "inner_M_curves_by_outer_fold.csv", index=False
    )

    marker_frequency = pd.DataFrame({
        "protein": list(outer_marker_counts.keys()),
        "outer_selection_count": list(outer_marker_counts.values()),
    })
    marker_frequency["outer_selection_frequency"] = (
        marker_frequency["outer_selection_count"]
        / (outer_repeats * OUTER_SPLITS)
    )
    marker_frequency = marker_frequency.sort_values(
        ["outer_selection_frequency", "protein"],
        ascending=[False, True],
        ignore_index=True,
    )
    marker_frequency.to_csv(out / "outer_marker_selection_frequency.csv", index=False)

    # Final M/alpha for the deployable full-data model and final marker list.
    final_selection = select_m_and_alpha(
        X_raw=X,
        C_raw=C,
        y=y,
        protein_names=protein_names,
            screening=SCREENING,
            selection_metric=SELECTION_METRIC,
        inner_repeats=inner_repeats,
        seed=SEED + 999_983,
    )
    final_selection.diagnostics.to_csv(out / "final_full_data_M_curve.csv", index=False)
    plot_selection_curve(
        final_selection.diagnostics,
        out / "final_full_data_M_curve.png",
        title=f"{model_name}: repeated inner-CV 1-SE selection",
    )

    _, _, final_ranking, final_bundle = fit_predict_selected_model(
        X_train_raw=X,
        C_train_raw=C,
        y_train=y,
        X_eval_raw=X,
        C_eval_raw=C,
        protein_names=protein_names,
        screening=SCREENING,
        selected_m=final_selection.selected_m,
        selected_alpha=final_selection.selected_alpha,
        covariate_cols=spec["covariate_cols"],
    )
    final_ranking.to_csv(out / "final_protein_ranking.csv", index=False)
    final_markers = final_ranking.loc[final_ranking["selected"]].copy()
    final_markers.to_csv(out / "final_selected_markers.csv", index=False)

    with open(out / "final_model_bundle.pkl", "wb") as handle:
        pickle.dump(final_bundle, handle)

    m_counts = Counter(selections["selected_M_1se"].astype(int).tolist())
    outer_mode_m = int(m_counts.most_common(1)[0][0])
    m_total = len(selections)
    m_dist = pd.DataFrame({
        "M": sorted(m_counts.keys()),
        "count": [m_counts[m] for m in sorted(m_counts.keys())],
        "fraction": [m_counts[m] / m_total for m in sorted(m_counts.keys())],
    })
    m_dist.to_csv(out / "outer_M_distribution.csv", index=False)

    summary = pd.DataFrame([{
        "model": model_name,
        "M_is_hard_coded": False,
        "final_selected_M_1se": final_selection.selected_m,
        "final_selected_alpha": final_selection.selected_alpha,
        "final_raw_best_M": final_selection.raw_best_m,
        "final_raw_best_alpha": final_selection.raw_best_alpha,
        "outer_M_mode": outer_mode_m,
        "outer_M_median": float(np.median(selections["selected_M_1se"])),
        "screening": SCREENING,
        "selection_metric": SELECTION_METRIC,
        "inner_repeats": inner_repeats,
        "outer_repeats": outer_repeats,
    }])
    summary.to_csv(out / "M_selection_summary.csv", index=False)

    print(
        f"  FINAL data-driven M={final_selection.selected_m}, "
        f"alpha={final_selection.selected_alpha:g}; "
        f"raw-best M={final_selection.raw_best_m}; outer mode M={outer_mode_m}",
        flush=True,
    )

    return {
        "model": model_name,
        "output_dir": out,
        "final_M": final_selection.selected_m,
        "final_alpha": final_selection.selected_alpha,
        "final_markers": final_markers,
        "performance": performance,
    }


def save_cl_marker_overlap(results: Dict[str, Dict[str, object]], root: Path) -> None:
    if "baselineCL" not in results or "deltaCL" not in results:
        return

    baseline = results["baselineCL"]["final_markers"].copy()
    delta = results["deltaCL"]["final_markers"].copy()

    baseline = baseline.rename(columns={
        "rank": "baselineCL_rank",
        "screening_score": "baselineCL_screening_score",
        "abs_screening_score": "baselineCL_abs_screening_score",
    })
    delta = delta.rename(columns={
        "rank": "deltaCL_rank",
        "screening_score": "deltaCL_screening_score",
        "abs_screening_score": "deltaCL_abs_screening_score",
    })

    overlap = baseline.merge(delta, on="protein", how="inner")
    keep_cols = [
        "protein",
        "baselineCL_rank",
        "baselineCL_screening_score",
        "deltaCL_rank",
        "deltaCL_screening_score",
    ]
    overlap = overlap[keep_cols].sort_values(
        ["baselineCL_rank", "deltaCL_rank"], ignore_index=True
    )
    overlap.to_csv(root / "baselineCL_deltaCL_marker_overlap.csv", index=False)

    b_set = set(baseline["protein"])
    d_set = set(delta["protein"])
    union = b_set | d_set
    intersection = b_set & d_set
    pd.DataFrame([{
        "baselineCL_selected_M": results["baselineCL"]["final_M"],
        "deltaCL_selected_M": results["deltaCL"]["final_M"],
        "baselineCL_marker_count": len(b_set),
        "deltaCL_marker_count": len(d_set),
        "overlap_count": len(intersection),
        "jaccard": len(intersection) / len(union) if union else np.nan,
        "overlap_used_for_M_selection": False,
    }]).to_csv(root / "baselineCL_deltaCL_overlap_summary.csv", index=False)


def parse_args() -> argparse.Namespace:
    default_src = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Leakage-safe nested CV with data-driven 1-SE M selection."
    )
    parser.add_argument(
        "--src",
        type=Path,
        default=default_src,
        help="Project directory containing data/. Default: script parent directory.",
    )
    parser.add_argument(
        "--models",
        nargs="+",
        choices=sorted(MODEL_SPECS),
        default=["baselineCL", "deltaCL"],
    )
    parser.add_argument(
        "--outer-repeats", type=int, default=DEFAULT_OUTER_REPEATS
    )
    parser.add_argument(
        "--inner-repeats", type=int, default=DEFAULT_INNER_REPEATS
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.outer_repeats < 1 or args.inner_repeats < 2:
        raise ValueError("outer-repeats must be >=1 and inner-repeats must be >=2.")

    data_dir = args.src / "data"
    root = args.src / "output"
    root.mkdir(parents=True, exist_ok=True)

    results: Dict[str, Dict[str, object]] = {}
    for model_name in args.models:
        results[model_name] = run_one_model(
            model_name=model_name,
            spec=MODEL_SPECS[model_name],
            data_dir=data_dir,
            root=root,
            outer_repeats=args.outer_repeats,
            inner_repeats=args.inner_repeats,
        )

    save_cl_marker_overlap(results, root)
    print(f"\nV4 DONE. Results: {root}", flush=True)


if __name__ == "__main__":
    main()
