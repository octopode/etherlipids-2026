from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd


def shared_pressure_percent_diff_from_predictions(predictions: pd.DataFrame) -> tuple[float, float]:
    block = predictions.loc[
        (predictions["model_id"] == "shared_pressure")
        & (predictions["lipid_guest"].isin(["POPE-DAG", "POPE-AEG"]))
    ].copy()
    dag = block.loc[block["lipid_guest"] == "POPE-DAG"].iloc[0]
    aeg = block.loc[block["lipid_guest"] == "POPE-AEG"].iloc[0]
    k_dag = float(dag["k_c_pred_0bar"])
    k_aeg = float(aeg["k_c_pred_0bar"])
    se_dag = float(dag["k_c_pred_0bar_sem"])
    se_aeg = float(aeg["k_c_pred_0bar_sem"])
    pct = 100.0 * (k_dag - k_aeg) / k_dag
    sem = 100.0 * math.sqrt((se_aeg / k_dag) ** 2 + ((k_aeg * se_dag) / (k_dag**2)) ** 2)
    return pct, sem


def get_softening_reference(
    percent_diff_df: pd.DataFrame,
    branch: str,
    predictions_df: pd.DataFrame | None = None,
) -> tuple[float, float]:
    if branch == "shared_fraction":
        row = percent_diff_df.loc[
            (percent_diff_df["model_id"] == "categorical_shared_fraction")
            & (percent_diff_df["peg_scope"] == "shared_across_15_60")
        ].iloc[0]
        return float(row["percent_diff_kc"]), float(row["percent_diff_sem"])
    if branch == "shared_fraction_pressure_fraction":
        row = percent_diff_df.loc[
            (percent_diff_df["model_id"] == "categorical_shared_fraction_pressure_fraction")
            & (percent_diff_df["peg_scope"] == "shared_across_15_60_at_0bar")
        ].iloc[0]
        return float(row["percent_diff_kc"]), float(row["percent_diff_sem"])
    if branch == "categorical_peg15":
        row = percent_diff_df.loc[
            (percent_diff_df["model_id"] == "categorical_peg")
            & np.isclose(percent_diff_df["peg_pct"], 15.0)
        ].iloc[0]
        return float(row["percent_diff_kc"]), float(row["percent_diff_sem"])
    if branch == "shared_pressure":
        if predictions_df is None:
            predictions_path = Path("results/tables/derived/peg_kc_branch_predictions.tsv")
            predictions_df = pd.read_table(predictions_path)
        return shared_pressure_percent_diff_from_predictions(predictions_df)
    raise ValueError(f"Unsupported branch: {branch}")


def interpolate_metric_with_scenario_sem(
    block: pd.DataFrame,
    metric_prefix: str,
    softening_pct: float,
    softening_pct_sem: float,
) -> dict[str, float]:
    x = block["softening_pct"].to_numpy(dtype=float)
    y = block[f"{metric_prefix}_mean"].to_numpy(dtype=float)
    sd = block[f"{metric_prefix}_sd"].to_numpy(dtype=float)
    mean_at_ref = float(np.interp(softening_pct, x, y))
    conditional_sd = float(np.interp(softening_pct, x, sd))
    if softening_pct_sem > 0:
        y_plus = float(np.interp(min(softening_pct + softening_pct_sem, float(np.max(x))), x, y))
        y_minus = float(np.interp(max(softening_pct - softening_pct_sem, float(np.min(x))), x, y))
        slope = (y_plus - y_minus) / (2.0 * softening_pct_sem)
    else:
        slope = 0.0
    total_sd = float(math.sqrt((conditional_sd**2) + ((slope * softening_pct_sem) ** 2)))
    return {
        "mean": mean_at_ref,
        "conditional_sd": conditional_sd,
        "slope_per_pct": slope,
        "total_sd": total_sd,
        "q025": mean_at_ref - (1.959963984540054 * total_sd),
        "q975": mean_at_ref + (1.959963984540054 * total_sd),
    }
