from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from manuscript_style import parse_identity


TARGET_LIPIDS = ["POPE-DAG", "POPE-AEG", "POPE-DEG", "SOPE-APG", "SOPE-DAG"]
BRANCH_MAP = {
    "shared_fraction_pressure_fraction": ("categorical_shared_fraction_pressure_fraction", None),
}
MEASURED_LIPIDS = ["POPE-DAG", "POPE-AEG"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--heff", required=True)
    parser.add_argument("--kc", required=True)
    parser.add_argument("--fit-output", required=True)
    parser.add_argument("--points-output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    return parser.parse_args()


def weighted_origin_fit(z: np.ndarray, y: np.ndarray, sigma_y: np.ndarray) -> tuple[float, float]:
    weights = 1.0 / np.square(sigma_y)
    denom = np.sum(weights * z * z)
    numer = np.sum(weights * z * y)
    a_hat = numer / denom
    a_se = np.sqrt(1.0 / denom)
    return float(a_hat), float(a_se)


def monte_carlo_fit(
    measured: pd.DataFrame,
    predict_df: pd.DataFrame,
    n_draws: int = 50000,
    seed: int = 20260426,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    x_obs = measured["h_eff_0bar"].to_numpy(dtype=float)
    sx_obs = measured["h_eff_0bar_se"].to_numpy(dtype=float)
    y_obs = measured["k_c_0bar"].to_numpy(dtype=float)
    sy_obs = measured["k_c_0bar_se"].to_numpy(dtype=float)
    weights = 1.0 / np.square(sy_obs)

    x_draws = np.clip(rng.normal(x_obs, sx_obs, size=(n_draws, len(measured))), 1e-6, None)
    y_draws = rng.normal(y_obs, sy_obs, size=(n_draws, len(measured)))
    z_draws = np.square(x_draws)

    numer = np.sum(weights * z_draws * y_draws, axis=1)
    denom = np.sum(weights * np.square(z_draws), axis=1)
    a_draws = numer / denom

    fit_rows = [{
        "a_mc_mean": float(np.mean(a_draws)),
        "a_mc_sd": float(np.std(a_draws, ddof=1)),
        "a_mc_q025": float(np.quantile(a_draws, 0.025)),
        "a_mc_q975": float(np.quantile(a_draws, 0.975)),
    }]

    point_rows = []
    for _, row in predict_df.iterrows():
        x = float(row["h_eff_0bar"])
        sx = float(row["h_eff_0bar_se"])
        x_pred = np.clip(rng.normal(x, sx, size=n_draws), 1e-6, None)
        y_pred_draws = a_draws * np.square(x_pred)
        point_rows.append(
            {
                "lipid_guest": row["lipid_guest"],
                "k_c_pred_mc_mean": float(np.mean(y_pred_draws)),
                "k_c_pred_mc_sd": float(np.std(y_pred_draws, ddof=1)),
                "k_c_pred_mc_q025": float(np.quantile(y_pred_draws, 0.025)),
                "k_c_pred_mc_q975": float(np.quantile(y_pred_draws, 0.975)),
            }
        )
    return pd.DataFrame(fit_rows), pd.DataFrame(point_rows)


def main() -> None:
    args = parse_args()
    heff = pd.read_csv(args.heff, sep="\t")
    kc = pd.read_csv(args.kc, sep="\t")

    if "model_role" in heff.columns:
        heff = heff.loc[heff["model_role"] == "primary"].copy()

    heff = heff.loc[
        (heff["metric"] == "h_eff")
        & (heff["headgroup"] == "PE")
        & np.isclose(heff["ts"], 0.12)
        & heff["lipid_guest"].isin(TARGET_LIPIDS)
    ].copy()
    heff = heff.rename(columns={"pred_mean": "h_eff_0bar", "pred_se": "h_eff_0bar_se"})

    fit_rows: list[dict[str, object]] = []
    point_frames: list[pd.DataFrame] = []

    for branch_label, (model_id, peg_pct) in BRANCH_MAP.items():
        kc_branch = kc.loc[kc["model_id"] == model_id].copy()
        kc_branch = kc_branch.loc[kc_branch["peg_pct"].isna()].copy() if peg_pct is None else kc_branch
        kc_branch = kc_branch.rename(columns={"k_c_pred_0bar": "k_c_0bar", "k_c_pred_0bar_sem": "k_c_0bar_se"})

        branch_points = heff.merge(
            kc_branch[["lipid_guest", "k_c_0bar", "k_c_0bar_se"]],
            on="lipid_guest",
            how="left",
        )
        branch_points["is_measured"] = branch_points["lipid_guest"].isin(MEASURED_LIPIDS)
        measured = branch_points.loc[branch_points["is_measured"]].copy()

        z = np.square(measured["h_eff_0bar"].to_numpy(dtype=float))
        y = measured["k_c_0bar"].to_numpy(dtype=float)
        sy = measured["k_c_0bar_se"].to_numpy(dtype=float)
        a_hat, a_se = weighted_origin_fit(z, y, sy)

        mc_fit_df, mc_points_df = monte_carlo_fit(measured, branch_points)
        predicted = branch_points.merge(mc_points_df, on="lipid_guest", how="left")
        predicted["k_c_fit_pred"] = a_hat * np.square(predicted["h_eff_0bar"])
        predicted["branch"] = branch_label
        predicted["fit_model_id"] = model_id
        predicted["fit_peg_pct"] = peg_pct
        predicted["point_type"] = np.where(predicted["is_measured"], "measured", "predicted")
        predicted["plot_marker"] = np.where(predicted["is_measured"], "o", "s")
        predicted["x_plot"] = predicted["h_eff_0bar"]
        predicted["y_plot"] = np.where(predicted["is_measured"], predicted["k_c_0bar"], predicted["k_c_pred_mc_mean"])
        predicted["yerr_plot"] = np.where(predicted["is_measured"], predicted["k_c_0bar_se"], predicted["k_c_pred_mc_sd"])
        ids = predicted["lipid_guest"].map(parse_identity)
        predicted["plot_category"] = ids.map(lambda x: x.category)
        predicted["backbone"] = ids.map(lambda x: x.backbone)
        predicted["headgroup"] = ids.map(lambda x: x.headgroup)
        predicted["chain_group"] = ids.map(lambda x: x.chain_group)

        fit_rows.append(
            {
                "branch": branch_label,
                "fit_model_id": model_id,
                "fit_peg_pct": peg_pct,
                "temperature_c": float(args.temperature),
                "n_measured_points": int(len(measured)),
                "a_hat": a_hat,
                "a_hat_se": a_se,
                "a_mc_mean": float(mc_fit_df.loc[0, "a_mc_mean"]),
                "a_mc_sd": float(mc_fit_df.loc[0, "a_mc_sd"]),
                "a_mc_q025": float(mc_fit_df.loc[0, "a_mc_q025"]),
                "a_mc_q975": float(mc_fit_df.loc[0, "a_mc_q975"]),
            }
        )
        point_frames.append(predicted)

    fit_df = pd.DataFrame(fit_rows).sort_values("branch")
    points_df = pd.concat(point_frames, ignore_index=True).sort_values(["branch", "plot_category"])

    Path(args.fit_output).parent.mkdir(parents=True, exist_ok=True)
    fit_df.to_csv(args.fit_output, sep="\t", index=False)
    Path(args.points_output).parent.mkdir(parents=True, exist_ok=True)
    points_df.to_csv(args.points_output, sep="\t", index=False)


if __name__ == "__main__":
    main()
