from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

from manuscript_style import parse_identity


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--guest", required=True)
    parser.add_argument("--local-output", required=True)
    parser.add_argument("--global-output", required=True)
    parser.add_argument("--coeff-output", required=True)
    parser.add_argument("--summary-output", required=True)
    return parser.parse_args()


def fit_local_ols(df: pd.DataFrame, metric: str, source: str) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    group_cols = ["samp", "lipid_guest", "frac_guest", "ts", "temp"]
    for keys, grp in df.groupby(group_cols):
        if grp["press"].nunique() < 2:
            continue
        model = sm.OLS(grp[metric], sm.add_constant(grp["press"])).fit()
        pred = model.get_prediction(exog=[[1.0, 0.0]]).summary_frame(alpha=0.05).iloc[0]
        rows.append(
            {
                "source": source,
                "metric": metric,
                "model_type": "local_ols",
                "samp": keys[0],
                "lipid_guest": keys[1],
                "frac_guest": float(keys[2]),
                "ts": float(keys[3]),
                "temp": float(keys[4]),
                "n_points": int(len(grp)),
                "n_press": int(grp["press"].nunique()),
                "slope": float(model.params["press"]),
                "intercept": float(model.params["const"]),
                "pred_press_bar": 0.0,
                "pred_mean": float(pred["mean"]),
                "pred_se": float(pred["mean_se"]),
                "r_squared": float(model.rsquared),
                "ts_sat_all": bool(grp["ts_sat"].all()) if "ts_sat" in grp else None,
            }
        )
    return rows


def add_global_weights(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    counts = (
        df.groupby(["samp", "pdir"], as_index=False)
        .size()
        .rename(columns={"size": "n_rows_dir"})
    )
    n_dirs = (
        counts.groupby("samp", as_index=False)["pdir"]
        .nunique()
        .rename(columns={"pdir": "n_dirs"})
    )
    counts = counts.merge(n_dirs, on="samp", how="left")
    counts["dir_total_weight"] = np.where(counts["n_dirs"] >= 2, 0.5, 1.0)
    counts["global_weight"] = counts["dir_total_weight"] / counts["n_rows_dir"]
    df = df.merge(counts[["samp", "pdir", "global_weight"]], on=["samp", "pdir"], how="left")
    scale = len(df) / df["global_weight"].sum()
    df["global_weight"] = df["global_weight"] * scale
    return df


def pseudo_information_criteria(
    resid_orig: np.ndarray,
    weights: np.ndarray,
    n_params_mean: int,
) -> dict[str, float]:
    n_eff = float(np.sum(weights))
    wrss = float(np.sum(weights * np.square(resid_orig)))
    sigma2 = wrss / n_eff
    ll = -0.5 * n_eff * (np.log(2.0 * np.pi * sigma2) + 1.0)
    k = int(n_params_mean + 1)  # include residual variance
    aic = (2.0 * k) - (2.0 * ll)
    bic = (np.log(n_eff) * k) - (2.0 * ll)
    if n_eff > k + 1:
        aicc = aic + ((2.0 * k * (k + 1)) / (n_eff - k - 1.0))
    else:
        aicc = np.nan
    return {
        "pseudo_loglik_orig": ll,
        "pseudo_aic_orig": aic,
        "pseudo_bic_orig": bic,
        "pseudo_aicc_orig": aicc,
        "weighted_rss_orig": wrss,
        "sigma2_orig": sigma2,
        "n_eff": n_eff,
        "k_total": float(k),
    }


def fit_global_rlm(
    df: pd.DataFrame,
    metric: str,
    formula: str,
    model_variant: str,
    model_role: str,
    response_scale: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]], dict[str, object]]:
    model_df = df.copy()
    model_df["lipid_ts"] = model_df["lipid_guest"] + "__" + model_df["ts"].map(lambda x: f"{x:.3f}")
    y, X = patsy.dmatrices(formula, model_df, return_type="dataframe")

    sqrt_w = np.sqrt(model_df["global_weight"].to_numpy(dtype=float))
    y_fit = y.iloc[:, 0].to_numpy(dtype=float) * sqrt_w
    X_fit = X.to_numpy(dtype=float) * sqrt_w[:, None]

    rlm = sm.RLM(y_fit, X_fit, M=sm.robust.norms.HuberT())
    fit = rlm.fit(cov="H1")
    params = pd.Series(fit.params, index=X.columns)
    cov = pd.DataFrame(fit.cov_params(), index=X.columns, columns=X.columns)

    linear_fitted = X.to_numpy(dtype=float) @ params.to_numpy(dtype=float)
    if response_scale == "log":
        fitted_orig = np.exp(linear_fitted)
        observed_orig = model_df[metric].to_numpy(dtype=float)
    else:
        fitted_orig = linear_fitted
        observed_orig = model_df[metric].to_numpy(dtype=float)
    resid_orig = observed_orig - fitted_orig

    pred_rows: list[dict[str, object]] = []
    coeff_rows: list[dict[str, object]] = []
    combos = model_df[["lipid_guest", "ts", "lipid_ts"]].drop_duplicates().sort_values(["lipid_guest", "ts"])
    for _, combo in combos.iterrows():
        x0 = pd.DataFrame({"lipid_ts": [combo["lipid_ts"]], "press": [0.0]})
        x0_mat = patsy.dmatrix(formula.split("~", 1)[1], x0, return_type="dataframe")
        x0_mat = x0_mat.reindex(columns=X.columns, fill_value=0.0)
        mean_lin = float(np.dot(x0_mat.iloc[0], params))
        se_lin = float(np.sqrt(np.dot(x0_mat.iloc[0], np.dot(cov, x0_mat.iloc[0]))))
        if response_scale == "log":
            pred_mean = float(np.exp(mean_lin))
            pred_se = float(np.exp(mean_lin) * se_lin)
        else:
            pred_mean = mean_lin
            pred_se = se_lin
        pred_rows.append(
            {
                "metric": metric,
                "model_type": "global_rlm",
                "model_variant": model_variant,
                "model_role": model_role,
                "response_scale": response_scale,
                "lipid_guest": combo["lipid_guest"],
                "ts": float(combo["ts"]),
                "pred_press_bar": 0.0,
                "pred_mean": pred_mean,
                "pred_se": pred_se,
                "n_points": int((model_df["lipid_ts"] == combo["lipid_ts"]).sum()),
                "scale": float(fit.scale),
            }
        )

    for idx, column in enumerate(X.columns):
        coeff_rows.append(
            {
                "metric": metric,
                "model_type": "global_rlm",
                "model_variant": model_variant,
                "model_role": model_role,
                "response_scale": response_scale,
                "term": column,
                "estimate": float(params.iloc[idx]),
                "std_error": float(np.sqrt(cov.iloc[idx, idx])),
                "model_formula": formula,
                "n_rows": int(len(model_df)),
            }
        )
    for obs, fit_val, res in zip(model_df.itertuples(index=False), fitted_orig, resid_orig):
        coeff_rows.append(
            {
                "metric": metric,
                "model_type": "global_rlm",
                "model_variant": model_variant,
                "model_role": model_role,
                "response_scale": response_scale,
                "term": "__diag__",
                "estimate": float(fit_val),
                "std_error": float(res),
                "model_formula": formula,
                "n_rows": int(len(model_df)),
                "lipid_guest": obs.lipid_guest,
                "ts": float(obs.ts),
                "press": float(obs.press),
                "samp": obs.samp,
                "pdir": obs.pdir,
                "global_weight": float(obs.global_weight),
            }
        )

    summary_row = {
        "metric": metric,
        "model_type": "global_rlm",
        "model_variant": model_variant,
        "model_role": model_role,
        "response_scale": response_scale,
        "model_formula": formula,
        "n_rows": int(len(model_df)),
        "n_params": int(len(params)),
        "scale": float(fit.scale),
        "mean_abs_resid": float(np.mean(np.abs(resid_orig))),
        "rmse": float(np.sqrt(np.mean(np.square(resid_orig)))),
        "weighted_rmse": float(np.sqrt(np.average(np.square(resid_orig), weights=model_df["global_weight"]))),
    }
    summary_row.update(
        pseudo_information_criteria(
            resid_orig=resid_orig,
            weights=model_df["global_weight"].to_numpy(dtype=float),
            n_params_mean=len(params),
        )
    )
    return pred_rows, coeff_rows, summary_row


def main() -> None:
    args = parse_args()
    central = pd.read_csv(args.central, sep="\t")
    guest = pd.read_csv(args.guest, sep="\t")
    central["is_pure"] = (central["frac_guest"] == 0.0) | (central["frac_guest"] == 1.0)

    local_rows = []
    for metric in ["c", "h_eff"]:
        local_rows.extend(fit_local_ols(central, metric=metric, source="central"))
    local_rows.extend(fit_local_ols(guest, metric="c_guest", source="guest"))
    local_df = pd.DataFrame(local_rows)

    global_source = add_global_weights(central[(central["temp"] == 75) & (central["is_pure"])].copy())
    c_source = global_source.loc[~((global_source["samp"] == "JWM0067") & (global_source["press"] > 1500.0))].copy()

    model_specs = [
        {
            "metric": "c",
            "data": c_source,
            "formula": "c ~ C(lipid_ts) + press + 0",
            "model_variant": "masked_weighted_linear",
            "model_role": "primary",
            "response_scale": "identity",
        },
        {
            "metric": "h_eff",
            "data": global_source,
            "formula": "h_eff ~ C(lipid_ts) + press + 0",
            "model_variant": "weighted_linear",
            "model_role": "comparison",
            "response_scale": "identity",
        },
        {
            "metric": "h_eff",
            "data": global_source,
            "formula": "h_eff ~ C(lipid_ts) + press + I(press**2) + 0",
            "model_variant": "weighted_quadratic",
            "model_role": "comparison",
            "response_scale": "identity",
        },
        {
            "metric": "h_eff",
            "data": global_source,
            "formula": "np.log(h_eff) ~ C(lipid_ts) + press + I(press**2) + 0",
            "model_variant": "log_weighted_quadratic",
            "model_role": "primary",
            "response_scale": "log",
        },
        {
            "metric": "h_eff",
            "data": global_source,
            "formula": "h_eff ~ C(lipid_ts) + C(lipid_ts):press + 0",
            "model_variant": "lipid_specific_linear",
            "model_role": "comparison",
            "response_scale": "identity",
        },
    ]

    global_pred_rows = []
    global_coeff_rows = []
    summary_rows = []
    for spec in model_specs:
        preds, coeffs, summary = fit_global_rlm(
            spec["data"],
            metric=spec["metric"],
            formula=spec["formula"],
            model_variant=spec["model_variant"],
            model_role=spec["model_role"],
            response_scale=spec["response_scale"],
        )
        global_pred_rows.extend(preds)
        global_coeff_rows.extend(coeffs)
        summary_rows.append(summary)

    global_pred_df = pd.DataFrame(global_pred_rows)
    global_coeff_df = pd.DataFrame(global_coeff_rows)
    global_summary_df = pd.DataFrame(summary_rows)

    for frame in [local_df, global_pred_df]:
        if "lipid_guest" in frame.columns:
            ids = frame["lipid_guest"].map(parse_identity)
            frame["plot_category"] = [x.category for x in ids]
            frame["backbone"] = [x.backbone for x in ids]
            frame["headgroup"] = [x.headgroup for x in ids]
            frame["chain_group"] = [x.chain_group for x in ids]

    Path(args.local_output).parent.mkdir(parents=True, exist_ok=True)
    local_df.to_csv(args.local_output, sep="\t", index=False)
    Path(args.global_output).parent.mkdir(parents=True, exist_ok=True)
    global_pred_df.to_csv(args.global_output, sep="\t", index=False)
    Path(args.coeff_output).parent.mkdir(parents=True, exist_ok=True)
    global_coeff_df.to_csv(args.coeff_output, sep="\t", index=False)
    Path(args.summary_output).parent.mkdir(parents=True, exist_ok=True)
    global_summary_df.to_csv(args.summary_output, sep="\t", index=False)


if __name__ == "__main__":
    main()
