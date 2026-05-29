from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import least_squares

from manuscript_style import parse_identity


ERG_PER_KBT = 1.380649e-16
LIPIDS = ["POPE-DAG", "POPE-AEG"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--coeffs-output", required=True)
    parser.add_argument("--predictions-output", required=True)
    parser.add_argument("--rowwise-output", required=True)
    parser.add_argument("--percent-diff-output", required=True)
    parser.add_argument("--kbt-temperature", required=True, type=float)
    return parser.parse_args()


def erg_per_kbt(temp_c: float) -> float:
    return ERG_PER_KBT * (temp_c + 273.15)


def normal_sf(z: float) -> float:
    return max(0.5 * math.erfc(z / math.sqrt(2.0)), np.finfo(float).tiny)


def weighted_rsquared(y: np.ndarray, yhat: np.ndarray, weights: np.ndarray) -> float:
    sse = float(np.sum(weights * (y - yhat) ** 2))
    sst0 = float(np.sum(weights * y**2))
    if sst0 <= 0:
        return math.nan
    return 1.0 - (sse / sst0)


def rms(x: pd.Series) -> float:
    values = x.to_numpy(dtype=float)
    if len(values) == 0:
        return math.nan
    return float(np.sqrt(np.mean(values**2)))


def compute_ic(llf: float, n_obs: int, n_params: int) -> dict[str, float]:
    aic = (2.0 * n_params) - (2.0 * llf)
    bic = (math.log(n_obs) * n_params) - (2.0 * llf)
    if n_obs > n_params + 1:
        aicc = aic + ((2.0 * n_params * (n_params + 1)) / (n_obs - n_params - 1))
    else:
        aicc = math.nan
    return {"aic": aic, "bic": bic, "aicc": aicc}


def fit_model(block: pd.DataFrame, columns: list[str]) -> sm.regression.linear_model.RegressionResultsWrapper:
    X = block[columns]
    y = block["osmop_dyn_cm2"].to_numpy(dtype=float)
    weights = block["wls_weight"].to_numpy(dtype=float)
    return sm.WLS(y, X, weights=weights).fit()


def weighted_loglik(resid: np.ndarray, n_obs: int) -> float:
    rss = float(np.sum(resid**2))
    sigma2 = max(rss / max(n_obs, 1), np.finfo(float).tiny)
    return float(-0.5 * n_obs * (math.log(2.0 * math.pi * sigma2) + 1.0))


def summarize_model(
    model_id: str,
    fit: sm.regression.linear_model.RegressionResultsWrapper,
    block: pd.DataFrame,
    n_obs: int | None = None,
    n_params: int | None = None,
    llf: float | None = None,
) -> dict[str, object]:
    resid = block["osmop_dyn_cm2"] - block["osmop_fitted_dyn_cm2"]
    n_obs = int(len(block)) if n_obs is None else int(n_obs)
    n_params = int(len(fit.params)) if n_params is None else int(n_params)
    llf = float(fit.llf) if llf is None else float(llf)
    ic = compute_ic(llf=llf, n_obs=n_obs, n_params=n_params)
    return {
        "model_id": model_id,
        "n_points": n_obs,
        "n_params": n_params,
        "log_likelihood": llf,
        "weighted_r_squared": weighted_rsquared(
            block["osmop_dyn_cm2"].to_numpy(dtype=float),
            block["osmop_fitted_dyn_cm2"].to_numpy(dtype=float),
            block["wls_weight"].to_numpy(dtype=float),
        ),
        "aic": ic["aic"],
        "bic": ic["bic"],
        "aicc": ic["aicc"],
        "rmse_dyn_cm2": rms(resid),
        "rmse_15_dyn_cm2": rms(resid.loc[block["pct_peg"] == 15]),
        "rmse_60_dyn_cm2": rms(resid.loc[block["pct_peg"] == 60]),
        "rmse_dag_dyn_cm2": rms(resid.loc[block["lipid_guest"] == "POPE-DAG"]),
        "rmse_aeg_dyn_cm2": rms(resid.loc[block["lipid_guest"] == "POPE-AEG"]),
    }


def coefficient_rows(model_id: str, fit, erg_kbt: float) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for term in fit.params.index:
        unit_kind = "kbt_per_bar" if "press" in term else "model_term"
        rows.append(
            {
                "model_id": model_id,
                "term": term,
                "estimate_erg": float(fit.params[term]),
                "std_error_erg": float(fit.bse[term]),
                "estimate_kbt": float(fit.params[term] / erg_kbt),
                "std_error_kbt": float(fit.bse[term] / erg_kbt),
                "unit_kind": unit_kind,
            }
        )
    return rows


def piecewise_coefficient_rows(
    model_id: str,
    fit,
    erg_kbt: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for peg_pct in (15, 60):
        for base_term in ("g_POPE-AEG", "g_POPE-DAG", "g_press"):
            term = f"{base_term}__peg{peg_pct}"
            unit_kind = "kbt_per_bar" if base_term == "g_press" else "model_term"
            rows.append(
                {
                    "model_id": model_id,
                    "term": term,
                    "estimate_erg": float(fit.params[term]),
                    "std_error_erg": float(fit.bse[term]),
                    "estimate_kbt": float(fit.params[term] / erg_kbt),
                    "std_error_kbt": float(fit.bse[term] / erg_kbt),
                    "unit_kind": unit_kind,
                    "peg_pct": peg_pct,
                }
            )
    return rows


def prediction_rows_shared(
    model_id: str,
    fit,
    erg_kbt: float,
    peg_pct: float | None = None,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    cov = fit.cov_params()
    for lipid in LIPIDS:
        coef = f"g_{lipid}"
        ids = parse_identity(lipid)
        pred_erg = float(fit.params[coef])
        sem_erg = math.sqrt(max(float(cov.loc[coef, coef]), 0.0))
        rows.append(
            {
                "model_id": model_id,
                "lipid_guest": lipid,
                "peg_pct": peg_pct,
                "pred_press_bar": 0.0,
                "k_c_pred_0bar": pred_erg / erg_kbt,
                "k_c_pred_0bar_sem": sem_erg / erg_kbt,
                "plot_category": ids.category,
                "backbone": ids.backbone,
                "headgroup": ids.headgroup,
                "chain_group": ids.chain_group,
            }
        )
    return rows


def prediction_rows_piecewise(model_id: str, fit, erg_kbt: float) -> list[dict[str, object]]:
    rows = []
    for peg_pct in (15.0, 60.0):
        cov = fit.cov_params()
        for lipid in LIPIDS:
            coef = f"g_{lipid}__peg{int(peg_pct)}"
            ids = parse_identity(lipid)
            pred_erg = float(fit.params[coef])
            sem_erg = math.sqrt(max(float(cov.loc[coef, coef]), 0.0))
            rows.append(
                {
                    "model_id": model_id,
                    "lipid_guest": lipid,
                    "peg_pct": peg_pct,
                    "pred_press_bar": 0.0,
                    "k_c_pred_0bar": pred_erg / erg_kbt,
                    "k_c_pred_0bar_sem": sem_erg / erg_kbt,
                    "plot_category": ids.category,
                    "backbone": ids.backbone,
                    "headgroup": ids.headgroup,
                    "chain_group": ids.chain_group,
                }
            )
    return rows


def prediction_rows_peg_interaction(model_id: str, fit, erg_kbt: float) -> list[dict[str, object]]:
    rows = prediction_rows_shared(model_id, fit, erg_kbt, peg_pct=15.0)
    cov = fit.cov_params()
    for lipid in LIPIDS:
        ids = parse_identity(lipid)
        coef = f"g_{lipid}"
        pred_erg = float(fit.params[coef] + fit.params["g_peg60"])
        var = float(cov.loc[coef, coef] + cov.loc["g_peg60", "g_peg60"] + 2.0 * cov.loc[coef, "g_peg60"])
        rows.append(
            {
                "model_id": model_id,
                "lipid_guest": lipid,
                "peg_pct": 60.0,
                "pred_press_bar": 0.0,
                "k_c_pred_0bar": pred_erg / erg_kbt,
                "k_c_pred_0bar_sem": math.sqrt(max(var, 0.0)) / erg_kbt,
                "plot_category": ids.category,
                "backbone": ids.backbone,
                "headgroup": ids.headgroup,
                "chain_group": ids.chain_group,
            }
        )
    return rows


def fit_shared_fraction_model(
    block: pd.DataFrame,
    categorical_fit: sm.regression.linear_model.RegressionResultsWrapper,
    erg_kbt: float,
    *,
    fixed_pressure: bool,
) -> dict[str, object]:
    g = block["g_cm3_inv"].to_numpy(dtype=float)
    press = block["press"].to_numpy(dtype=float)
    y = block["osmop_dyn_cm2"].to_numpy(dtype=float)
    sqrt_w = np.sqrt(block["wls_weight"].to_numpy(dtype=float))
    is_peg60 = np.isclose(block["pct_peg"].to_numpy(dtype=float), 60.0)
    is_aeg = block["lipid_guest"].to_numpy(dtype=str) == "POPE-AEG"

    a15_init_erg = float(categorical_fit.params["g_POPE-DAG__peg15"])
    a60_init_erg = float(categorical_fit.params["g_POPE-DAG__peg60"])
    q15 = float(categorical_fit.params["g_POPE-AEG__peg15"] / max(a15_init_erg, np.finfo(float).tiny))
    q60 = float(categorical_fit.params["g_POPE-AEG__peg60"] / max(a60_init_erg, np.finfo(float).tiny))
    q_init = 0.5 * (q15 + q60)
    a15_init = a15_init_erg / erg_kbt
    a60_init = a60_init_erg / erg_kbt
    s15_init = float(categorical_fit.params["g_press__peg15"] / erg_kbt)
    s60_init = float(categorical_fit.params["g_press__peg60"] / erg_kbt)
    if fixed_pressure:
        s_init = 0.5 * (s15_init + s60_init)
        x0 = np.array([a15_init, a60_init, q_init, s_init], dtype=float)
        lower = [0.0, 0.0, 0.0, -np.inf]
        upper = [np.inf, np.inf, np.inf, np.inf]
    else:
        x0 = np.array([a15_init, a60_init, q_init, s15_init, s60_init], dtype=float)
        lower = [0.0, 0.0, 0.0, -np.inf, -np.inf]
        upper = [np.inf, np.inf, np.inf, np.inf, np.inf]

    def predict(params: np.ndarray) -> np.ndarray:
        if fixed_pressure:
            a15_kbt, a60_kbt, q, s_shared_kbt = params
            s15_kbt = s_shared_kbt
            s60_kbt = s_shared_kbt
        else:
            a15_kbt, a60_kbt, q, s15_kbt, s60_kbt = params
        a15 = a15_kbt * erg_kbt
        a60 = a60_kbt * erg_kbt
        s15 = s15_kbt * erg_kbt
        s60 = s60_kbt * erg_kbt
        a = np.where(is_peg60, a60, a15)
        s = np.where(is_peg60, s60, s15)
        lipid_factor = np.where(is_aeg, q, 1.0)
        return (g * a * lipid_factor) + (g * press * s)

    def residuals(params: np.ndarray) -> np.ndarray:
        return sqrt_w * (y - predict(params))

    fit = least_squares(
        residuals,
        x0=x0,
        bounds=(lower, upper),
        method="trf",
    )
    params = fit.x
    resid = residuals(params)
    jac = fit.jac
    n_obs = len(y)
    n_params = len(params)
    rss = float(np.sum(resid**2))
    sigma2 = rss / max(n_obs - n_params, 1)
    jtj_inv = np.linalg.pinv(jac.T @ jac)
    cov = sigma2 * jtj_inv
    if fixed_pressure:
        param_names = ["g_POPE-DAG__peg15", "g_POPE-DAG__peg60", "q_shared", "g_press_shared"]
        scales = np.array([erg_kbt, erg_kbt, 1.0, erg_kbt], dtype=float)
    else:
        param_names = ["g_POPE-DAG__peg15", "g_POPE-DAG__peg60", "q_shared", "g_press__peg15", "g_press__peg60"]
        scales = np.array([erg_kbt, erg_kbt, 1.0, erg_kbt, erg_kbt], dtype=float)
    params_out = params * scales
    cov_out = (np.diag(scales) @ cov @ np.diag(scales))
    return {
        "params": pd.Series(
            params_out,
            index=param_names,
            dtype=float,
        ),
        "cov": pd.DataFrame(
            cov_out,
            index=param_names,
            columns=param_names,
            dtype=float,
        ),
        "yhat": predict(params),
        "weighted_resid": resid,
        "llf": weighted_loglik(resid, n_obs),
        "n_obs": n_obs,
        "n_params": n_params,
    }


def fit_shared_fraction_pressure_fraction_model(
    block: pd.DataFrame,
    categorical_fit: sm.regression.linear_model.RegressionResultsWrapper,
    erg_kbt: float,
) -> dict[str, object]:
    g = block["g_cm3_inv"].to_numpy(dtype=float)
    press = block["press"].to_numpy(dtype=float)
    y = block["osmop_dyn_cm2"].to_numpy(dtype=float)
    sqrt_w = np.sqrt(block["wls_weight"].to_numpy(dtype=float))
    is_peg60 = np.isclose(block["pct_peg"].to_numpy(dtype=float), 60.0)
    is_aeg = block["lipid_guest"].to_numpy(dtype=str) == "POPE-AEG"

    a15_init_erg = float(categorical_fit.params["g_POPE-DAG__peg15"])
    a60_init_erg = float(categorical_fit.params["g_POPE-DAG__peg60"])
    q15 = float(categorical_fit.params["g_POPE-AEG__peg15"] / max(a15_init_erg, np.finfo(float).tiny))
    q60 = float(categorical_fit.params["g_POPE-AEG__peg60"] / max(a60_init_erg, np.finfo(float).tiny))
    q_init = 0.5 * (q15 + q60)
    q_press_init = 0.0
    a15_init = a15_init_erg / erg_kbt
    a60_init = a60_init_erg / erg_kbt
    s15_init = float(categorical_fit.params["g_press__peg15"] / erg_kbt)
    s60_init = float(categorical_fit.params["g_press__peg60"] / erg_kbt)
    x0 = np.array([a15_init, a60_init, q_init, q_press_init, s15_init, s60_init], dtype=float)

    def predict(params: np.ndarray) -> np.ndarray:
        a15_kbt, a60_kbt, q0, q_press, s15_kbt, s60_kbt = params
        a15 = a15_kbt * erg_kbt
        a60 = a60_kbt * erg_kbt
        s15 = s15_kbt * erg_kbt
        s60 = s60_kbt * erg_kbt
        a = np.where(is_peg60, a60, a15)
        s = np.where(is_peg60, s60, s15)
        dag_k = a + (s * press)
        q = q0 + (q_press * press)
        aeg_k = q * dag_k
        k_eff = np.where(is_aeg, aeg_k, dag_k)
        return g * k_eff

    def residuals(params: np.ndarray) -> np.ndarray:
        return sqrt_w * (y - predict(params))

    fit = least_squares(
        residuals,
        x0=x0,
        bounds=([0.0, 0.0, 0.0, -np.inf, -np.inf, -np.inf], [np.inf, np.inf, np.inf, np.inf, np.inf, np.inf]),
        method="trf",
    )
    params = fit.x
    resid = residuals(params)
    jac = fit.jac
    n_obs = len(y)
    n_params = len(params)
    rss = float(np.sum(resid**2))
    sigma2 = rss / max(n_obs - n_params, 1)
    jtj_inv = np.linalg.pinv(jac.T @ jac)
    cov = sigma2 * jtj_inv
    param_names = [
        "g_POPE-DAG__peg15",
        "g_POPE-DAG__peg60",
        "q_shared",
        "q_press_shared",
        "g_press__peg15",
        "g_press__peg60",
    ]
    scales = np.array([erg_kbt, erg_kbt, 1.0, 1.0, erg_kbt, erg_kbt], dtype=float)
    params_out = params * scales
    cov_out = (np.diag(scales) @ cov @ np.diag(scales))
    return {
        "params": pd.Series(params_out, index=param_names, dtype=float),
        "cov": pd.DataFrame(cov_out, index=param_names, columns=param_names, dtype=float),
        "yhat": predict(params),
        "weighted_resid": resid,
        "llf": weighted_loglik(resid, n_obs),
        "n_obs": n_obs,
        "n_params": n_params,
    }


def summarize_custom_model(model_id: str, block: pd.DataFrame, yhat: np.ndarray, llf: float, n_params: int) -> dict[str, object]:
    model_block = block.copy()
    model_block["osmop_fitted_dyn_cm2"] = yhat
    model_block["osmop_resid_dyn_cm2"] = model_block["osmop_dyn_cm2"] - model_block["osmop_fitted_dyn_cm2"]
    return summarize_model(
        model_id=model_id,
        fit=type("FitStub", (), {"params": pd.Series(index=range(n_params), dtype=float), "llf": llf})(),
        block=model_block,
        n_obs=len(model_block),
        n_params=n_params,
        llf=llf,
    )


def shared_fraction_coefficient_rows(model_id: str, shared_fraction_fit: dict[str, object], erg_kbt: float) -> list[dict[str, object]]:
    params = shared_fraction_fit["params"]
    cov = shared_fraction_fit["cov"]
    rows: list[dict[str, object]] = []
    for peg_pct in (15, 60):
        for base_term in ("g_POPE-DAG",):
            term = f"{base_term}__peg{peg_pct}"
            unit_kind = "kbt_per_bar" if base_term == "g_press" else "model_term"
            rows.append(
                {
                    "model_id": model_id,
                    "term": term,
                    "estimate_erg": float(params[term]),
                    "std_error_erg": math.sqrt(max(float(cov.loc[term, term]), 0.0)),
                    "estimate_kbt": float(params[term] / erg_kbt),
                    "std_error_kbt": math.sqrt(max(float(cov.loc[term, term]), 0.0)) / erg_kbt,
                    "unit_kind": unit_kind,
                    "peg_pct": peg_pct,
                }
            )
    if "g_press_shared" in params.index:
        rows.append(
            {
                "model_id": model_id,
                "term": "g_press_shared",
                "estimate_erg": float(params["g_press_shared"]),
                "std_error_erg": math.sqrt(max(float(cov.loc["g_press_shared", "g_press_shared"]), 0.0)),
                "estimate_kbt": float(params["g_press_shared"] / erg_kbt),
                "std_error_kbt": math.sqrt(max(float(cov.loc["g_press_shared", "g_press_shared"]), 0.0)) / erg_kbt,
                "unit_kind": "kbt_per_bar",
                "peg_pct": math.nan,
            }
        )
    else:
        for peg_pct in (15, 60):
            term = f"g_press__peg{peg_pct}"
            rows.append(
                {
                    "model_id": model_id,
                    "term": term,
                    "estimate_erg": float(params[term]),
                    "std_error_erg": math.sqrt(max(float(cov.loc[term, term]), 0.0)),
                    "estimate_kbt": float(params[term] / erg_kbt),
                    "std_error_kbt": math.sqrt(max(float(cov.loc[term, term]), 0.0)) / erg_kbt,
                    "unit_kind": "kbt_per_bar",
                    "peg_pct": peg_pct,
                }
            )
    q_term = "q_shared"
    rows.append(
        {
            "model_id": model_id,
            "term": q_term,
            "estimate_erg": float(params[q_term]),
            "std_error_erg": math.sqrt(max(float(cov.loc[q_term, q_term]), 0.0)),
            "estimate_kbt": float(params[q_term]),
            "std_error_kbt": math.sqrt(max(float(cov.loc[q_term, q_term]), 0.0)),
            "unit_kind": "fraction",
        }
    )
    if "q_press_shared" in params.index:
        rows.append(
            {
                "model_id": model_id,
                "term": "q_press_shared",
                "estimate_erg": float(params["q_press_shared"]),
                "std_error_erg": math.sqrt(max(float(cov.loc["q_press_shared", "q_press_shared"]), 0.0)),
                "estimate_kbt": float(params["q_press_shared"]),
                "std_error_kbt": math.sqrt(max(float(cov.loc["q_press_shared", "q_press_shared"]), 0.0)),
                "unit_kind": "fraction_per_bar",
                "peg_pct": math.nan,
            }
        )
    return rows


def shared_fraction_prediction_rows(model_id: str, shared_fraction_fit: dict[str, object], erg_kbt: float) -> list[dict[str, object]]:
    params = shared_fraction_fit["params"]
    cov = shared_fraction_fit["cov"]
    q = float(params["q_shared"])
    rows: list[dict[str, object]] = []

    for peg_pct in (15.0, 60.0):
        dag_term = f"g_POPE-DAG__peg{int(peg_pct)}"
        dag_val = float(params[dag_term])
        dag_var = float(cov.loc[dag_term, dag_term])
        aeg_val = dag_val * q
        aeg_grad = np.array([q, dag_val], dtype=float)
        aeg_cov = cov.loc[[dag_term, "q_shared"], [dag_term, "q_shared"]].to_numpy(dtype=float)
        aeg_var = float(aeg_grad.T @ aeg_cov @ aeg_grad)
        for lipid, val, var in [
            ("POPE-DAG", dag_val, dag_var),
            ("POPE-AEG", aeg_val, aeg_var),
        ]:
            ids = parse_identity(lipid)
            rows.append(
                {
                    "model_id": model_id,
                    "lipid_guest": lipid,
                    "peg_pct": peg_pct,
                    "pred_press_bar": 0.0,
                    "k_c_pred_0bar": val / erg_kbt,
                    "k_c_pred_0bar_sem": math.sqrt(max(var, 0.0)) / erg_kbt,
                    "plot_category": ids.category,
                    "backbone": ids.backbone,
                    "headgroup": ids.headgroup,
                    "chain_group": ids.chain_group,
                }
            )

    dag_terms = ["g_POPE-DAG__peg15", "g_POPE-DAG__peg60"]
    dag_cov = cov.loc[dag_terms, dag_terms].to_numpy(dtype=float)
    ones = np.ones(2, dtype=float)
    dag_weights = np.linalg.pinv(dag_cov) @ ones
    dag_weights = dag_weights / np.sum(dag_weights)
    dag_pool = float(dag_weights @ params[dag_terms].to_numpy(dtype=float))
    dag_pool_var = float(dag_weights @ dag_cov @ dag_weights)
    aeg_pool = dag_pool * q
    pooled_cov = cov.loc[["g_POPE-DAG__peg15", "g_POPE-DAG__peg60", "q_shared"], ["g_POPE-DAG__peg15", "g_POPE-DAG__peg60", "q_shared"]].to_numpy(dtype=float)
    aeg_pool_grad = np.array([dag_weights[0] * q, dag_weights[1] * q, dag_pool], dtype=float)
    aeg_pool_var = float(aeg_pool_grad.T @ pooled_cov @ aeg_pool_grad)
    for lipid, val, var in [
        ("POPE-DAG", dag_pool, dag_pool_var),
        ("POPE-AEG", aeg_pool, aeg_pool_var),
    ]:
        ids = parse_identity(lipid)
        rows.append(
            {
                "model_id": model_id,
                "lipid_guest": lipid,
                "peg_pct": math.nan,
                "pred_press_bar": 0.0,
                "k_c_pred_0bar": val / erg_kbt,
                "k_c_pred_0bar_sem": math.sqrt(max(var, 0.0)) / erg_kbt,
                "plot_category": ids.category,
                "backbone": ids.backbone,
                "headgroup": ids.headgroup,
                "chain_group": ids.chain_group,
                "aggregation_method": "gls_pooled_across_peg_levels_with_shared_fraction",
            }
        )
    return rows


def shared_fraction_percent_diff_rows(model_id: str, shared_fraction_fit: dict[str, object]) -> list[dict[str, object]]:
    params = shared_fraction_fit["params"]
    cov = shared_fraction_fit["cov"]
    q = float(params["q_shared"])
    se_q = math.sqrt(max(float(cov.loc["q_shared", "q_shared"]), 0.0))
    pct = 100.0 * (1.0 - q)
    sem = 100.0 * se_q
    z = pct / sem if sem > 0 else math.inf
    rows = [
        {
            "model_id": model_id,
            "peg_scope": "shared_across_15_60",
            "k_c_dag_erg": math.nan,
            "k_c_aeg_erg": math.nan,
            "percent_diff_kc": pct,
            "percent_diff_sem": sem,
            "z_score": z,
            "p_value_gt0": normal_sf(z),
            "comparison_definition": "100*(k_c,DAG-k_c,AEG)/k_c,DAG",
            "interpretation": "positive means AEG has lower k_c than DAG",
            "peg_pct": math.nan,
            "pooling_method": "single_shared_fraction_parameter",
        }
    ]
    return rows


def shared_fraction_pressure_fraction_percent_diff_rows(model_id: str, shared_fraction_fit: dict[str, object]) -> list[dict[str, object]]:
    params = shared_fraction_fit["params"]
    cov = shared_fraction_fit["cov"]
    q = float(params["q_shared"])
    se_q = math.sqrt(max(float(cov.loc["q_shared", "q_shared"]), 0.0))
    pct = 100.0 * (1.0 - q)
    sem = 100.0 * se_q
    z = pct / sem if sem > 0 else math.inf
    q_press = float(params["q_press_shared"])
    q_press_se = math.sqrt(max(float(cov.loc["q_press_shared", "q_press_shared"]), 0.0))
    return [
        {
            "model_id": model_id,
            "peg_scope": "shared_across_15_60_at_0bar",
            "k_c_dag_erg": math.nan,
            "k_c_aeg_erg": math.nan,
            "percent_diff_kc": pct,
            "percent_diff_sem": sem,
            "z_score": z,
            "p_value_gt0": normal_sf(z),
            "comparison_definition": "100*(k_c,DAG-k_c,AEG)/k_c,DAG",
            "interpretation": "positive means AEG has lower k_c than DAG",
            "peg_pct": math.nan,
            "pooling_method": "single_shared_fraction_parameter_with_shared_fraction_pressure_slope",
            "fraction_slope_per_bar": q_press,
            "fraction_slope_per_bar_sem": q_press_se,
        }
    ]


def percent_diff_from_estimates(
    model_id: str,
    peg_scope: str,
    k_dag: float,
    k_aeg: float,
    cov_2x2: np.ndarray,
) -> dict[str, object]:
    # Positive values mean AEG has a lower k_c than DAG:
    # 100 * (k_DAG - k_AEG) / k_DAG
    percent_diff = 100.0 * (k_dag - k_aeg) / k_dag
    gradient = np.array(
        [
            100.0 * k_aeg / (k_dag**2),
            -100.0 / k_dag,
        ],
        dtype=float,
    )
    variance = float(gradient.T @ cov_2x2 @ gradient)
    sem = math.sqrt(max(variance, 0.0))
    z_score = percent_diff / sem if sem > 0 else math.inf
    return {
        "model_id": model_id,
        "peg_scope": peg_scope,
        "k_c_dag_erg": k_dag,
        "k_c_aeg_erg": k_aeg,
        "percent_diff_kc": percent_diff,
        "percent_diff_sem": sem,
        "z_score": z_score,
        "p_value_gt0": normal_sf(z_score),
        "comparison_definition": "100*(k_c,DAG-k_c,AEG)/k_c,DAG",
        "interpretation": "positive means AEG has lower k_c than DAG",
    }


def shared_prediction_percent_diff_row(fit) -> dict[str, object]:
    cov_all = fit.cov_params()
    terms = ["g_POPE-DAG", "g_POPE-AEG"]
    cov = cov_all.loc[terms, terms].to_numpy(dtype=float)
    row = percent_diff_from_estimates(
        model_id="shared_pressure",
        peg_scope="shared_across_all_rows",
        k_dag=float(fit.params["g_POPE-DAG"]),
        k_aeg=float(fit.params["g_POPE-AEG"]),
        cov_2x2=cov,
    )
    row["peg_pct"] = math.nan
    row["pooling_method"] = "single_shared_pressure_model"
    return row


def piecewise_percent_diff_rows(fit) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    level_rows: list[dict[str, object]] = []
    cov_all = fit.cov_params()
    for peg_pct in (15.0, 60.0):
        terms = [f"g_POPE-DAG__peg{int(peg_pct)}", f"g_POPE-AEG__peg{int(peg_pct)}"]
        cov = cov_all.loc[terms, terms].to_numpy(dtype=float)
        row = percent_diff_from_estimates(
            model_id="categorical_peg",
            peg_scope=f"{int(peg_pct)}",
            k_dag=float(fit.params[terms[0]]),
            k_aeg=float(fit.params[terms[1]]),
            cov_2x2=cov,
        )
        row["peg_pct"] = peg_pct
        level_rows.append(row)
        rows.append(row)

    variances = np.array([row["percent_diff_sem"] ** 2 for row in level_rows], dtype=float)
    weights = 1.0 / variances
    pooled_estimate = float(np.sum(weights * np.array([row["percent_diff_kc"] for row in level_rows], dtype=float)) / np.sum(weights))
    pooled_sem = math.sqrt(float(1.0 / np.sum(weights)))
    pooled_z = pooled_estimate / pooled_sem if pooled_sem > 0 else math.inf
    rows.append(
        {
            "model_id": "categorical_peg",
            "peg_scope": "pooled_15_60",
            "peg_pct": math.nan,
            "k_c_dag_erg": math.nan,
            "k_c_aeg_erg": math.nan,
            "percent_diff_kc": pooled_estimate,
            "percent_diff_sem": pooled_sem,
            "z_score": pooled_z,
            "p_value_gt0": normal_sf(pooled_z),
            "comparison_definition": "100*(k_c,DAG-k_c,AEG)/k_c,DAG",
            "interpretation": "positive means AEG has lower k_c than DAG",
            "pooling_method": "fixed_effect_inverse_variance_over_categorical_15_and_60",
        }
    )
    return rows


def main() -> None:
    args = parse_args()
    rowwise = pd.read_csv(args.input, sep="\t")
    erg_kbt = erg_per_kbt(float(args.kbt_temperature))

    summary_rows: list[dict[str, object]] = []
    coeff_rows: list[dict[str, object]] = []
    prediction_rows: list[dict[str, object]] = []
    percent_diff_rows: list[dict[str, object]] = []
    rowwise_blocks: list[pd.DataFrame] = []

    shared_cols = ["g_POPE-DAG", "g_POPE-AEG", "g_press"]

    # Baseline pooled shared-pressure model.
    shared_fit = fit_model(rowwise, shared_cols)
    shared_block = rowwise.copy()
    shared_block["model_id"] = "shared_pressure"
    shared_block["osmop_fitted_dyn_cm2"] = shared_fit.fittedvalues
    shared_block["osmop_resid_dyn_cm2"] = shared_block["osmop_dyn_cm2"] - shared_block["osmop_fitted_dyn_cm2"]
    rowwise_blocks.append(shared_block)
    summary_rows.append(summarize_model("shared_pressure", shared_fit, shared_block))
    coeff_rows.extend(coefficient_rows("shared_pressure", shared_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_shared("shared_pressure", shared_fit, erg_kbt))
    percent_diff_rows.append(shared_prediction_percent_diff_row(shared_fit))

    # Earlier diagnostic: lipid-specific pressure slope.
    lsp_block = rowwise.copy()
    for lipid in LIPIDS:
        lsp_block[f"g_press_{lipid}"] = np.where(
            lsp_block["lipid_guest"] == lipid,
            lsp_block["g_cm3_inv"] * lsp_block["press"],
            0.0,
        )
    lsp_cols = ["g_POPE-DAG", "g_POPE-AEG", "g_press_POPE-DAG", "g_press_POPE-AEG"]
    lsp_fit = fit_model(lsp_block, lsp_cols)
    lsp_block["model_id"] = "lipid_specific_pressure"
    lsp_block["osmop_fitted_dyn_cm2"] = lsp_fit.fittedvalues
    lsp_block["osmop_resid_dyn_cm2"] = lsp_block["osmop_dyn_cm2"] - lsp_block["osmop_fitted_dyn_cm2"]
    rowwise_blocks.append(lsp_block)
    summary_rows.append(summarize_model("lipid_specific_pressure", lsp_fit, lsp_block))
    coeff_rows.extend(coefficient_rows("lipid_specific_pressure", lsp_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_shared("lipid_specific_pressure", lsp_fit, erg_kbt))

    # Earlier diagnostic: PEG-level interaction.
    peg_block = rowwise.copy()
    peg_block["g_peg60"] = np.where(peg_block["pct_peg"] == 60.0, peg_block["g_cm3_inv"], 0.0)
    peg_cols = ["g_POPE-DAG", "g_POPE-AEG", "g_press", "g_peg60"]
    peg_fit = fit_model(peg_block, peg_cols)
    peg_block["model_id"] = "peg_interaction"
    peg_block["osmop_fitted_dyn_cm2"] = peg_fit.fittedvalues
    peg_block["osmop_resid_dyn_cm2"] = peg_block["osmop_dyn_cm2"] - peg_block["osmop_fitted_dyn_cm2"]
    rowwise_blocks.append(peg_block)
    summary_rows.append(summarize_model("peg_interaction", peg_fit, peg_block))
    coeff_rows.extend(coefficient_rows("peg_interaction", peg_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_peg_interaction("peg_interaction", peg_fit, erg_kbt))

    # Practical recommendation 1: fully interacted categorical-PEG model.
    piecewise_block = rowwise.copy()
    for peg_pct in (15.0, 60.0):
        peg_tag = int(peg_pct)
        peg_mask = piecewise_block["pct_peg"] == peg_pct
        piecewise_block[f"g_POPE-DAG__peg{peg_tag}"] = np.where(peg_mask, piecewise_block["g_POPE-DAG"], 0.0)
        piecewise_block[f"g_POPE-AEG__peg{peg_tag}"] = np.where(peg_mask, piecewise_block["g_POPE-AEG"], 0.0)
        piecewise_block[f"g_press__peg{peg_tag}"] = np.where(peg_mask, piecewise_block["g_press"], 0.0)
    piecewise_cols = [
        "g_POPE-DAG__peg15",
        "g_POPE-AEG__peg15",
        "g_press__peg15",
        "g_POPE-DAG__peg60",
        "g_POPE-AEG__peg60",
        "g_press__peg60",
    ]
    piecewise_fit = fit_model(piecewise_block, piecewise_cols)
    piecewise_block["osmop_fitted_dyn_cm2"] = piecewise_fit.fittedvalues
    piecewise_block["osmop_resid_dyn_cm2"] = piecewise_block["osmop_dyn_cm2"] - piecewise_block["osmop_fitted_dyn_cm2"]
    piecewise_block["model_id"] = "categorical_peg"
    rowwise_blocks.append(piecewise_block)
    summary_rows.append(
        summarize_model(
            "categorical_peg",
            piecewise_fit,
            piecewise_block,
        )
    )
    coeff_rows.extend(piecewise_coefficient_rows("categorical_peg", piecewise_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_piecewise("categorical_peg", piecewise_fit, erg_kbt))
    percent_diff_rows.extend(piecewise_percent_diff_rows(piecewise_fit))

    # Reduced categorical model with PEG-specific baselines/slopes and one shared DAG->AEG fraction.
    shared_fraction_fit = fit_shared_fraction_model(piecewise_block, piecewise_fit, erg_kbt, fixed_pressure=False)
    shared_fraction_block = piecewise_block.copy()
    shared_fraction_block["model_id"] = "categorical_shared_fraction"
    shared_fraction_block["osmop_fitted_dyn_cm2"] = shared_fraction_fit["yhat"]
    shared_fraction_block["osmop_resid_dyn_cm2"] = (
        shared_fraction_block["osmop_dyn_cm2"] - shared_fraction_block["osmop_fitted_dyn_cm2"]
    )
    rowwise_blocks.append(shared_fraction_block)
    summary_rows.append(
        summarize_custom_model(
            model_id="categorical_shared_fraction",
            block=shared_fraction_block,
            yhat=shared_fraction_fit["yhat"],
            llf=shared_fraction_fit["llf"],
            n_params=shared_fraction_fit["n_params"],
        )
    )
    coeff_rows.extend(shared_fraction_coefficient_rows("categorical_shared_fraction", shared_fraction_fit, erg_kbt))
    prediction_rows.extend(shared_fraction_prediction_rows("categorical_shared_fraction", shared_fraction_fit, erg_kbt))
    percent_diff_rows.extend(shared_fraction_percent_diff_rows("categorical_shared_fraction", shared_fraction_fit))

    # Reduced categorical model with PEG-specific DAG baselines/slopes and a shared pressure-dependent DAG->AEG fraction.
    shared_fraction_pressure_fit = fit_shared_fraction_pressure_fraction_model(piecewise_block, piecewise_fit, erg_kbt)
    shared_fraction_pressure_block = piecewise_block.copy()
    shared_fraction_pressure_block["model_id"] = "categorical_shared_fraction_pressure_fraction"
    shared_fraction_pressure_block["osmop_fitted_dyn_cm2"] = shared_fraction_pressure_fit["yhat"]
    shared_fraction_pressure_block["osmop_resid_dyn_cm2"] = (
        shared_fraction_pressure_block["osmop_dyn_cm2"] - shared_fraction_pressure_block["osmop_fitted_dyn_cm2"]
    )
    rowwise_blocks.append(shared_fraction_pressure_block)
    summary_rows.append(
        summarize_custom_model(
            model_id="categorical_shared_fraction_pressure_fraction",
            block=shared_fraction_pressure_block,
            yhat=shared_fraction_pressure_fit["yhat"],
            llf=shared_fraction_pressure_fit["llf"],
            n_params=shared_fraction_pressure_fit["n_params"],
        )
    )
    coeff_rows.extend(
        shared_fraction_coefficient_rows(
            "categorical_shared_fraction_pressure_fraction",
            shared_fraction_pressure_fit,
            erg_kbt,
        )
    )
    prediction_rows.extend(
        shared_fraction_prediction_rows(
            "categorical_shared_fraction_pressure_fraction",
            shared_fraction_pressure_fit,
            erg_kbt,
        )
    )
    percent_diff_rows.extend(
        shared_fraction_pressure_fraction_percent_diff_rows(
            "categorical_shared_fraction_pressure_fraction",
            shared_fraction_pressure_fit,
        )
    )

    # Reduced categorical model with PEG-specific baselines and one shared DAG->AEG fraction and pressure slope.
    shared_fraction_fixed_fit = fit_shared_fraction_model(piecewise_block, piecewise_fit, erg_kbt, fixed_pressure=True)
    shared_fraction_fixed_block = piecewise_block.copy()
    shared_fraction_fixed_block["model_id"] = "categorical_shared_fraction_fixed_pressure"
    shared_fraction_fixed_block["osmop_fitted_dyn_cm2"] = shared_fraction_fixed_fit["yhat"]
    shared_fraction_fixed_block["osmop_resid_dyn_cm2"] = (
        shared_fraction_fixed_block["osmop_dyn_cm2"] - shared_fraction_fixed_block["osmop_fitted_dyn_cm2"]
    )
    rowwise_blocks.append(shared_fraction_fixed_block)
    summary_rows.append(
        summarize_custom_model(
            model_id="categorical_shared_fraction_fixed_pressure",
            block=shared_fraction_fixed_block,
            yhat=shared_fraction_fixed_fit["yhat"],
            llf=shared_fraction_fixed_fit["llf"],
            n_params=shared_fraction_fixed_fit["n_params"],
        )
    )
    coeff_rows.extend(
        shared_fraction_coefficient_rows(
            "categorical_shared_fraction_fixed_pressure",
            shared_fraction_fixed_fit,
            erg_kbt,
        )
    )
    prediction_rows.extend(
        shared_fraction_prediction_rows(
            "categorical_shared_fraction_fixed_pressure",
            shared_fraction_fixed_fit,
            erg_kbt,
        )
    )
    percent_diff_rows.extend(
        shared_fraction_percent_diff_rows(
            "categorical_shared_fraction_fixed_pressure",
            shared_fraction_fixed_fit,
        )
    )

    # Practical recommendation 2: linear strain stiffening.
    stiff_block = rowwise.copy()
    stiff_block["g_abs_term"] = stiff_block["g_cm3_inv"] * np.abs(stiff_block["g_cm3_inv"])
    stiff_cols = ["g_POPE-DAG", "g_POPE-AEG", "g_press", "g_abs_term"]
    stiff_fit = fit_model(stiff_block, stiff_cols)
    stiff_block["model_id"] = "strain_stiffening"
    stiff_block["osmop_fitted_dyn_cm2"] = stiff_fit.fittedvalues
    stiff_block["osmop_resid_dyn_cm2"] = stiff_block["osmop_dyn_cm2"] - stiff_block["osmop_fitted_dyn_cm2"]
    rowwise_blocks.append(stiff_block)
    summary_rows.append(summarize_model("strain_stiffening", stiff_fit, stiff_block))
    coeff_rows.extend(coefficient_rows("strain_stiffening", stiff_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_shared("strain_stiffening", stiff_fit, erg_kbt))

    # Practical recommendation 3: Helfrich-style quartic free-energy expansion.
    # If x is the deformation coordinate, pi ~ k2*x + k3*x^2 + k4*x^3.
    quartic_block = rowwise.copy()
    quartic_block["g_cubic_term"] = quartic_block["g_cm3_inv"] ** 2
    quartic_block["g_quartic_term"] = quartic_block["g_cm3_inv"] ** 3
    quartic_cols = ["g_POPE-DAG", "g_POPE-AEG", "g_press", "g_cubic_term", "g_quartic_term"]
    quartic_fit = fit_model(quartic_block, quartic_cols)
    quartic_block["model_id"] = "helfrich_quartic"
    quartic_block["osmop_fitted_dyn_cm2"] = quartic_fit.fittedvalues
    quartic_block["osmop_resid_dyn_cm2"] = quartic_block["osmop_dyn_cm2"] - quartic_block["osmop_fitted_dyn_cm2"]
    rowwise_blocks.append(quartic_block)
    summary_rows.append(summarize_model("helfrich_quartic", quartic_fit, quartic_block))
    coeff_rows.extend(coefficient_rows("helfrich_quartic", quartic_fit, erg_kbt))
    prediction_rows.extend(prediction_rows_shared("helfrich_quartic", quartic_fit, erg_kbt))

    summary_df = pd.DataFrame(summary_rows)
    summary_df["delta_aic"] = summary_df["aic"] - summary_df["aic"].min()
    summary_df["delta_bic"] = summary_df["bic"] - summary_df["bic"].min()
    summary_df["delta_aicc"] = summary_df["aicc"] - summary_df["aicc"].min()
    summary_df = summary_df.sort_values(["aicc", "aic", "model_id"]).reset_index(drop=True)

    outputs = [
        (args.summary_output, summary_df),
        (args.coeffs_output, pd.DataFrame(coeff_rows).sort_values(["model_id", "term"])),
        (
            args.predictions_output,
            pd.DataFrame(prediction_rows).sort_values(["model_id", "lipid_guest", "peg_pct"], na_position="first"),
        ),
        (
            args.percent_diff_output,
            pd.DataFrame(percent_diff_rows).sort_values(["model_id", "peg_scope"], na_position="last"),
        ),
        (args.rowwise_output, pd.concat(rowwise_blocks, ignore_index=True)),
    ]
    for path_str, df in outputs:
        path = Path(path_str)
        path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(path, sep="\t", index=False)


if __name__ == "__main__":
    main()
