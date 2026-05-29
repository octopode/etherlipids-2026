from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm

from fit_manuscript_models import add_global_weights


TRANSITION_LIPIDS = ["POPE-DAG", "POPE-DEG", "SOPE-DAG", "SOPE-APG"]
KC_REFERENCE_LIPIDS = ["POPE-DAG", "POPE-AEG"]
KC_BRANCH_MAP = {
    "shared_fraction": ("categorical_shared_fraction", None),
    "shared_fraction_pressure_fraction": ("categorical_shared_fraction_pressure_fraction", None),
    "shared_pressure": ("shared_pressure", None),
    "categorical_peg15": ("categorical_peg", 15.0),
}
COMPARISONS = [
    {
        "comparison_id": "SOPE-DAG_minus_POPE-DAG",
        "reference_lipid": "POPE-DAG",
        "variant_lipid": "SOPE-DAG",
    },
    {
        "comparison_id": "POPE-DEG_minus_POPE-DAG",
        "reference_lipid": "POPE-DAG",
        "variant_lipid": "POPE-DEG",
    },
    {
        "comparison_id": "SOPE-APG_minus_SOPE-DAG",
        "reference_lipid": "SOPE-DAG",
        "variant_lipid": "SOPE-APG",
    },
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--global-models", required=True)
    parser.add_argument("--kc-branches", required=True)
    parser.add_argument("--transitions", required=True)
    parser.add_argument("--kc-output", required=True)
    parser.add_argument("--absolute-output", required=True)
    parser.add_argument("--pairwise-output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    parser.add_argument("--relaxed-ts-threshold", required=True, type=float)
    parser.add_argument("--kc-branch-label", required=True)
    parser.add_argument("--kc-sem-branch-label", default=None)
    parser.add_argument("--sweep-min", required=True, type=float)
    parser.add_argument("--sweep-max", required=True, type=float)
    parser.add_argument("--sweep-points", required=True, type=int)
    parser.add_argument("--n-draws", required=True, type=int)
    parser.add_argument("--seed", required=True, type=int)
    return parser.parse_args()


def clip_positive(values: np.ndarray, floor: float = 1e-9) -> np.ndarray:
    return np.clip(values, floor, None)


def summarize_draws(values: np.ndarray, prefix: str) -> dict[str, float]:
    return {
        f"{prefix}_mean": float(np.mean(values)),
        f"{prefix}_sd": float(np.std(values, ddof=1)),
        f"{prefix}_q025": float(np.quantile(values, 0.025)),
        f"{prefix}_q975": float(np.quantile(values, 0.975)),
    }


def fit_c_model(df: pd.DataFrame) -> dict[str, object]:
    model_df = add_global_weights(df.copy())
    model_df["lipid_ts"] = model_df["lipid_guest"] + "__" + model_df["ts"].map(lambda x: f"{x:.3f}")
    formula = "c ~ C(lipid_ts) + press + 0"
    y, X = patsy.dmatrices(formula, model_df, return_type="dataframe")
    sqrt_w = np.sqrt(model_df["global_weight"].to_numpy(dtype=float))
    y_fit = y.iloc[:, 0].to_numpy(dtype=float) * sqrt_w
    X_fit = X.to_numpy(dtype=float) * sqrt_w[:, None]
    fit = sm.RLM(y_fit, X_fit, M=sm.robust.norms.HuberT()).fit(cov="H1")

    lipid_columns = {}
    for lipid_ts in sorted(model_df["lipid_ts"].unique()):
        matched = [col for col in X.columns if col.startswith("C(lipid_ts)") and lipid_ts in col]
        if len(matched) != 1:
            raise ValueError(f"Could not resolve coefficient column for {lipid_ts}")
        lipid_columns[lipid_ts] = matched[0]

    return {
        "columns": list(X.columns),
        "lipid_columns": lipid_columns,
        "press_column": "press",
        "params": np.asarray(fit.params, dtype=float),
        "cov": np.asarray(fit.cov_params(), dtype=float),
    }


def sample_beta_draws(model: dict[str, object], n_draws: int, rng: np.random.Generator) -> np.ndarray:
    return rng.multivariate_normal(mean=model["params"], cov=model["cov"], size=n_draws)


def predict_c_draws(
    model: dict[str, object],
    beta_draws: np.ndarray,
    lipid_ts: str,
    press_draws: np.ndarray,
) -> np.ndarray:
    columns = model["columns"]
    lipid_col = model["lipid_columns"][lipid_ts]
    lipid_idx = columns.index(lipid_col)
    press_idx = columns.index(model["press_column"])
    return beta_draws[:, lipid_idx] + (beta_draws[:, press_idx] * press_draws)


def get_single_prediction_row(
    df: pd.DataFrame,
    lipid_guest: str,
    metric: str,
    ts: float,
) -> pd.Series:
    mask = (
        (df["metric"] == metric)
        & (df["model_role"] == "primary")
        & (df["lipid_guest"] == lipid_guest)
        & np.isclose(df["ts"], ts)
    )
    rows = df.loc[mask].copy()
    if len(rows) != 1:
        raise ValueError(f"Expected exactly one row for {lipid_guest} {metric} ts={ts}, found {len(rows)}")
    return rows.iloc[0]


def build_kc_draws(
    global_models: pd.DataFrame,
    kc_branch_predictions: pd.DataFrame,
    n_draws: int,
    rng: np.random.Generator,
    softening_values: np.ndarray,
    kc_branch_label: str,
    kc_sem_branch_label: str | None = None,
) -> tuple[pd.DataFrame, dict[str, np.ndarray], float]:
    if kc_branch_label not in KC_BRANCH_MAP:
        raise ValueError(f"Unsupported kc branch label: {kc_branch_label}")
    if kc_sem_branch_label is None:
        kc_sem_branch_label = kc_branch_label
    if kc_sem_branch_label not in KC_BRANCH_MAP:
        raise ValueError(f"Unsupported kc SEM branch label: {kc_sem_branch_label}")
    kc_branch_model_id, kc_branch_peg_pct = KC_BRANCH_MAP[kc_branch_label]
    kc_sem_model_id, kc_sem_peg_pct = KC_BRANCH_MAP[kc_sem_branch_label]
    kc_rows = kc_branch_predictions.loc[
        (kc_branch_predictions["model_id"] == kc_branch_model_id)
        & kc_branch_predictions["lipid_guest"].isin(KC_REFERENCE_LIPIDS)
    ].copy()
    if kc_branch_peg_pct is None:
        kc_rows = kc_rows.loc[kc_rows["peg_pct"].isna()].copy()
    else:
        kc_rows = kc_rows.loc[np.isclose(kc_rows["peg_pct"], kc_branch_peg_pct)].copy()
    if set(kc_rows["lipid_guest"]) != set(KC_REFERENCE_LIPIDS):
        raise ValueError(f"Missing kc predictions for branch {kc_branch_label}")
    kc_sem_rows = kc_branch_predictions.loc[
        (kc_branch_predictions["model_id"] == kc_sem_model_id)
        & kc_branch_predictions["lipid_guest"].isin(KC_REFERENCE_LIPIDS)
    ].copy()
    if kc_sem_peg_pct is None:
        kc_sem_rows = kc_sem_rows.loc[kc_sem_rows["peg_pct"].isna()].copy()
    else:
        kc_sem_rows = kc_sem_rows.loc[np.isclose(kc_sem_rows["peg_pct"], kc_sem_peg_pct)].copy()
    if set(kc_sem_rows["lipid_guest"]) != set(KC_REFERENCE_LIPIDS):
        raise ValueError(f"Missing kc predictions for SEM branch {kc_sem_branch_label}")
    kc_sem_by_lipid = kc_sem_rows.set_index("lipid_guest")

    kc_dag_row = kc_rows.loc[kc_rows["lipid_guest"] == "POPE-DAG"].iloc[0]
    kc_pope_dag = clip_positive(
        rng.normal(
            kc_dag_row["k_c_pred_0bar"],
            float(kc_sem_by_lipid.loc["POPE-DAG", "k_c_pred_0bar_sem"]),
            size=n_draws,
        )
    )

    h_dag_row = get_single_prediction_row(global_models, "POPE-DAG", "h_eff", 0.12)
    h_sdag_row = get_single_prediction_row(global_models, "SOPE-DAG", "h_eff", 0.12)
    h_pope_dag = float(h_dag_row["pred_mean"])
    h_sope_dag = float(h_sdag_row["pred_mean"])
    sope_dag_scale = (h_sope_dag / h_pope_dag) ** 2
    kc_sope_dag = clip_positive(kc_pope_dag * sope_dag_scale)

    kc_draws_by_lipid: dict[str, np.ndarray] = {}
    kc_summary_rows: list[dict[str, object]] = []
    for softening_pct in softening_values:
        modifier = np.full(n_draws, -softening_pct / 100.0, dtype=float)
        kc_by_lipid = {
            "POPE-DAG": kc_pope_dag,
            "POPE-DEG": clip_positive(kc_pope_dag * (1.0 + modifier)),
            "SOPE-DAG": kc_sope_dag,
            "SOPE-APG": clip_positive(kc_sope_dag * (1.0 + modifier)),
        }
        for lipid_guest, kc_draws in kc_by_lipid.items():
            row = {
                "kc_branch_label": kc_branch_label,
                "kc_sem_branch_label": kc_sem_branch_label,
                "softening_pct": float(softening_pct),
                "lipid_guest": lipid_guest,
            }
            row.update(summarize_draws(kc_draws, "k_c_0bar"))
            row.update(summarize_draws(modifier, "delta_modifier_frac"))
            kc_summary_rows.append(row)
        if np.isclose(softening_pct, 0.0):
            kc_draws_by_lipid["POPE-DAG_base"] = kc_pope_dag
            kc_draws_by_lipid["SOPE-DAG_base"] = kc_sope_dag
    return pd.DataFrame(kc_summary_rows), kc_draws_by_lipid, sope_dag_scale


def main() -> None:
    args = parse_args()
    rng = np.random.default_rng(args.seed)

    central = pd.read_csv(args.central, sep="\t")
    global_models = pd.read_csv(args.global_models, sep="\t")
    kc_branch_predictions = pd.read_csv(args.kc_branches, sep="\t")
    transitions = pd.read_csv(args.transitions, sep="\t")

    central["is_pure"] = central["is_pure"].astype(bool)
    central["headgroup"] = central["lipid_guest"].map(lambda x: "PC" if str(x).endswith("PC") else "PE")

    transition_rows = transitions.loc[
        (transitions["temp"] == args.temperature)
        & np.isclose(transitions["ts"], 0.0)
        & transitions["lipid_guest"].isin(TRANSITION_LIPIDS)
    ].copy()
    if set(transition_rows["lipid_guest"]) != set(TRANSITION_LIPIDS):
        raise ValueError("Transition dataset does not contain the expected four lipids.")

    relaxed_source = central.loc[
        (central["temp"] == args.temperature)
        & central["is_pure"]
        & (central["headgroup"] == "PE")
        & (central["ts"] > args.relaxed_ts_threshold)
    ].copy()
    unrelaxed_source = central.loc[
        (central["temp"] == args.temperature)
        & central["is_pure"]
        & (central["headgroup"] == "PE")
        & np.isclose(central["ts"], 0.0)
    ].copy()

    relaxed_ts_map = {
        lipid: float(sorted(relaxed_source.loc[relaxed_source["lipid_guest"] == lipid, "ts"].unique())[-1])
        for lipid in TRANSITION_LIPIDS
    }
    unrelaxed_ts_map = {
        lipid: float(sorted(unrelaxed_source.loc[unrelaxed_source["lipid_guest"] == lipid, "ts"].unique())[-1])
        for lipid in TRANSITION_LIPIDS
    }

    relaxed_model = fit_c_model(relaxed_source)
    unrelaxed_model = fit_c_model(unrelaxed_source)
    beta_relaxed = sample_beta_draws(relaxed_model, args.n_draws, rng)
    beta_unrelaxed = sample_beta_draws(unrelaxed_model, args.n_draws, rng)

    ptrans_draws = {}
    geom_hii = {}
    geom_la_transition = {}
    c_transition = {}
    c0_transition = {}
    ptrans_summary = {}

    for row in transition_rows.itertuples(index=False):
        ptrans = clip_positive(rng.normal(float(row.press_trans), float(row.press_trans_sem), size=args.n_draws), floor=0.0)
        ptrans_draws[row.lipid_guest] = ptrans
        ptrans_summary[row.lipid_guest] = ptrans
        c0 = predict_c_draws(
            relaxed_model,
            beta_relaxed,
            f"{row.lipid_guest}__{relaxed_ts_map[row.lipid_guest]:.3f}",
            ptrans,
        )
        c_unrelaxed = predict_c_draws(
            unrelaxed_model,
            beta_unrelaxed,
            f"{row.lipid_guest}__{unrelaxed_ts_map[row.lipid_guest]:.3f}",
            ptrans,
        )
        c0_transition[row.lipid_guest] = c0
        c_transition[row.lipid_guest] = c_unrelaxed
        geom_hii[row.lipid_guest] = np.square(c_unrelaxed - c0)
        geom_la_transition[row.lipid_guest] = np.square(c0)

    midpoint_geoms: dict[tuple[str, str], dict[str, np.ndarray]] = {}
    midpoint_pressures: dict[tuple[str, str], np.ndarray] = {}
    for comp in COMPARISONS:
        ref = comp["reference_lipid"]
        variant = comp["variant_lipid"]
        p_mid = 0.5 * (ptrans_draws[ref] + ptrans_draws[variant])
        midpoint_pressures[(ref, variant)] = p_mid
        midpoint_geoms[(ref, variant)] = {
            ref: np.square(
                predict_c_draws(
                    relaxed_model,
                    beta_relaxed,
                    f"{ref}__{relaxed_ts_map[ref]:.3f}",
                    p_mid,
                )
            ),
            variant: np.square(
                predict_c_draws(
                    relaxed_model,
                    beta_relaxed,
                    f"{variant}__{relaxed_ts_map[variant]:.3f}",
                    p_mid,
                )
            ),
        }

    softening_values = np.linspace(args.sweep_min, args.sweep_max, args.sweep_points)
    kc_summary_df, kc_base_draws, sope_dag_scale = build_kc_draws(
        global_models=global_models,
        kc_branch_predictions=kc_branch_predictions,
        n_draws=args.n_draws,
        rng=rng,
        softening_values=softening_values,
        kc_branch_label=args.kc_branch_label,
        kc_sem_branch_label=args.kc_sem_branch_label,
    )

    absolute_rows: list[dict[str, object]] = []
    pairwise_rows: list[dict[str, object]] = []

    kc_pope_dag = kc_base_draws["POPE-DAG_base"]
    kc_sope_dag = kc_base_draws["SOPE-DAG_base"]
    for softening_pct in softening_values:
        modifier = np.full(args.n_draws, -softening_pct / 100.0, dtype=float)
        kc_by_lipid = {
            "POPE-DAG": kc_pope_dag,
            "POPE-DEG": clip_positive(kc_pope_dag * (1.0 + modifier)),
            "SOPE-DAG": kc_sope_dag,
            "SOPE-APG": clip_positive(kc_sope_dag * (1.0 + modifier)),
        }

        f_ces_hii = {}
        f_ces_la_transition = {}
        f_rcs_hii = {}
        for lipid_guest in TRANSITION_LIPIDS:
            f_ces_hii[lipid_guest] = kc_by_lipid[lipid_guest] * geom_hii[lipid_guest]
            f_ces_la_transition[lipid_guest] = kc_by_lipid[lipid_guest] * geom_la_transition[lipid_guest]
            f_rcs_hii[lipid_guest] = f_ces_la_transition[lipid_guest] - f_ces_hii[lipid_guest]
            row = {
                "kc_branch_label": args.kc_branch_label,
                "kc_sem_branch_label": args.kc_sem_branch_label or args.kc_branch_label,
                "softening_pct": float(softening_pct),
                "lipid_guest": lipid_guest,
            }
            row.update(summarize_draws(ptrans_summary[lipid_guest], "press_trans_bar"))
            row.update(summarize_draws(kc_by_lipid[lipid_guest], "k_c_0bar"))
            row.update(summarize_draws(c_transition[lipid_guest], "c_transition_Ainv"))
            row.update(summarize_draws(c0_transition[lipid_guest], "c0_transition_Ainv"))
            row.update(summarize_draws(f_ces_hii[lipid_guest], "f_ces_hii_kbt_per_A2"))
            row.update(summarize_draws(f_ces_la_transition[lipid_guest], "f_ces_la_transition_kbt_per_A2"))
            row.update(summarize_draws(f_rcs_hii[lipid_guest], "f_rcs_hii_kbt_per_A2"))
            absolute_rows.append(row)

        for comp in COMPARISONS:
            ref = comp["reference_lipid"]
            variant = comp["variant_lipid"]
            p_mid = midpoint_pressures[(ref, variant)]
            geom_mid = midpoint_geoms[(ref, variant)]
            f_ces_la_mid_ref = kc_by_lipid[ref] * geom_mid[ref]
            f_ces_la_mid_variant = kc_by_lipid[variant] * geom_mid[variant]
            delta_delta_f_ces_la_mid = f_ces_la_mid_variant - f_ces_la_mid_ref
            delta_delta_f_ces_hii_transition = f_ces_hii[variant] - f_ces_hii[ref]
            delta_delta_f_rcs_hii = f_rcs_hii[variant] - f_rcs_hii[ref]
            delta_delta_f_mech = delta_delta_f_ces_la_mid - delta_delta_f_rcs_hii

            row = {
                "kc_branch_label": args.kc_branch_label,
                "kc_sem_branch_label": args.kc_sem_branch_label or args.kc_branch_label,
                "softening_pct": float(softening_pct),
                "comparison_id": comp["comparison_id"],
                "reference_lipid": ref,
                "variant_lipid": variant,
            }
            row.update(summarize_draws(p_mid, "press_mid_bar"))
            row.update(summarize_draws(ptrans_draws[variant] - ptrans_draws[ref], "delta_ptrans_bar"))
            row.update(summarize_draws(delta_delta_f_ces_la_mid, "delta_delta_f_ces_la_mid_kbt_per_A2"))
            row.update(summarize_draws(delta_delta_f_ces_hii_transition, "delta_delta_f_ces_hii_transition_kbt_per_A2"))
            row.update(summarize_draws(delta_delta_f_rcs_hii, "delta_delta_f_rcs_hii_kbt_per_A2"))
            row.update(summarize_draws(delta_delta_f_mech, "delta_delta_f_mech_kbt_per_A2"))
            pairwise_rows.append(row)

    kc_summary_df = kc_summary_df.sort_values(["softening_pct", "lipid_guest"])
    absolute_df = pd.DataFrame(absolute_rows).sort_values(["softening_pct", "lipid_guest"])
    pairwise_df = pd.DataFrame(pairwise_rows).sort_values(["softening_pct", "comparison_id"])

    Path(args.kc_output).parent.mkdir(parents=True, exist_ok=True)
    kc_summary_df.to_csv(args.kc_output, sep="\t", index=False)
    Path(args.absolute_output).parent.mkdir(parents=True, exist_ok=True)
    absolute_df.to_csv(args.absolute_output, sep="\t", index=False)
    Path(args.pairwise_output).parent.mkdir(parents=True, exist_ok=True)
    pairwise_df.to_csv(args.pairwise_output, sep="\t", index=False)


if __name__ == "__main__":
    main()
