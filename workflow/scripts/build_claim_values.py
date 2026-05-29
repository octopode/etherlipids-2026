from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from transition_scenario_utils import get_softening_reference, interpolate_metric_with_scenario_sem


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--spec", required=True)
    parser.add_argument("--percent-diff", required=True)
    parser.add_argument("--kc-predictions", required=True)
    parser.add_argument("--peg-rowwise", required=True)
    parser.add_argument("--transition-pairwise", required=True)
    parser.add_argument("--bilayer", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def ensure_parent(path: str | Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)


def sci_plain(value: float, sig_figs: int = 2) -> str:
    if value == 0:
        return "0"
    exponent = int(math.floor(math.log10(abs(value))))
    mantissa = value / (10**exponent)
    mantissa_text = f"{mantissa:.{sig_figs - 1}f}".rstrip("0").rstrip(".")
    return f"{mantissa_text}×10^{exponent}"


def sci_markup(value: float, sig_figs: int = 2) -> str:
    if value == 0:
        return "0"
    exponent = int(math.floor(math.log10(abs(value))))
    mantissa = value / (10**exponent)
    mantissa_text = f"{mantissa:.{sig_figs - 1}f}".rstrip("0").rstrip(".")
    return f"{mantissa_text}<i>×</i>10<sup>{exponent}</sup>"


def decimal_text(value: float, decimals: int = 1) -> str:
    return f"{value:.{decimals}f}"


def mean_se_plain(value: float, se: float, sig_figs: int = 2) -> str:
    return f"{sci_plain(value, sig_figs=sig_figs)}±{sci_plain(se, sig_figs=sig_figs)}"


def mean_se_markup(value: float, se: float, sig_figs: int = 2) -> str:
    return f"{sci_markup(value, sig_figs=sig_figs)}±{sci_markup(se, sig_figs=sig_figs)}"


def _round_to_uncertainty(value: float, uncertainty: float, se_sig_figs: int = 2) -> tuple[float, float, int]:
    if uncertainty <= 0 or not math.isfinite(uncertainty):
        return value, uncertainty, 6
    uncertainty_exponent = int(math.floor(math.log10(abs(uncertainty))))
    decimals = -(uncertainty_exponent - (se_sig_figs - 1))
    rounded_uncertainty = round(uncertainty, decimals)
    rounded_value = round(value, decimals)
    return rounded_value, rounded_uncertainty, decimals


def format_scientific_pair_by_uncertainty(
    value: float,
    uncertainty: float,
    se_sig_figs: int = 2,
) -> tuple[str, str]:
    rounded_value, rounded_uncertainty, _ = _round_to_uncertainty(value, uncertainty, se_sig_figs=se_sig_figs)
    if rounded_value == 0 and rounded_uncertainty == 0:
        return "0±0", "0±0"
    exponent_source = max(abs(rounded_value), abs(rounded_uncertainty))
    exponent = int(math.floor(math.log10(exponent_source))) if exponent_source > 0 else 0
    scaled_value = rounded_value / (10**exponent)
    scaled_uncertainty = rounded_uncertainty / (10**exponent)
    _, _, scaled_decimals = _round_to_uncertainty(scaled_value, scaled_uncertainty, se_sig_figs=se_sig_figs)
    decimals = max(0, scaled_decimals)
    value_text = f"{scaled_value:.{decimals}f}"
    uncertainty_text = f"{scaled_uncertainty:.{decimals}f}"
    plain = f"{value_text}±{uncertainty_text} ×10^{exponent}"
    markup = (
        f"{value_text}±{uncertainty_text} <i>×</i>10<sup>{exponent}</sup>"
    )
    return plain, markup


def format_decimal_pair_by_uncertainty(
    value: float,
    uncertainty: float,
    se_sig_figs: int = 2,
) -> tuple[str, str]:
    rounded_value, rounded_uncertainty, decimals = _round_to_uncertainty(value, uncertainty, se_sig_figs=se_sig_figs)
    decimals = max(0, decimals)
    plain = f"{rounded_value:.{decimals}f}±{rounded_uncertainty:.{decimals}f}"
    return plain, plain


def p_threshold_from_log10(log10p: float) -> tuple[str, str]:
    exponent = int(math.floor(log10p))
    return f"10^{exponent}", f"10<sup>{exponent}</sup>"


def p_display(p: float, digits: int = 3) -> tuple[str, str]:
    if p < 1e-3:
        return f"<{sci_plain(p, sig_figs=2)}", f"<{sci_markup(p, sig_figs=2)}"
    text = f"{p:.{digits}g}"
    return text, text


def derive_shared_fraction_kc_summary(
    claim_spec: dict[str, object],
    percent_diff: pd.DataFrame,
    kc_predictions: pd.DataFrame,
    peg_rowwise: pd.DataFrame,
) -> dict[str, object]:
    deriv = claim_spec["derivation"]
    row = percent_diff.loc[
        (percent_diff["model_id"] == deriv["percent_diff_model_id"])
        & (percent_diff["peg_scope"] == deriv["percent_diff_scope"])
    ].iloc[0]
    preds = kc_predictions.loc[
        (kc_predictions["model_id"] == deriv["prediction_model_id"])
        & (kc_predictions["aggregation_method"] == deriv["prediction_aggregation_method"])
    ].copy()
    dag = preds.loc[preds["lipid_guest"] == "POPE-DAG"].iloc[0]
    aeg = preds.loc[preds["lipid_guest"] == "POPE-AEG"].iloc[0]
    osmop_levels = sorted(float(x) for x in peg_rowwise["osmop_bar"].dropna().unique() if x > 0)
    log10p = float(norm.logsf(float(row["z_score"])) / math.log(10.0))
    p_plain, p_markup = p_threshold_from_log10(log10p)
    pct_plain, pct_markup = format_decimal_pair_by_uncertainty(
        float(row["percent_diff_kc"]), float(row["percent_diff_sem"]), se_sig_figs=2
    )
    dag_plain, dag_markup = format_decimal_pair_by_uncertainty(
        float(dag["k_c_pred_0bar"]), float(dag["k_c_pred_0bar_sem"]), se_sig_figs=2
    )
    aeg_plain, aeg_markup = format_decimal_pair_by_uncertainty(
        float(aeg["k_c_pred_0bar"]), float(aeg["k_c_pred_0bar_sem"]), se_sig_figs=2
    )
    return {
        "placeholders": {
            "pct_effect_plain": pct_plain,
            "pct_effect_markup": pct_markup,
            "p_plain": p_plain,
            "p_markup": p_markup,
            "test_plain": "one-sided Wald",
            "test_markup": "one-sided Wald",
            "osmop_low_plain": decimal_text(osmop_levels[0], 3),
            "osmop_high_plain": decimal_text(osmop_levels[-1], 1),
            "dag_pair_plain": dag_plain,
            "dag_pair_markup": dag_markup,
            "aeg_pair_plain": aeg_plain,
            "aeg_pair_markup": aeg_markup,
        },
        "summary": {
            "percent_diff_kc": float(row["percent_diff_kc"]),
            "percent_diff_sem": float(row["percent_diff_sem"]),
            "p_value_gt0": float(row["p_value_gt0"]),
            "log10_p_value_gt0": log10p,
            "dag_kc": float(dag["k_c_pred_0bar"]),
            "dag_kc_se": float(dag["k_c_pred_0bar_sem"]),
            "aeg_kc": float(aeg["k_c_pred_0bar"]),
            "aeg_kc_se": float(aeg["k_c_pred_0bar_sem"]),
            "osmop_low_bar": osmop_levels[0],
            "osmop_high_bar": osmop_levels[-1],
        },
        "details": preds.to_dict(orient="records"),
    }


def derive_transition_energy_claims_shared_fraction(
    claim_spec: dict[str, object],
    transition_pairwise: pd.DataFrame,
    percent_diff: pd.DataFrame,
    kc_predictions: pd.DataFrame,
) -> dict[str, object]:
    deriv = claim_spec["derivation"]
    branch = str(deriv["transition_branch"])
    scenario_pct, scenario_sem = get_softening_reference(percent_diff, branch, kc_predictions)
    if "sweep_value_pct" in deriv:
        scenario_pct = float(deriv["sweep_value_pct"])
    if not bool(deriv.get("propagate_softening_uncertainty", True)):
        scenario_sem = 0.0

    comp_map = {
        "chain": "SOPE-DAG_minus_POPE-DAG",
        "deg": "POPE-DEG_minus_POPE-DAG",
        "apg": "SOPE-APG_minus_SOPE-DAG",
    }

    out_stats: dict[str, dict[str, float]] = {}
    for short, comp_id in comp_map.items():
        block = transition_pairwise.loc[transition_pairwise["comparison_id"] == comp_id].sort_values("softening_pct")
        out_stats[f"{short}_ces"] = interpolate_metric_with_scenario_sem(
            block, "delta_delta_f_ces_la_mid_kbt_per_A2", scenario_pct, scenario_sem
        )
        mech_stats = interpolate_metric_with_scenario_sem(
            block, "delta_delta_f_mech_kbt_per_A2", scenario_pct, scenario_sem
        )
        mech_stats["mean"] = -mech_stats["mean"]
        mech_stats["q025"] = mech_stats["mean"] - (1.959963984540054 * mech_stats["total_sd"])
        mech_stats["q975"] = mech_stats["mean"] + (1.959963984540054 * mech_stats["total_sd"])
        out_stats[f"{short}_mech"] = mech_stats

    chain_ces_plain, chain_ces_markup = format_scientific_pair_by_uncertainty(
        out_stats["chain_ces"]["mean"], out_stats["chain_ces"]["total_sd"], se_sig_figs=2
    )
    chain_mech_plain, chain_mech_markup = format_scientific_pair_by_uncertainty(
        out_stats["chain_mech"]["mean"], out_stats["chain_mech"]["total_sd"], se_sig_figs=2
    )
    deg_mech_plain, deg_mech_markup = format_scientific_pair_by_uncertainty(
        out_stats["deg_mech"]["mean"], out_stats["deg_mech"]["total_sd"], se_sig_figs=2
    )
    apg_mech_plain, apg_mech_markup = format_scientific_pair_by_uncertainty(
        out_stats["apg_mech"]["mean"], out_stats["apg_mech"]["total_sd"], se_sig_figs=2
    )

    return {
        "placeholders": {
            "chain_ces_plain": chain_ces_plain + " kBT/Å^2",
            "chain_ces_markup": chain_ces_markup + " <i>k</i><sub>B</sub><i>T</i>/Å<sup>2</sup>",
            "chain_mech_plain": chain_mech_plain + " kBT/Å^2",
            "chain_mech_markup": chain_mech_markup + " <i>k</i><sub>B</sub><i>T</i>/Å<sup>2</sup>",
            "deg_mech_plain": deg_mech_plain + " kBT/Å^2",
            "deg_mech_markup": deg_mech_markup + " <i>k</i><sub>B</sub><i>T</i>/Å<sup>2</sup>",
            "apg_mech_plain": apg_mech_plain + " kBT/Å^2",
            "apg_mech_markup": apg_mech_markup + " <i>k</i><sub>B</sub><i>T</i>/Å<sup>2</sup>",
        },
        "summary": {
            "scenario_softening_pct": scenario_pct,
            "scenario_softening_pct_sem": scenario_sem,
            **{k: v["mean"] for k, v in out_stats.items()},
            **{f"{k}_sd": v["total_sd"] for k, v in out_stats.items()},
        },
        "details": out_stats,
    }


def derive_bilayer_kc_softening_claim(
    bilayer: pd.DataFrame,
) -> dict[str, object]:
    bilayer_expt = bilayer.groupby(["lipid", "expt"], as_index=False)["kc_bi"].mean()
    summary = bilayer_expt.groupby("lipid", as_index=False)["kc_bi"].agg(["mean", "std", "count"]).reset_index()
    summary["sem"] = summary["std"] / np.sqrt(summary["count"])

    dag = summary.loc[summary["lipid"] == "POPC-DAG"].iloc[0]
    aeg = summary.loc[summary["lipid"] == "POPC-AEG"].iloc[0]
    pct_softening = 100.0 * (float(dag["mean"]) - float(aeg["mean"])) / float(dag["mean"])
    pct_softening_se = 100.0 * math.sqrt(
        ((float(aeg["mean"]) * float(dag["sem"])) / (float(dag["mean"]) ** 2)) ** 2
        + (float(aeg["sem"]) / float(dag["mean"])) ** 2
    )

    dag_plain, dag_markup = format_decimal_pair_by_uncertainty(float(dag["mean"]), float(dag["sem"]), se_sig_figs=2)
    aeg_plain, aeg_markup = format_decimal_pair_by_uncertainty(float(aeg["mean"]), float(aeg["sem"]), se_sig_figs=2)
    pct_plain, pct_markup = format_decimal_pair_by_uncertainty(pct_softening, pct_softening_se, se_sig_figs=2)
    return {
        "placeholders": {
            "dag_pair_plain": dag_plain,
            "dag_pair_markup": dag_markup,
            "aeg_pair_plain": aeg_plain,
            "aeg_pair_markup": aeg_markup,
            "pct_effect_plain": pct_plain,
            "pct_effect_markup": pct_markup,
        },
        "summary": {
            "dag_kc_mean": float(dag["mean"]),
            "dag_kc_sem": float(dag["sem"]),
            "aeg_kc_mean": float(aeg["mean"]),
            "aeg_kc_sem": float(aeg["sem"]),
            "pct_softening": pct_softening,
            "pct_softening_sem": pct_softening_se,
            "dag_n_experiments": int(dag["count"]),
            "aeg_n_experiments": int(aeg["count"]),
        },
        "details": {
            "experiment_means": bilayer_expt.to_dict(orient="records"),
            "summary": summary.to_dict(orient="records"),
        },
    }


def main() -> None:
    args = parse_args()
    with open(args.spec, "r", encoding="utf-8") as handle:
        spec = json.load(handle)

    percent_diff = pd.read_csv(args.percent_diff, sep="\t")
    kc_predictions = pd.read_csv(args.kc_predictions, sep="\t")
    peg_rowwise = pd.read_csv(args.peg_rowwise, sep="\t")
    transition_pairwise = pd.read_csv(args.transition_pairwise, sep="\t")
    bilayer = pd.read_csv(args.bilayer)

    out = {"claims": []}
    for claim in spec["claims"]:
        method = claim["derivation"]["method"]
        if method == "shared_fraction_kc_summary":
            derived = derive_shared_fraction_kc_summary(claim, percent_diff, kc_predictions, peg_rowwise)
        elif method == "transition_energy_claims_shared_fraction":
            derived = derive_transition_energy_claims_shared_fraction(claim, transition_pairwise, percent_diff, kc_predictions)
        elif method == "bilayer_kc_softening":
            derived = derive_bilayer_kc_softening_claim(bilayer)
        else:
            raise ValueError(f"Unsupported claim derivation method: {method}")

        out["claims"].append(
            {
                "id": claim["id"],
                "title": claim.get("title", ""),
                "placeholders": derived["placeholders"],
                "summary": derived["summary"],
                "details": derived["details"],
            }
        )

    ensure_parent(args.output)
    with open(args.output, "w", encoding="utf-8") as handle:
        json.dump(out, handle, indent=2)


if __name__ == "__main__":
    main()
