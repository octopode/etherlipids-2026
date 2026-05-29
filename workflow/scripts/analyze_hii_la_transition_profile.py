from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_hii_la_transition import (
    KC_BRANCH_MAP,
    TRANSITION_LIPIDS,
    build_kc_draws,
    clip_positive,
    fit_c_model,
    predict_c_draws,
    sample_beta_draws,
    summarize_draws,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--global-models", required=True)
    parser.add_argument("--kc-branches", required=True)
    parser.add_argument("--transitions", required=True)
    parser.add_argument("--profile-output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    parser.add_argument("--relaxed-ts-threshold", required=True, type=float)
    parser.add_argument("--kc-branch-label", required=True)
    parser.add_argument("--kc-sem-branch-label", default=None)
    parser.add_argument("--sweep-min", required=True, type=float)
    parser.add_argument("--sweep-max", required=True, type=float)
    parser.add_argument("--sweep-points", required=True, type=int)
    parser.add_argument("--n-draws", required=True, type=int)
    parser.add_argument("--seed", required=True, type=int)
    parser.add_argument("--profile-pressure-min", required=True, type=float)
    parser.add_argument("--profile-pressure-max", required=True, type=float)
    parser.add_argument("--profile-pressure-step", required=True, type=float)
    return parser.parse_args()


def build_pressure_grid(press_min: float, press_max: float, press_step: float) -> np.ndarray:
    n_steps = int(round((press_max - press_min) / press_step))
    return np.linspace(press_min, press_max, n_steps + 1)


def main() -> None:
    args = parse_args()
    if args.kc_branch_label not in KC_BRANCH_MAP:
        raise ValueError(f"Unsupported kc branch label: {args.kc_branch_label}")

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

    softening_values = np.linspace(args.sweep_min, args.sweep_max, args.sweep_points)
    _, kc_base_draws, _ = build_kc_draws(
        global_models=global_models,
        kc_branch_predictions=kc_branch_predictions,
        n_draws=args.n_draws,
        rng=rng,
        softening_values=softening_values,
        kc_branch_label=args.kc_branch_label,
        kc_sem_branch_label=args.kc_sem_branch_label,
    )
    kc_base_by_lipid = {
        "POPE-DAG": kc_base_draws["POPE-DAG_base"],
        "POPE-DEG": kc_base_draws["POPE-DAG_base"],
        "SOPE-DAG": kc_base_draws["SOPE-DAG_base"],
        "SOPE-APG": kc_base_draws["SOPE-DAG_base"],
    }

    pressure_grid = build_pressure_grid(
        args.profile_pressure_min,
        args.profile_pressure_max,
        args.profile_pressure_step,
    )

    profile_draws: dict[tuple[str, float], dict[str, np.ndarray]] = {}
    for lipid_guest in TRANSITION_LIPIDS:
        relaxed_key = f"{lipid_guest}__{relaxed_ts_map[lipid_guest]:.3f}"
        unrelaxed_key = f"{lipid_guest}__{unrelaxed_ts_map[lipid_guest]:.3f}"
        for press_bar in pressure_grid:
            press_draws = np.full(args.n_draws, press_bar, dtype=float)
            c0_draws = predict_c_draws(relaxed_model, beta_relaxed, relaxed_key, press_draws)
            c_draws = predict_c_draws(unrelaxed_model, beta_unrelaxed, unrelaxed_key, press_draws)
            geom_hii = np.square(c_draws - c0_draws)
            geom_la = np.square(c0_draws)
            profile_draws[(lipid_guest, float(press_bar))] = {
                "c_Ainv": c_draws,
                "c0_Ainv": c0_draws,
                "f_ces_hii_kbt_per_A2": kc_base_by_lipid[lipid_guest] * geom_hii,
                "f_ces_la_kbt_per_A2": kc_base_by_lipid[lipid_guest] * geom_la,
                "f_rcs_hii_kbt_per_A2": kc_base_by_lipid[lipid_guest] * (geom_la - geom_hii),
            }

    rows: list[dict[str, object]] = []
    for softening_pct in softening_values:
        modifier_frac = -softening_pct / 100.0
        scale_by_lipid = {
            "POPE-DAG": 1.0,
            "POPE-DEG": 1.0 + modifier_frac,
            "SOPE-DAG": 1.0,
            "SOPE-APG": 1.0 + modifier_frac,
        }
        for lipid_guest in TRANSITION_LIPIDS:
            scale = clip_positive(np.asarray(scale_by_lipid[lipid_guest], dtype=float), floor=0.0)
            for press_bar in pressure_grid:
                draws = profile_draws[(lipid_guest, float(press_bar))]
                row = {
                    "kc_branch_label": args.kc_branch_label,
                    "kc_sem_branch_label": args.kc_sem_branch_label or args.kc_branch_label,
                    "softening_pct": float(softening_pct),
                    "lipid_guest": lipid_guest,
                    "press_bar": float(press_bar),
                }
                row.update(summarize_draws(draws["c_Ainv"], "c_Ainv"))
                row.update(summarize_draws(draws["c0_Ainv"], "c0_Ainv"))
                row.update(summarize_draws(draws["f_ces_hii_kbt_per_A2"] * scale, "f_ces_hii_kbt_per_A2"))
                row.update(summarize_draws(draws["f_ces_la_kbt_per_A2"] * scale, "f_ces_la_kbt_per_A2"))
                row.update(summarize_draws(draws["f_rcs_hii_kbt_per_A2"] * scale, "f_rcs_hii_kbt_per_A2"))
                rows.append(row)

    profile_df = pd.DataFrame(rows).sort_values(["softening_pct", "lipid_guest", "press_bar"])
    output = Path(args.profile_output)
    output.parent.mkdir(parents=True, exist_ok=True)
    profile_df.to_csv(output, sep="\t", index=False)


if __name__ == "__main__":
    main()
