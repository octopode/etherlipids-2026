from __future__ import annotations

import argparse
from math import erf, sqrt

import pandas as pd
from statsmodels.stats.multitest import multipletests

from supp_table_utils import (
    add_caption,
    add_table,
    ensure_parent,
    format_docx_number,
    format_docx_value_and_se,
    format_machine_sci,
    lipid_label_rank,
    make_document,
    merge_vertical_runs,
    save_document,
    set_repeat_table_header,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-models", required=True)
    parser.add_argument("--global-models", required=True)
    parser.add_argument("--kc-branches", required=True)
    parser.add_argument("--tsv-output", required=True)
    parser.add_argument("--docx-output", required=True)
    return parser.parse_args()


def normal_two_sided_p(z_value: float) -> float:
    cdf = 0.5 * (1.0 + erf(abs(z_value) / sqrt(2.0)))
    return max(0.0, min(1.0, 2.0 * (1.0 - cdf)))


def format_p_value(p: float) -> str:
    if p <= 2.2e-16:
        return "***"
    if p < 1e-3:
        return format_docx_number(p, sig_figs=2)
    return f"{p:.3g}"


def variable_label(variable: str) -> str:
    return {
        "c0": "-<i>c</i><sub>0</sub>",
        "h_eff": "<i>h</i><sub>eff</sub>",
        "k_c": "<i>k</i><sub>c</sub>",
    }[variable]


def make_ztest_rows(variable: str, entries: dict[str, tuple[float, float]], pairs: list[tuple[str, str]]) -> list[dict]:
    rows = []
    for label_a, label_b in pairs:
        mean_a, se_a = entries[label_a]
        mean_b, se_b = entries[label_b]
        denom = sqrt(se_a**2 + se_b**2)
        z_value = (mean_a - mean_b) / denom
        p_value = normal_two_sided_p(z_value)
        rows.append(
            {
                "variable": variable,
                "condition_a": label_a,
                "condition_b": label_b,
                "value_a": mean_a,
                "se_a": se_a,
                "value_b": mean_b,
                "se_b": se_b,
                "z_value": z_value,
                "p_value": p_value,
            }
        )
    if rows:
        adjusted = multipletests([row["p_value"] for row in rows], method="holm")[1]
        for row, p_adj in zip(rows, adjusted):
            row["p_adj"] = p_adj
    return rows


def main() -> None:
    args = parse_args()
    local_df = pd.read_csv(args.local_models, sep="\t")
    global_df = pd.read_csv(args.global_models, sep="\t")
    kc_df = pd.read_csv(args.kc_branches, sep="\t")

    local_guest = local_df[local_df["metric"] == "c_guest"].copy()
    global_primary = global_df[global_df["model_role"] == "primary"].copy()

    c0_entries = {
        "diacyl SOPC 35°C": (
            -float(local_guest.query("lipid_guest == 'SOPC-DAG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'SOPC-DAG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "plasmenyl SOPC 35°C": (
            -float(local_guest.query("lipid_guest == 'SOPC-APG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'SOPC-APG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "diacyl POPC 35°C": (
            -float(local_guest.query("lipid_guest == 'POPC-DAG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'POPC-DAG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "monoalkyl POPC 35°C": (
            -float(local_guest.query("lipid_guest == 'POPC-AEG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'POPC-AEG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "diacyl SOPE 35°C": (
            -float(local_guest.query("lipid_guest == 'SOPE-DAG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'SOPE-DAG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "plasmenyl SOPE 35°C": (
            -float(local_guest.query("lipid_guest == 'SOPE-APG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'SOPE-APG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "monoalkyl POPE 35°C": (
            -float(local_guest.query("lipid_guest == 'POPE-AEG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'POPE-AEG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "dialkyl POPE 35°C": (
            -float(local_guest.query("lipid_guest == 'POPE-DEG' and temp == 35.0")["pred_mean"].iloc[0]),
            float(local_guest.query("lipid_guest == 'POPE-DEG' and temp == 35.0")["pred_se"].iloc[0]),
        ),
        "diacyl SOPE 75°C": (
            -float(global_primary.query("metric == 'c' and lipid_guest == 'SOPE-DAG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'c' and lipid_guest == 'SOPE-DAG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "plasmenyl SOPE 75°C": (
            -float(global_primary.query("metric == 'c' and lipid_guest == 'SOPE-APG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'c' and lipid_guest == 'SOPE-APG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "monoalkyl POPE 75°C": (
            -float(global_primary.query("metric == 'c' and lipid_guest == 'POPE-AEG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'c' and lipid_guest == 'POPE-AEG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "dialkyl POPE 75°C": (
            -float(global_primary.query("metric == 'c' and lipid_guest == 'POPE-DEG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'c' and lipid_guest == 'POPE-DEG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
    }

    c0_pairs = [
        ("diacyl SOPC 35°C", "plasmenyl SOPC 35°C"),
        ("diacyl POPC 35°C", "monoalkyl POPC 35°C"),
        ("diacyl SOPE 35°C", "diacyl SOPE 75°C"),
        ("diacyl SOPE 35°C", "plasmenyl SOPE 35°C"),
        ("diacyl SOPE 35°C", "plasmenyl SOPE 75°C"),
        ("diacyl SOPE 35°C", "monoalkyl POPE 35°C"),
        ("diacyl SOPE 35°C", "monoalkyl POPE 75°C"),
        ("diacyl SOPE 35°C", "dialkyl POPE 35°C"),
        ("diacyl SOPE 35°C", "dialkyl POPE 75°C"),
        ("diacyl SOPE 75°C", "plasmenyl SOPE 35°C"),
        ("diacyl SOPE 75°C", "plasmenyl SOPE 75°C"),
        ("diacyl SOPE 75°C", "monoalkyl POPE 35°C"),
        ("diacyl SOPE 75°C", "monoalkyl POPE 75°C"),
        ("diacyl SOPE 75°C", "dialkyl POPE 35°C"),
        ("diacyl SOPE 75°C", "dialkyl POPE 75°C"),
        ("plasmenyl SOPE 35°C", "plasmenyl SOPE 75°C"),
        ("monoalkyl POPE 35°C", "monoalkyl POPE 75°C"),
        ("monoalkyl POPE 35°C", "dialkyl POPE 35°C"),
        ("monoalkyl POPE 35°C", "dialkyl POPE 75°C"),
        ("monoalkyl POPE 75°C", "dialkyl POPE 35°C"),
        ("monoalkyl POPE 75°C", "dialkyl POPE 75°C"),
        ("dialkyl POPE 35°C", "dialkyl POPE 75°C"),
    ]

    heff_entries = {
        "diacyl SOPE 75°C": (
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'SOPE-DAG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'SOPE-DAG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "plasmenyl SOPE 75°C": (
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'SOPE-APG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'SOPE-APG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "monoalkyl POPE 75°C": (
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'POPE-AEG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'POPE-AEG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
        "dialkyl POPE 75°C": (
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'POPE-DEG' and ts == 0.12")["pred_mean"].iloc[0]),
            float(global_primary.query("metric == 'h_eff' and lipid_guest == 'POPE-DEG' and ts == 0.12")["pred_se"].iloc[0]),
        ),
    }
    heff_pairs = [
        ("diacyl SOPE 75°C", "plasmenyl SOPE 75°C"),
        ("diacyl SOPE 75°C", "monoalkyl POPE 75°C"),
        ("diacyl SOPE 75°C", "dialkyl POPE 75°C"),
        ("monoalkyl POPE 75°C", "dialkyl POPE 75°C"),
    ]

    kc_rows = []
    kc_specs = [
        ("categorical_shared_fraction_pressure_fraction", None),
    ]
    for model_id, peg_pct in kc_specs:
        query = (kc_df["model_id"] == model_id) & (kc_df["lipid_guest"].isin(["POPE-DAG", "POPE-AEG"]))
        if peg_pct is None:
            query &= kc_df["peg_pct"].isna()
        else:
            query &= kc_df["peg_pct"] == peg_pct
        sub = kc_df.loc[query].copy()
        dag = sub[sub["lipid_guest"] == "POPE-DAG"].iloc[0]
        aeg = sub[sub["lipid_guest"] == "POPE-AEG"].iloc[0]
        mean_a = float(dag["k_c_pred_0bar"])
        se_a = float(dag["k_c_pred_0bar_sem"])
        mean_b = float(aeg["k_c_pred_0bar"])
        se_b = float(aeg["k_c_pred_0bar_sem"])
        denom = sqrt(se_a**2 + se_b**2)
        z_value = (mean_a - mean_b) / denom
        kc_rows.append(
            {
                "variable": "k_c",
                "condition_a": "diacyl POPE 75°C",
                "condition_b": "monoalkyl POPE 75°C",
                "value_a": mean_a,
                "se_a": se_a,
                "value_b": mean_b,
                "se_b": se_b,
                "z_value": z_value,
                "p_value": normal_two_sided_p(z_value),
            }
        )
    if kc_rows:
        adjusted = multipletests([row["p_value"] for row in kc_rows], method="holm")[1]
        for row, p_adj in zip(kc_rows, adjusted):
            row["p_adj"] = p_adj

    all_rows = (
        make_ztest_rows("c0", c0_entries, c0_pairs)
        + make_ztest_rows("h_eff", heff_entries, heff_pairs)
        + kc_rows
    )
    output = pd.DataFrame(all_rows)
    variable_order = {"c0": 0, "h_eff": 1, "k_c": 2}
    output["_variable_order"] = output["variable"].map(variable_order)
    output["_cond_a_order"] = output["condition_a"].map(lipid_label_rank)
    output["_cond_b_order"] = output["condition_b"].map(lipid_label_rank)
    output = output.sort_values(
        ["_variable_order", "_cond_a_order", "_cond_b_order", "condition_a", "condition_b"],
        kind="stable",
    ).drop(columns=["_variable_order", "_cond_a_order", "_cond_b_order"])
    formatted_a = output.apply(lambda r: format_docx_value_and_se(float(r["value_a"]), float(r["se_a"]), uncertainty_sig_figs=2), axis=1)
    formatted_b = output.apply(lambda r: format_docx_value_and_se(float(r["value_b"]), float(r["se_b"]), uncertainty_sig_figs=2), axis=1)
    output["value_a_display"] = [item[0] for item in formatted_a]
    output["se_a_display"] = [item[1] for item in formatted_a]
    output["value_a_reported"] = [item[2] for item in formatted_a]
    output["se_a_reported"] = [item[3] for item in formatted_a]
    output["value_b_display"] = [item[0] for item in formatted_b]
    output["se_b_display"] = [item[1] for item in formatted_b]
    output["value_b_reported"] = [item[2] for item in formatted_b]
    output["se_b_reported"] = [item[3] for item in formatted_b]
    output["p_value_fmt"] = output["p_value"].map(format_p_value)
    output["p_adj_fmt"] = output["p_adj"].map(format_p_value)
    output["p_value_reported"] = output["p_value"].map(lambda x: format_machine_sci(float(x), default_sig_figs=4) if x > 0 else "0.0E+00")
    output["p_adj_reported"] = output["p_adj"].map(lambda x: format_machine_sci(float(x), default_sig_figs=4) if x > 0 else "0.0E+00")
    ensure_parent(args.tsv_output)
    output.to_csv(args.tsv_output, sep="\t", index=False)

    document = make_document("Table S4. Pairwise z-tests comparing mechanical properties across backbone linkage types and temperatures")
    add_caption(
        document,
        "Holm familywise correction was applied separately within each variable block. Only the primary models and branches reflected in Fig. 1 are shown. For k_c, only the directly measured diacyl vs monoalkyl POPE comparison is shown for the primary pressure-dependent shared-fraction branch. Here, *** denotes P ≤ 2.2×10^-16.",
    )
    table = add_table(
        document,
        ["Variable", "Lipid/temp. A", "Lipid/temp. B", "Value A", "SE A", "Value B", "SE B", "z", "P", "P_adj"],
        output.assign(
            variable=lambda df: df["variable"].map(variable_label),
            z_value=lambda df: df["z_value"].map(lambda x: f"{x:.3f}"),
        )[
            ["variable", "condition_a", "condition_b", "value_a_display", "se_a_display", "value_b_display", "se_b_display", "z_value", "p_value_fmt", "p_adj_fmt"]
        ]
        .astype(str)
        .itertuples(index=False, name=None),
    )
    merge_vertical_runs(table, 0)
    set_repeat_table_header(table)
    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
