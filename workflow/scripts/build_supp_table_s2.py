from __future__ import annotations

import argparse
import re

import pandas as pd

from supp_table_utils import (
    add_caption,
    add_table,
    ensure_parent,
    format_docx_number,
    format_docx_value_and_se,
    format_machine_sci,
    lipid_code_rank,
    lipid_label_rank,
    make_document,
    merge_vertical_runs,
    save_document,
    set_repeat_table_header,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--coeffs", required=True)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--local-models", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--tsv-output", required=True)
    parser.add_argument("--docx-output", required=True)
    return parser.parse_args()


def pretty_term(term: str) -> tuple[str, str]:
    if term == "press":
        return "common term", "Pressure slope"
    if "I(press**2)" in term or "I(press ** 2)" in term:
        return "common term", "Pressure quadratic term"
    match = re.match(r"C\(lipid_ts\)\[(.+)__([0-9.]+)\]", term)
    if match:
        lipid = match.group(1)
        ts = float(match.group(2))
        return "0-bar condition estimate", f"{lipid}, TS={ts:.2f}"
    return "coefficient", term


def lipid_ts_label(lipid: str, ts: float) -> str:
    lipid_map = {
        "POPE-AEG": "monoalkyl POPE",
        "POPE-DAG": "diacyl POPE",
        "POPE-DEG": "dialkyl POPE",
        "SOPE-APG": "plasmenyl SOPE",
        "SOPE-DAG": "diacyl SOPE",
        "POPC-DAG": "diacyl POPC",
        "POPC-AEG": "monoalkyl POPC",
        "SOPC-DAG": "diacyl SOPC",
        "SOPC-APG": "plasmenyl SOPC",
    }
    return f"{lipid_map.get(lipid, lipid)}, {round(float(ts) * 100):.0f}% w/w TS"

def main() -> None:
    args = parse_args()
    coeffs = pd.read_csv(args.coeffs, sep="\t")
    predictions = pd.read_csv(args.predictions, sep="\t")
    local_models = pd.read_csv(args.local_models, sep="\t")
    summary = pd.read_csv(args.summary, sep="\t")

    primary_coeffs = coeffs[
        (coeffs["model_role"] == "primary")
        & (~coeffs["term"].astype(str).str.startswith("__"))
        & (coeffs["lipid_guest"].isna())
        & (coeffs["samp"].isna())
        & (coeffs["pdir"].isna())
    ].copy()
    primary_predictions = predictions[predictions["model_role"] == "primary"].copy()
    primary_summary = summary[summary["model_role"] == "primary"].copy()

    summary_rows = []
    for _, row in primary_summary.iterrows():
        summary_rows.extend(
            [
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "formula",
                    "label": "Model formula",
                    "estimate_value": "",
                    "std_error_value": "",
                    "estimate_display": row["model_formula"],
                    "std_error_display": "",
                    "units_or_notes": row["response_scale"],
                },
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "fit metric",
                    "label": "n rows",
                    "estimate_value": format_machine_sci(float(row["n_rows"]), default_sig_figs=3),
                    "std_error_value": "",
                    "estimate_display": f"{int(row['n_rows'])}",
                    "std_error_display": "",
                    "units_or_notes": "",
                },
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "fit metric",
                    "label": "RMSE",
                    "estimate_value": format_machine_sci(float(row["rmse"]), default_sig_figs=3),
                    "std_error_value": "",
                    "estimate_display": format_docx_number(float(row["rmse"]), sig_figs=3),
                    "std_error_display": "",
                    "units_or_notes": "",
                },
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "fit metric",
                    "label": "Weighted RMSE",
                    "estimate_value": format_machine_sci(float(row["weighted_rmse"]), default_sig_figs=3),
                    "std_error_value": "",
                    "estimate_display": format_docx_number(float(row["weighted_rmse"]), sig_figs=3),
                    "std_error_display": "",
                    "units_or_notes": "",
                },
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "fit metric",
                    "label": "Pseudo-AICc",
                    "estimate_value": format_machine_sci(float(row["pseudo_aicc_orig"]), default_sig_figs=5),
                    "std_error_value": "",
                    "estimate_display": format_docx_number(float(row["pseudo_aicc_orig"]), sig_figs=5),
                    "std_error_display": "",
                    "units_or_notes": "",
                },
                {
                    "section": "model summary",
                    "response": row["metric"],
                    "entry_type": "fit metric",
                    "label": "Weighted RSS",
                    "estimate_value": format_machine_sci(float(row["weighted_rss_orig"]), default_sig_figs=3),
                    "std_error_value": "",
                    "estimate_display": format_docx_number(float(row["weighted_rss_orig"]), sig_figs=3),
                    "std_error_display": "",
                    "units_or_notes": "",
                },
            ]
        )

    coeff_rows = []
    for _, row in primary_coeffs.iterrows():
        entry_type, label = pretty_term(row["term"])
        units = "<i>c</i><sub>0</sub> (Å<sup>-1</sup>)" if row["metric"] == "c" and entry_type == "0-bar condition estimate" else "log(<i>h</i><sub>eff</sub>) intercept"
        if label == "Pressure slope":
            units = "Å<sup>-1</sup> bar<sup>-1</sup>" if row["metric"] == "c" else "log(<i>h</i><sub>eff</sub>) bar<sup>-1</sup>"
            if row["response_scale"] == "log":
                units = "log(<i>h</i><sub>eff</sub>) bar<sup>-1</sup>"
        if label == "Pressure quadratic term":
            units = "log(<i>h</i><sub>eff</sub>) bar<sup>-2</sup>"
        if entry_type == "0-bar condition estimate":
            match = re.match(r"(.+), TS=([0-9.]+)", label)
            if match:
                label = lipid_ts_label(match.group(1), float(match.group(2)))
        estimate_display, std_error_display, estimate_value, std_error_value = format_docx_value_and_se(
            float(row["estimate"]), float(row["std_error"]), uncertainty_sig_figs=2
        )
        coeff_rows.append(
            {
                "section": "raw coefficients",
                "response": row["metric"],
                "entry_type": entry_type,
                "label": label,
                "estimate_value": estimate_value,
                "std_error_value": std_error_value,
                "estimate_display": estimate_display,
                "std_error_display": std_error_display,
                "units_or_notes": units,
                "_ts_order": float(match.group(2)) if entry_type == "0-bar condition estimate" and match else float("nan"),
            }
        )

    prediction_rows = []
    for _, row in primary_predictions.sort_values(
        by=["metric", "ts", "lipid_guest"],
        key=lambda col: col.map(lipid_code_rank) if col.name == "lipid_guest" else col,
    ).iterrows():
        estimate_display, std_error_display, estimate_value, std_error_value = format_docx_value_and_se(
            float(row["pred_mean"]), float(row["pred_se"]), uncertainty_sig_figs=2
        )
        prediction_rows.append(
            {
                "section": "0-bar predictions",
                "response": row["metric"],
                "entry_type": "prediction",
                "label": lipid_ts_label(row["lipid_guest"], float(row["ts"])),
                "estimate_value": estimate_value,
                "std_error_value": std_error_value,
                "estimate_display": estimate_display,
                "std_error_display": std_error_display,
                "units_or_notes": "<i>c</i><sub>0</sub> at 0 bar (Å<sup>-1</sup>)" if row["metric"] == "c" else "<i>h</i><sub>eff</sub> at 0 bar (Å)",
                "_ts_order": float(row["ts"]),
            }
        )

    guest_local = local_models[
        (local_models["metric"] == "c_guest")
        & (local_models["temp"] == 35.0)
        & (local_models["model_type"] == "local_ols")
        & (local_models["pred_press_bar"] == 0.0)
    ].copy()

    guest_prediction_rows = []
    for _, row in guest_local.sort_values(
        by=["lipid_guest"],
        key=lambda col: col.map(lipid_code_rank) if col.name == "lipid_guest" else col,
    ).iterrows():
        estimate_display, std_error_display, estimate_value, std_error_value = format_docx_value_and_se(
            float(row["pred_mean"]), float(row["pred_se"]), uncertainty_sig_figs=2
        )
        guest_prediction_rows.append(
            {
                "section": "35C hosted guest-c0 predictions",
                "response": "c_guest",
                "entry_type": "prediction",
                "label": lipid_ts_label(row["lipid_guest"], float(row["ts"])),
                "estimate_value": estimate_value,
                "std_error_value": std_error_value,
                "estimate_display": estimate_display,
                "std_error_display": std_error_display,
                "units_or_notes": "Guest <i>c</i><sub>0</sub> at 0 bar and 35°C (Å<sup>-1</sup>)",
                "_ts_order": float(row["ts"]),
            }
        )

    output = pd.DataFrame(summary_rows + coeff_rows + prediction_rows + guest_prediction_rows)
    response_order = {"c": 0, "h_eff": 1}
    section_order = {"model summary": 0, "raw coefficients": 1, "0-bar predictions": 2, "35C hosted guest-c0 predictions": 3}
    entry_order = {"formula": 0, "fit metric": 1, "0-bar condition estimate": 2, "common term": 3, "prediction": 4}
    output["_section_order"] = output["section"].map(section_order)
    output["_response_order"] = output["response"].map(response_order)
    output["_entry_order"] = output["entry_type"].map(entry_order).fillna(9)
    output["_lipid_rank"] = output["label"].map(lipid_label_rank)
    output = output.sort_values(
        ["_section_order", "_response_order", "_entry_order", "_lipid_rank", "_ts_order", "label"],
        kind="stable",
    ).drop(columns=["_section_order", "_response_order", "_entry_order", "_lipid_rank", "_ts_order"], errors="ignore")
    ensure_parent(args.tsv_output)
    output.to_csv(args.tsv_output, sep="\t", index=False)

    document = make_document("Table S3. Model specifications, fitted parameters, and predictions")
    add_caption(
        document,
        "The c model is the primary masked weighted robust linear fit. The h_eff model is the primary log-scale weighted robust quadratic fit. Predicted 0-bar values are back-transformed for h_eff. Hosted 35°C guest-c0 values are local OLS 0-bar predictions from the hosted branch.",
    )
    for section in ["model summary", "raw coefficients", "0-bar predictions", "35C hosted guest-c0 predictions"]:
        section_df = output[output["section"] == section]
        document.add_paragraph(section.title())
        table = add_table(
            document,
            ["Response", "Entry type", "Label", "Estimate", "SE", "Units / notes"],
            section_df[["response", "entry_type", "label", "estimate_display", "std_error_display", "units_or_notes"]].astype(str).itertuples(index=False, name=None),
        )
        merge_vertical_runs(table, 0)
        set_repeat_table_header(table)
    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
