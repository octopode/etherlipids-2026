from __future__ import annotations

import argparse

import pandas as pd

from sensitivity_table_utils import (
    PARAMETER_LABELS,
    PARAMETER_UNITS,
    SECTION_SPECS,
    ensure_parent,
    format_bound,
    format_machine_bound,
    load_sensitivity_config,
    param_rank,
)
from supp_table_utils import add_caption, add_table, format_docx_number, format_machine_sci, make_document, save_document


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", required=True)
    parser.add_argument("--sensitivity-config", required=True)
    parser.add_argument("--tsv-output", required=True)
    parser.add_argument("--docx-output", required=True)
    return parser.parse_args()


def build_section_rows(summary: pd.DataFrame, sensitivity_config: dict, section_spec: dict) -> tuple[pd.DataFrame, list[list[str]]]:
    section = summary[
        (summary["metric"] == section_spec["metric"]) & (summary["subset"] == section_spec["subset"])
    ].copy()
    rank_series = (
        section.groupby("parameter")["max_abs_pct_delta"].max().sort_values(ascending=False).reset_index()
    )
    rank_lookup = {row.parameter: idx for idx, row in enumerate(rank_series.itertuples(index=False), start=1)}

    machine_rows: list[dict[str, object]] = []
    docx_rows: list[list[str]] = []
    params = sensitivity_config["tier1"]["parameters"]
    ordered_parameters = sorted(section["parameter"].unique(), key=lambda name: (rank_lookup[name], param_rank(name)))
    for parameter in ordered_parameters:
        low_row = section[(section["parameter"] == parameter) & (section["level"] == "low")].iloc[0]
        high_row = section[(section["parameter"] == parameter) & (section["level"] == "high")].iloc[0]
        spec = params[parameter]
        low_pct = 100.0 * float(low_row["max_abs_pct_delta"])
        high_pct = 100.0 * float(high_row["max_abs_pct_delta"])
        machine_rows.append(
            {
                "section": section_spec["label"],
                "section_title": section_spec["title"],
                "parameter": parameter,
                "parameter_label": PARAMETER_LABELS[parameter],
                "units": PARAMETER_UNITS[parameter],
                "low": format_machine_bound(spec["low"]),
                "high": format_machine_bound(spec["high"]),
                "impact_rank": rank_lookup[parameter],
                "low_abs_delta": format_machine_sci(float(low_row["max_abs_delta"]), default_sig_figs=6),
                "high_abs_delta": format_machine_sci(float(high_row["max_abs_delta"]), default_sig_figs=6),
                "low_abs_pct_delta": format_machine_sci(low_pct, default_sig_figs=4),
                "high_abs_pct_delta": format_machine_sci(high_pct, default_sig_figs=4),
            }
        )
        docx_rows.append(
            [
                PARAMETER_LABELS[parameter],
                PARAMETER_UNITS[parameter],
                format_bound(spec["low"]),
                format_bound(spec["high"]),
                str(rank_lookup[parameter]),
                format_docx_number(float(low_row["max_abs_delta"]), sig_figs=3),
                format_docx_number(float(high_row["max_abs_delta"]), sig_figs=3),
                format_docx_number(low_pct, sig_figs=3),
                format_docx_number(high_pct, sig_figs=3),
            ]
        )
    machine_df = pd.DataFrame(machine_rows).sort_values(["section", "impact_rank", "parameter"], ignore_index=True)
    return machine_df, docx_rows


def main() -> None:
    args = parse_args()
    summary = pd.read_csv(args.summary, sep="\t")
    sensitivity_config = load_sensitivity_config(args.sensitivity_config)

    machine_sections: list[pd.DataFrame] = []
    docx_sections: list[tuple[dict, list[list[str]]]] = []
    for section_spec in SECTION_SPECS:
        machine_df, docx_rows = build_section_rows(summary, sensitivity_config, section_spec)
        machine_sections.append(machine_df)
        docx_sections.append((section_spec, docx_rows))

    output = pd.concat(machine_sections, ignore_index=True)
    ensure_parent(args.tsv_output)
    output.to_csv(args.tsv_output, sep="\t", index=False)

    document = make_document("Table S1. Tier 1 sensitivity analysis of individual literature-derived model parameters")
    add_caption(
        document,
        "Impact ranks are based on the larger of the low/high maximal absolute percent effects within each response subset. "
        "Absolute and percent sensitivities are reported as maximal absolute deviations from the central run.",
    )
    headers = [
        "Parameter",
        "Units",
        "Low",
        "High",
        "Impact rank",
        f"Low |Δ| ({SECTION_SPECS[0]['delta_units']})",
        f"High |Δ| ({SECTION_SPECS[0]['delta_units']})",
        "Low |%Δ|",
        "High |%Δ|",
    ]
    for section_spec, docx_rows in docx_sections:
        document.add_paragraph(f"{section_spec['label']} {section_spec['title']}")
        section_headers = headers.copy()
        section_headers[5] = f"Low |Δ| ({section_spec['delta_units']})"
        section_headers[6] = f"High |Δ| ({section_spec['delta_units']})"
        add_table(document, section_headers, docx_rows)

    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
