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
    latex_pair,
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


def pair_rank(pair_key: str) -> tuple[int, int]:
    parameter_a, parameter_b = pair_key.split("|")
    return tuple(sorted((param_rank(parameter_a), param_rank(parameter_b))))


def build_section_rows(summary: pd.DataFrame, sensitivity_config: dict, section_spec: dict) -> tuple[pd.DataFrame, list[list[str]]]:
    section = summary[
        (summary["metric"] == section_spec["metric"]) & (summary["subset"] == section_spec["subset"])
    ].copy()
    pair_ranks = section.groupby("parameter")["max_abs_interaction"].max().sort_values(ascending=False)
    impact_rank = {pair: idx for idx, pair in enumerate(pair_ranks.index, start=1)}
    params = sensitivity_config["tier1"]["parameters"]

    machine_rows: list[dict[str, object]] = []
    docx_rows: list[list[str]] = []
    ordered_pairs = sorted(section["parameter"].unique(), key=lambda name: (impact_rank[name], pair_rank(name)))
    for pair_key in ordered_pairs:
        pair_frame = section[section["parameter"] == pair_key].copy()
        pair_frame["level_key"] = pair_frame["level_a"].str.upper().str[0] + pair_frame["level_b"].str.upper().str[0]
        pair_lookup = {row.level_key: row for row in pair_frame.itertuples(index=False)}
        parameter_a = pair_frame["parameter_a"].iloc[0]
        parameter_b = pair_frame["parameter_b"].iloc[0]
        max_i = max(float(row.max_abs_interaction) for row in pair_lookup.values())
        machine_rows.append(
            {
                "section": section_spec["label"],
                "section_title": section_spec["title"],
                "parameter_pair": pair_key,
                "parameter_pair_label": latex_pair(parameter_a, parameter_b),
                "parameter_a": parameter_a,
                "parameter_b": parameter_b,
                "a_units": PARAMETER_UNITS[parameter_a],
                "a_low": format_machine_bound(params[parameter_a]["low"]),
                "a_high": format_machine_bound(params[parameter_a]["high"]),
                "b_units": PARAMETER_UNITS[parameter_b],
                "b_low": format_machine_bound(params[parameter_b]["low"]),
                "b_high": format_machine_bound(params[parameter_b]["high"]),
                "impact_rank": impact_rank[pair_key],
                "ll_abs_interaction": format_machine_sci(float(pair_lookup["LL"].max_abs_interaction), default_sig_figs=6),
                "lh_abs_interaction": format_machine_sci(float(pair_lookup["LH"].max_abs_interaction), default_sig_figs=6),
                "hl_abs_interaction": format_machine_sci(float(pair_lookup["HL"].max_abs_interaction), default_sig_figs=6),
                "hh_abs_interaction": format_machine_sci(float(pair_lookup["HH"].max_abs_interaction), default_sig_figs=6),
                "max_abs_interaction": format_machine_sci(max_i, default_sig_figs=6),
            }
        )
        docx_rows.append(
            [
                latex_pair(parameter_a, parameter_b),
                PARAMETER_UNITS[parameter_a],
                format_bound(params[parameter_a]["low"]),
                format_bound(params[parameter_a]["high"]),
                PARAMETER_UNITS[parameter_b],
                format_bound(params[parameter_b]["low"]),
                format_bound(params[parameter_b]["high"]),
                str(impact_rank[pair_key]),
                format_docx_number(float(pair_lookup["LL"].max_abs_interaction), sig_figs=3),
                format_docx_number(float(pair_lookup["LH"].max_abs_interaction), sig_figs=3),
                format_docx_number(float(pair_lookup["HL"].max_abs_interaction), sig_figs=3),
                format_docx_number(float(pair_lookup["HH"].max_abs_interaction), sig_figs=3),
                format_docx_number(max_i, sig_figs=3),
            ]
        )

    machine_df = pd.DataFrame(machine_rows).sort_values(["section", "impact_rank", "parameter_pair"], ignore_index=True)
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

    document = make_document("Table S2. Tier 2 sensitivity analysis - pairwise low/high interaction summary for the top four Tier 1 drivers")
    add_caption(
        document,
        "|I| denotes the absolute non-additive interaction magnitude, computed as the deviation of the pairwise perturbation from the sum of the corresponding one-at-a-time perturbations.",
    )
    headers = [
        "Parameter pair",
        "A units",
        "A low",
        "A high",
        "B units",
        "B low",
        "B high",
        "Impact rank",
        "LL |I|",
        "LH |I|",
        "HL |I|",
        "HH |I|",
        "Max |I|",
    ]
    for section_spec, docx_rows in docx_sections:
        document.add_paragraph(f"{section_spec['label']} {section_spec['title']}")
        add_table(document, headers, docx_rows)

    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
