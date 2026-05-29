from __future__ import annotations

import argparse
from typing import Callable

import pandas as pd
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt

from supp_table_utils import (
    MANUSCRIPT_LIPID_ID,
    add_caption,
    ensure_parent,
    format_docx_value_and_se,
    format_machine_sci,
    make_document,
    save_document,
    set_cell_markup,
)


LIPID_ORDER = ["POPE-DAG", "POPE-AEG", "POPE-DEG", "SOPE-DAG", "SOPE-APG"]
SUBHEADERS = ["Mean", "SEM", "Δ vs DAG", "SEM", "% of DAG", "SEM"]
BLOCKS_C0 = [
    ("c0_sim", "<i>c</i><sub>0</sub> sim"),
    ("c0_expt", "<i>c</i><sub>0</sub> expt"),
]

BLOCKS_KC = [
    ("kc_sim", "<i>k</i><sub>c</sub> sim"),
    ("kc_expt", "<i>k</i><sub>c</sub> expt"),
]

BLOCKS_HEFF = [
    ("heff_sim", "<i>h</i><sub>eff</sub> sim"),
    ("heff_expt", "<i>h</i><sub>eff</sub> expt"),
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tcb", required=True)
    parser.add_argument("--md-locs", required=True)
    parser.add_argument("--local-models", required=True)
    parser.add_argument("--global-models", required=True)
    parser.add_argument("--kc-branches", required=True)
    parser.add_argument("--tsv-output", required=True)
    parser.add_argument("--docx-output", required=True)
    return parser.parse_args()


def chain_matched_dag(lipid: str) -> str | None:
    if lipid.startswith("POPE-"):
        return "POPE-DAG"
    if lipid.startswith("SOPE-"):
        return "SOPE-DAG"
    return None


def manuscript_lipid_label(lipid: str) -> str:
    return MANUSCRIPT_LIPID_ID.get(lipid, lipid)


def derive_delta_and_pct(
    lipid: str,
    mean_map: dict[str, float],
    sem_map: dict[str, float],
) -> tuple[float | None, float | None, float | None, float | None]:
    if lipid not in mean_map or lipid not in sem_map:
        return None, None, None, None
    ref_lipid = chain_matched_dag(lipid)
    if ref_lipid is None or ref_lipid not in mean_map or ref_lipid not in sem_map:
        return None, None, None, None

    value = float(mean_map[lipid])
    value_sem = float(sem_map[lipid])
    ref = float(mean_map[ref_lipid])
    ref_sem = float(sem_map[ref_lipid])

    if lipid == ref_lipid:
        return 0.0, 0.0, 100.0, 0.0

    delta = value - ref
    delta_sem = (value_sem**2 + ref_sem**2) ** 0.5
    pct = 100.0 * value / ref
    pct_sem = 100.0 * (((value_sem / ref) ** 2) + (((value * ref_sem) / (ref**2)) ** 2)) ** 0.5
    return delta, delta_sem, pct, pct_sem


def safe_machine(value: float | None, uncertainty: float | None = None) -> str:
    if value is None or pd.isna(value):
        return ""
    if uncertainty is None or pd.isna(uncertainty):
        return format_machine_sci(float(value), default_sig_figs=6)
    return format_machine_sci(float(value), uncertainty=float(uncertainty), uncertainty_sig_figs=2)


def extract_maps(frame: pd.DataFrame, mean_col: str, sem_col: str) -> tuple[dict[str, float], dict[str, float]]:
    return (
        dict(zip(frame["lipid_guest"], frame[mean_col])),
        dict(zip(frame["lipid_guest"], frame[sem_col])),
    )


def add_block(
    row: dict[str, str],
    display_row: dict[str, str],
    prefix: str,
    lipid: str,
    mean_map: dict[str, float],
    sem_map: dict[str, float],
) -> None:
    mean = mean_map.get(lipid)
    sem = sem_map.get(lipid)
    delta, delta_sem, pct, pct_sem = derive_delta_and_pct(lipid, mean_map, sem_map)
    row[f"{prefix}_mean"] = safe_machine(mean, sem)
    row[f"{prefix}_sem"] = safe_machine(sem, sem) if sem is not None else ""
    row[f"{prefix}_delta_from_dag_mean"] = safe_machine(delta, delta_sem)
    row[f"{prefix}_delta_from_dag_sem"] = safe_machine(delta_sem, delta_sem) if delta_sem is not None else ""
    row[f"{prefix}_pct_of_dag"] = safe_machine(pct, pct_sem)
    row[f"{prefix}_pct_of_dag_sem"] = safe_machine(pct_sem, pct_sem) if pct_sem is not None else ""

    if mean is not None and sem is not None and not pd.isna(mean) and not pd.isna(sem):
        mean_display, sem_display, _, _ = format_docx_value_and_se(float(mean), float(sem), uncertainty_sig_figs=2)
        display_row[f"{prefix}_mean"] = mean_display
        display_row[f"{prefix}_sem"] = sem_display
    else:
        display_row[f"{prefix}_mean"] = ""
        display_row[f"{prefix}_sem"] = ""

    if delta is not None and delta_sem is not None and not pd.isna(delta) and not pd.isna(delta_sem):
        delta_display, delta_sem_display, _, _ = format_docx_value_and_se(float(delta), float(delta_sem), uncertainty_sig_figs=2)
        display_row[f"{prefix}_delta_from_dag_mean"] = delta_display
        display_row[f"{prefix}_delta_from_dag_sem"] = delta_sem_display
    else:
        display_row[f"{prefix}_delta_from_dag_mean"] = ""
        display_row[f"{prefix}_delta_from_dag_sem"] = ""

    if pct is not None and pct_sem is not None and not pd.isna(pct) and not pd.isna(pct_sem):
        pct_display, pct_sem_display, _, _ = format_docx_value_and_se(float(pct), float(pct_sem), uncertainty_sig_figs=2)
        display_row[f"{prefix}_pct_of_dag"] = pct_display
        display_row[f"{prefix}_pct_of_dag_sem"] = pct_sem_display
    else:
        display_row[f"{prefix}_pct_of_dag"] = ""
        display_row[f"{prefix}_pct_of_dag_sem"] = ""


def set_cell_markup_small(cell, markup: str, bold: bool = False) -> None:
    set_cell_markup(cell, markup, bold=bold)
    for paragraph in cell.paragraphs:
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for run in paragraph.runs:
            run.font.size = Pt(7.0)


def add_grouped_table(document, title: str, rows: list[dict[str, str]], block_specs: list[tuple[str, str]]) -> None:
    document.add_paragraph(title)
    table = document.add_table(rows=2 + len(rows), cols=1 + 6 * len(block_specs))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    table.autofit = True

    set_cell_markup_small(table.cell(0, 0), "Lipid", bold=True)
    table.cell(0, 0).merge(table.cell(1, 0))

    for block_index, (_, block_label) in enumerate(block_specs):
        start_col = 1 + block_index * 6
        set_cell_markup_small(table.cell(0, start_col), block_label, bold=True)
        table.cell(0, start_col).merge(table.cell(0, start_col + 5))
        for offset, subheader in enumerate(SUBHEADERS):
            set_cell_markup_small(table.cell(1, start_col + offset), subheader, bold=True)

    ordered_keys = []
    for prefix, _ in block_specs:
        ordered_keys.extend(
            [
                f"{prefix}_mean",
                f"{prefix}_sem",
                f"{prefix}_delta_from_dag_mean",
                f"{prefix}_delta_from_dag_sem",
                f"{prefix}_pct_of_dag",
                f"{prefix}_pct_of_dag_sem",
            ]
        )

    for row_index, row in enumerate(rows, start=2):
        set_cell_markup_small(table.cell(row_index, 0), row["lipid"])
        for col_index, key in enumerate(ordered_keys, start=1):
            set_cell_markup_small(table.cell(row_index, col_index), row.get(key, ""))


def main() -> None:
    args = parse_args()
    tcb = pd.read_csv(args.tcb, sep="\t").rename(columns={"Unnamed: 0": "lipid_guest"})
    tcb["c0_sem"] = tcb["c0_sem"].abs()
    md_locs = pd.read_csv(args.md_locs).rename(columns={"lipid": "lipid_guest"})

    local_models = pd.read_csv(args.local_models, sep="\t")
    global_models = pd.read_csv(args.global_models, sep="\t")
    kc_branches = pd.read_csv(args.kc_branches, sep="\t")

    c0_expt = local_models[
        (local_models["metric"] == "c_guest")
        & (local_models["temp"] == 35.0)
        & (local_models["model_type"] == "local_ols")
        & (local_models["pred_press_bar"] == 0.0)
        & (local_models["lipid_guest"].isin(LIPID_ORDER))
    ][["lipid_guest", "pred_mean", "pred_se"]].copy()

    kc_expt = kc_branches[
        (kc_branches["model_id"] == "categorical_shared_fraction_pressure_fraction")
        & (kc_branches["aggregation_method"] == "gls_pooled_across_peg_levels_with_shared_fraction")
        & (kc_branches["lipid_guest"].isin(["POPE-DAG", "POPE-AEG"]))
    ][["lipid_guest", "k_c_pred_0bar", "k_c_pred_0bar_sem"]].copy()
    heff_sim = md_locs[
        (md_locs["var"] == "npln")
        & (md_locs["lipid_guest"].isin(LIPID_ORDER))
    ][["lipid_guest", "val", "err"]].copy()
    heff_expt = global_models[
        (global_models["metric"] == "h_eff")
        & (global_models["model_role"] == "primary")
        & (global_models["pred_press_bar"] == 0.0)
        & (global_models["headgroup"] == "PE")
        & (global_models["lipid_guest"].isin(LIPID_ORDER))
        & (global_models["ts"] == 0.12)
    ][["lipid_guest", "pred_mean", "pred_se"]].copy()

    c0_sim_mean, c0_sim_sem = extract_maps(tcb, "c0_mean", "c0_sem")
    c0_expt_mean, c0_expt_sem = extract_maps(c0_expt, "pred_mean", "pred_se")
    kc_sim_mean, kc_sim_sem = extract_maps(tcb, "kc_mean", "kc_sem")
    kc_expt_mean, kc_expt_sem = extract_maps(kc_expt, "k_c_pred_0bar", "k_c_pred_0bar_sem")
    heff_sim_mean, heff_sim_sem = extract_maps(heff_sim, "val", "err")
    heff_expt_mean, heff_expt_sem = extract_maps(heff_expt, "pred_mean", "pred_se")

    rows: list[dict[str, str]] = []
    display_rows: list[dict[str, str]] = []
    for lipid in LIPID_ORDER:
        row = {"lipid": manuscript_lipid_label(lipid)}
        display_row = {"lipid": manuscript_lipid_label(lipid)}
        add_block(row, display_row, "c0_sim", lipid, c0_sim_mean, c0_sim_sem)
        add_block(row, display_row, "c0_expt", lipid, c0_expt_mean, c0_expt_sem)
        add_block(row, display_row, "kc_sim", lipid, kc_sim_mean, kc_sim_sem)
        add_block(row, display_row, "kc_expt", lipid, kc_expt_mean, kc_expt_sem)
        add_block(row, display_row, "heff_sim", lipid, heff_sim_mean, heff_sim_sem)
        add_block(row, display_row, "heff_expt", lipid, heff_expt_mean, heff_expt_sem)
        rows.append(row)
        display_rows.append(display_row)

    output = pd.DataFrame(rows)
    ensure_parent(args.tsv_output)
    output.to_csv(args.tsv_output, sep="\t", index=False)

    document = make_document("Table S5. Experiment vs. simulation comparisons.")
    section = document.sections[0]
    section.left_margin = Inches(0.45)
    section.right_margin = Inches(0.45)
    add_caption(
        document,
        "Experimental c0 values are the hosted 35°C guest-curvature 0-bar predictions. Experimental kc values are the pooled diacyl and monoalkyl POPE values from the categorical shared-fraction model with a pressure-dependent shared fraction. Simulated h_eff values are neutral-plane distances (npln) from the bilayer midplane at 1 bar. Experimental h_eff values are the 75°C primary global-model 0-bar predictions. Negative c0 SEM signs in the source TCB file were treated as sign errors and converted to absolute magnitudes.",
    )

    add_grouped_table(document, "A. <i>c</i><sub>0</sub>", display_rows, BLOCKS_C0)
    add_grouped_table(document, "B. <i>h</i><sub>eff</sub>", display_rows, BLOCKS_HEFF)
    add_grouped_table(document, "C. <i>k</i><sub>c</sub>", display_rows, BLOCKS_KC)

    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
