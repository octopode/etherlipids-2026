from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from manuscript_style import BACKBONE_COLORS, CATEGORY_ORDER
from plotting_utils import apply_common_style


BRANCH_MAP = {
    "shared_fraction": ("categorical_shared_fraction", None),
    "shared_fraction_pressure_fraction": ("categorical_shared_fraction_pressure_fraction", None),
    "shared_pressure": ("shared_pressure", None),
    "categorical_peg15": ("categorical_peg", 15.0),
    "categorical_peg60": ("categorical_peg", 60.0),
}

MM_PER_IN = 25.4
PT_PER_IN = 72.0


def mm_to_in(mm: float) -> float:
    return mm / MM_PER_IN


def mm_to_pt(mm: float) -> float:
    return mm * PT_PER_IN / MM_PER_IN


TEXT_PT = 7.0
STROKE_PT = 0.75
X_SPACING_MM = 5.147
CIRCLE_DIAM_MM = 2.134
DIAMOND_DIAM_MM = 2.671
CAP_WIDTH_MM = 3.95
FIG_W_MM = 41.0
AX_W_MM = 5.0 * X_SPACING_MM
AX_LEFT_MM = 13.0
AX_RIGHT_MM = FIG_W_MM - AX_LEFT_MM - AX_W_MM
TOP_MARGIN_MM = 2.0
BOTTOM_MARGIN_MM = 4.0
AX_H_MM = 36.0
FIG_H_MM = TOP_MARGIN_MM + AX_H_MM + BOTTOM_MARGIN_MM
INNER_MARKER_SCALE = 0.825
GREY_SHADE = "0.72"
MAX_BACKGROUND_DODGE_MM = 0.75
MAX_BACKGROUND_DODGE_X = MAX_BACKGROUND_DODGE_MM / X_SPACING_MM


def marker_area_from_diameter_mm(diameter_mm: float) -> float:
    diameter_pt = mm_to_pt(diameter_mm)
    return diameter_pt**2


CIRCLE_AREA = marker_area_from_diameter_mm(CIRCLE_DIAM_MM)
DIAMOND_AREA = marker_area_from_diameter_mm(DIAMOND_DIAM_MM) / 2.0
INNER_CIRCLE_AREA = CIRCLE_AREA * (INNER_MARKER_SCALE**2)
INNER_DIAMOND_AREA = DIAMOND_AREA * (INNER_MARKER_SCALE**2)


def centered_offsets(n: int, max_abs: float) -> list[float]:
    if n <= 1:
        return [0.0]
    return list(np.linspace(-max_abs, max_abs, n))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--bilayer", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def marker_for_headgroup(headgroup: str) -> str:
    return "o" if headgroup == "PE" else "D"


def background_point(ax, x: float, y: float, marker: str, color: str) -> None:
    outer_area = CIRCLE_AREA if marker == "o" else DIAMOND_AREA
    inner_area = INNER_CIRCLE_AREA if marker == "o" else INNER_DIAMOND_AREA
    ax.scatter([x], [y], s=outer_area, marker=marker, facecolor=color, edgecolor="0.55", linewidth=STROKE_PT, zorder=1)
    ax.scatter([x], [y], s=inner_area, marker=marker, facecolor="white", edgecolor="none", alpha=0.8, zorder=2)


def foreground_point(ax, x: float, y: float, yerr: float, marker: str, color: str) -> None:
    marker_area = CIRCLE_AREA if marker == "o" else DIAMOND_AREA
    ax.errorbar(
        [x],
        [y],
        yerr=[[yerr], [yerr]],
        fmt="none",
        ecolor="black",
        elinewidth=STROKE_PT,
        capsize=mm_to_pt(CAP_WIDTH_MM) / 2.0,
        capthick=STROKE_PT,
        zorder=3,
    )
    ax.scatter(
        [x],
        [y],
        s=marker_area,
        marker=marker,
        facecolor=color,
        edgecolor="black",
        linewidth=STROKE_PT,
        zorder=4,
    )


def main() -> None:
    args = parse_args()
    apply_common_style()
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": TEXT_PT,
            "axes.labelsize": TEXT_PT,
            "xtick.labelsize": TEXT_PT,
            "ytick.labelsize": TEXT_PT,
            "legend.fontsize": TEXT_PT,
        }
    )
    predictions = pd.read_csv(args.predictions, sep="\t")
    bilayer = pd.read_csv(args.bilayer)
    if args.branch not in BRANCH_MAP:
        raise ValueError(f"Unsupported branch: {args.branch}")
    model_id, peg_pct = BRANCH_MAP[args.branch]
    predictions = predictions.loc[predictions["model_id"] == model_id].copy()
    if peg_pct is None:
        predictions = predictions.loc[predictions["peg_pct"].isna()].copy()
    else:
        predictions = predictions.loc[np.isclose(predictions["peg_pct"], peg_pct)].copy()
    xpos = {cat: idx for idx, cat in enumerate(CATEGORY_ORDER)}

    fig = plt.figure(figsize=(mm_to_in(FIG_W_MM), mm_to_in(FIG_H_MM)))
    ax = fig.add_axes(
        [
            AX_LEFT_MM / FIG_W_MM,
            BOTTOM_MARGIN_MM / FIG_H_MM,
            AX_W_MM / FIG_W_MM,
            AX_H_MM / FIG_H_MM,
        ]
    )
    bilayer = bilayer.rename(columns={"kc_bi": "k_c_bi", "kc_bi_err": "k_c_bi_err", "lipid": "lipid_guest"})
    bilayer["plot_category"] = bilayer["lipid_guest"].map({"POPC-DAG": "POPx-DAG", "POPC-AEG": "POPx-AEG"})
    bilayer["backbone"] = bilayer["lipid_guest"].map({"POPC-DAG": "DAG", "POPC-AEG": "AEG"})
    bilayer["headgroup"] = "PC"

    bilayer_expt = (
        bilayer.groupby(["lipid_guest", "plot_category", "backbone", "headgroup", "expt"], as_index=False)["k_c_bi"]
        .mean()
    )
    for cat, grp in bilayer_expt.groupby("plot_category", sort=False):
        base_x = xpos[str(cat)]
        offsets = centered_offsets(len(grp), MAX_BACKGROUND_DODGE_X)
        for (_, row), off in zip(grp.iterrows(), offsets):
            background_point(
                ax,
                base_x + off,
                float(row["k_c_bi"]),
                marker_for_headgroup(str(row["headgroup"])),
                BACKBONE_COLORS[str(row["backbone"])],
            )

    bilayer_summary = (
        bilayer_expt.groupby(["lipid_guest", "plot_category", "backbone", "headgroup"], as_index=False)["k_c_bi"]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    bilayer_summary["sem"] = bilayer_summary["std"] / np.sqrt(bilayer_summary["count"])
    for _, row in bilayer_summary.iterrows():
        foreground_point(
            ax,
            xpos[str(row["plot_category"])],
            float(row["mean"]),
            float(row["sem"]) if np.isfinite(row["sem"]) else 0.0,
            marker_for_headgroup(str(row["headgroup"])),
            BACKBONE_COLORS[str(row["backbone"])],
        )

    for _, row in predictions.iterrows():
        x = xpos[str(row["plot_category"])]
        y = float(row["k_c_pred_0bar"])
        yerr = float(row["k_c_pred_0bar_sem"])
        foreground_point(
            ax,
            x,
            y,
            yerr,
            marker_for_headgroup(str(row["headgroup"])),
            BACKBONE_COLORS[str(row["backbone"])],
        )

    for x in xpos.values():
        ax.axvline(x, color=GREY_SHADE, lw=STROKE_PT, zorder=0)
    ax.set_xticks([xpos[x] for x in CATEGORY_ORDER])
    ax.set_xticklabels([""] * len(CATEGORY_ORDER))
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(r"$k_c$ ($k_B T$)", fontsize=TEXT_PT)
    ax.set_xlim(-0.6, len(CATEGORY_ORDER) - 0.4)
    ax.set_ylim(8, 24)
    ax.set_yticks([8, 12, 16, 20, 24])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_linewidth(STROKE_PT)
    ax.tick_params(labelsize=TEXT_PT, width=STROKE_PT, length=3)

    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)


if __name__ == "__main__":
    main()
