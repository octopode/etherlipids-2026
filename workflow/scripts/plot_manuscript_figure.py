from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pandas as pd

from manuscript_style import BACKBONE_COLORS, CATEGORY_ORDER
from plotting_utils import apply_common_style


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
TOP_MARGIN_MM = 8.5
BOTTOM_MARGIN_MM = 4.0
PANEL_GAP_MM = 4.5
PANEL_A_H_MM = 42.0
PANEL_B_H_MM = 22.5
FIG_H_MM = TOP_MARGIN_MM + PANEL_A_H_MM + PANEL_GAP_MM + PANEL_B_H_MM + BOTTOM_MARGIN_MM
INNER_MARKER_SCALE = 0.825
GREY_SHADE = "0.72"
MAX_BACKGROUND_DODGE_MM = 0.75
MAX_BACKGROUND_DODGE_X = MAX_BACKGROUND_DODGE_MM / X_SPACING_MM


def marker_area_from_diameter_mm(diameter_mm: float) -> float:
    diameter_pt = mm_to_pt(diameter_mm)
    return diameter_pt**2


CIRCLE_AREA = marker_area_from_diameter_mm(CIRCLE_DIAM_MM)
# For scatter marker="D", s corresponds to the square area before rotation.
# To target a vertex-to-vertex width/height of DIAMOND_DIAM_MM, use side = d/sqrt(2),
# so s = side^2 = d^2 / 2 in pt^2.
DIAMOND_AREA = marker_area_from_diameter_mm(DIAMOND_DIAM_MM) / 2.0
INNER_CIRCLE_AREA = CIRCLE_AREA * (INNER_MARKER_SCALE**2)
INNER_DIAMOND_AREA = DIAMOND_AREA * (INNER_MARKER_SCALE**2)


def centered_offsets(n: int, max_abs: float) -> list[float]:
    if n <= 1:
        return [0.0]
    return list(pd.Series(range(n)).sub((n - 1) / 2).mul((2 * max_abs) / (n - 1)))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-models", required=True)
    parser.add_argument("--global-models", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def marker_for_headgroup(headgroup: str) -> str:
    return "o" if headgroup == "PE" else "D"


def background_point(ax, x: float, y: float, marker: str, color: str) -> None:
    outer_area = CIRCLE_AREA if marker == "o" else DIAMOND_AREA
    inner_area = INNER_CIRCLE_AREA if marker == "o" else INNER_DIAMOND_AREA
    ax.scatter([x], [y], s=outer_area, marker=marker, facecolor=color, edgecolor="0.55", linewidth=STROKE_PT, zorder=2)
    ax.scatter([x], [y], s=inner_area, marker=marker, facecolor="white", edgecolor="none", alpha=0.8, zorder=3)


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
        zorder=4,
    )
    ax.scatter([x], [y], s=marker_area, marker=marker, facecolor=color, edgecolor="black", linewidth=STROKE_PT, zorder=5)


def symmetric_limits(values: pd.Series, floor_pad: float, ceil_pad: float) -> tuple[float, float]:
    low = float(values.min()) - floor_pad
    high = float(values.max()) + ceil_pad
    return low, high


def add_chain_group_headers(ax, xpos: dict[str, float]) -> None:
    ax.text((xpos["SOPx-DAG"] + xpos["SOPx-APG"]) / 2, 1.06, "18:0/18:1", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=TEXT_PT)
    ax.text((xpos["POPx-DAG"] + xpos["POPx-DEG"]) / 2, 1.06, "16:0/18:1", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=TEXT_PT)
    for start, end in [("SOPx-DAG", "SOPx-APG"), ("POPx-DAG", "POPx-DEG")]:
        x0 = xpos[start] - 0.3
        x1 = xpos[end] + 0.3
        y = 1.03
        ax.plot([x0, x0, x1, x1], [y, y + 0.01, y + 0.01, y], transform=ax.get_xaxis_transform(), color="0.25", lw=STROKE_PT, clip_on=False)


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
    local_df = pd.read_csv(args.local_models, sep="\t")
    global_df = pd.read_csv(args.global_models, sep="\t")
    if "model_role" in global_df.columns:
        global_df = global_df[global_df["model_role"] == "primary"].copy()

    xpos = {cat: idx for idx, cat in enumerate(CATEGORY_ORDER)}
    fig = plt.figure(figsize=(mm_to_in(FIG_W_MM), mm_to_in(FIG_H_MM)))
    ax_left = AX_LEFT_MM / FIG_W_MM
    ax_width = AX_W_MM / FIG_W_MM
    ax_b_bottom = BOTTOM_MARGIN_MM / FIG_H_MM
    ax_b_height = PANEL_B_H_MM / FIG_H_MM
    ax_a_bottom = (BOTTOM_MARGIN_MM + PANEL_B_H_MM + PANEL_GAP_MM) / FIG_H_MM
    ax_a_height = PANEL_A_H_MM / FIG_H_MM
    ax_a = fig.add_axes([ax_left, ax_a_bottom, ax_width, ax_a_height])
    ax_b = fig.add_axes([ax_left, ax_b_bottom, ax_width, ax_b_height], sharex=ax_a)

    # Panel A
    ax_a.add_patch(Rectangle((-0.55, -0.022), 5.55, 0.0605, facecolor="0.86", edgecolor="none", zorder=0))
    ax_a.text(4.82, 0.008, "35 °C (DOPE-hosted)", rotation=90, ha="center", va="center", fontsize=TEXT_PT)

    local_nonhost = local_df[(local_df["metric"] == "c") & (local_df["temp"] == 75) & (local_df["ts"] > 0.1)].copy()
    local_nonhost["plot_y"] = -local_nonhost["pred_mean"]
    for cat, grp in local_nonhost.groupby("plot_category"):
        base_x = xpos[cat]
        offsets = centered_offsets(len(grp), MAX_BACKGROUND_DODGE_X)
        for (_, row), off in zip(grp.iterrows(), offsets):
            background_point(ax_a, base_x + off, row["plot_y"], marker_for_headgroup(row["headgroup"]), BACKBONE_COLORS[row["backbone"]])

    global_nonhost = global_df[(global_df["metric"] == "c") & (global_df["ts"] > 0.1)].copy()
    global_nonhost["plot_y"] = -global_nonhost["pred_mean"]
    for _, row in global_nonhost.iterrows():
        foreground_point(ax_a, xpos[row["plot_category"]], row["plot_y"], row["pred_se"], marker_for_headgroup(row["headgroup"]), BACKBONE_COLORS[row["backbone"]])

    guest_local = local_df[(local_df["metric"] == "c_guest") & (local_df["temp"] == 35)].copy()
    guest_local["plot_y"] = -guest_local["pred_mean"]
    for _, row in guest_local.iterrows():
        foreground_point(ax_a, xpos[row["plot_category"]], row["plot_y"], row["pred_se"], marker_for_headgroup(row["headgroup"]), BACKBONE_COLORS[row["backbone"]])

    ax_a_values = pd.concat([local_nonhost["plot_y"], global_nonhost["plot_y"], guest_local["plot_y"]], ignore_index=True)
    ax_a.set_ylabel(r"$-c_0$ ($\mathrm{\AA}^{-1}$)", fontsize=TEXT_PT)
    ax_a.set_ylim(-0.02, 0.045)
    ax_a.set_yticks([-0.02, 0.0, 0.02, 0.04])
    ax_a.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_a.text(-0.22, 1.02, "A", transform=ax_a.transAxes, fontsize=TEXT_PT, fontweight="bold", va="bottom")
    add_chain_group_headers(ax_a, xpos)

    # Panel B
    local_h = local_df[(local_df["metric"] == "h_eff") & (local_df["temp"] == 75) & (local_df["ts"] > 0.1)].copy()
    for cat, grp in local_h.groupby("plot_category"):
        base_x = xpos[cat]
        offsets = centered_offsets(len(grp), MAX_BACKGROUND_DODGE_X)
        for (_, row), off in zip(grp.iterrows(), offsets):
            background_point(ax_b, base_x + off, row["pred_mean"], marker_for_headgroup(row["headgroup"]), BACKBONE_COLORS[row["backbone"]])

    global_h = global_df[(global_df["metric"] == "h_eff") & (global_df["ts"] > 0.1)].copy()
    for _, row in global_h.iterrows():
        foreground_point(ax_b, xpos[row["plot_category"]], row["pred_mean"], row["pred_se"], marker_for_headgroup(row["headgroup"]), BACKBONE_COLORS[row["backbone"]])

    ax_b.set_ylabel(r"$h_{\mathrm{eff}}$ ($\mathrm{\AA}$)", fontsize=TEXT_PT)
    ax_b.set_ylim(8.0, 9.5)
    ax_b.set_yticks([8.0, 8.5, 9.0, 9.5])
    ax_b.set_xticks([xpos[x] for x in CATEGORY_ORDER])
    ax_b.set_xticklabels([""] * len(CATEGORY_ORDER))
    ax_b.tick_params(axis="x", length=0)
    ax_b.text(-0.22, 1.00, "B", transform=ax_b.transAxes, fontsize=TEXT_PT, fontweight="bold", va="bottom")

    for ax in [ax_a, ax_b]:
        for x in xpos.values():
            ax.axvline(x, color=GREY_SHADE, lw=STROKE_PT, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["bottom"].set_visible(False)
        ax.spines["left"].set_linewidth(STROKE_PT)
        ax.tick_params(labelsize=TEXT_PT, width=STROKE_PT, length=3)
        ax.set_xlim(-0.5, 4.5)

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="black", markeredgewidth=STROKE_PT, markersize=mm_to_pt(CIRCLE_DIAM_MM), label="PE"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="white", markeredgecolor="black", markeredgewidth=STROKE_PT, markersize=mm_to_pt(DIAMOND_DIAM_MM), label="PC"),
    ]
    ax_a.legend(handles=legend_handles, frameon=False, loc="upper left", bbox_to_anchor=(-0.02, -0.20), ncol=2)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output)


if __name__ == "__main__":
    main()
