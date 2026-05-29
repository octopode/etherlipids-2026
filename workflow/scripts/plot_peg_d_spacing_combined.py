from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from manuscript_style import BACKBONE_COLORS


MM_PER_INCH = 25.4
FIG_W_MM = 180.0
FIG_H_MM = 58.0
LEFT_MM = 14.0
RIGHT_MM = 2.5
TOP_MM = 5.0
BOTTOM_MM = 10.0
WSPACE_AB_MM = 2.75
WSPACE_BC_MM = 7.0
BASE_PT = 7.0
PANEL_LETTER_PT = 9.0
LINEWIDTH = 0.9
FIT_LINEWIDTH = 1.6
KC_FIT_LINEWIDTH = 0.4
KC_ERR_LINEWIDTH = 0.225
MARKER_SIZE = 22.0
PEG_LINESTYLES = {
    0: "-",
    15: (0, (3.0, 1.6)),
    60: (0, (1.0, 1.4)),
}
PANEL_ORDER = ["POPE-DAG", "POPE-AEG"]
PANEL_TITLES = {
    "POPE-DAG": "Diacyl",
    "POPE-AEG": "Monoalkyl",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--fit", required=True)
    parser.add_argument("--points", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def mm_to_in(mm: float) -> float:
    return mm / MM_PER_INCH


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": BASE_PT,
            "axes.titlesize": BASE_PT,
            "axes.labelsize": BASE_PT,
            "xtick.labelsize": BASE_PT,
            "ytick.labelsize": BASE_PT,
            "legend.fontsize": BASE_PT,
            "axes.unicode_minus": True,
            "mathtext.default": "it",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def style_axes(ax: plt.Axes) -> None:
    ax.tick_params(direction="out", width=LINEWIDTH, length=3.2, pad=2.0)
    for spine in ax.spines.values():
        spine.set_linewidth(LINEWIDTH)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def add_panel_letter(ax: plt.Axes, letter: str) -> None:
    ax.text(
        -0.16,
        1.02,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=PANEL_LETTER_PT,
        fontweight="bold",
        fontfamily="Arial",
    )


def build_dag_anchor_prediction(all_pts: pd.DataFrame) -> dict[str, float]:
    anchor = all_pts.loc[(all_pts["lipid_guest"] == "POPE-DAG") & all_pts["is_measured"].astype(bool)].iloc[0]
    target = all_pts.loc[all_pts["lipid_guest"] == "SOPE-DAG"].iloc[0]
    x_anchor = float(anchor["h_eff_0bar"])
    x_anchor_se = float(anchor["h_eff_0bar_se"])
    y_anchor = float(anchor["y_plot"])
    y_anchor_se = float(anchor["yerr_plot"])
    x_target = float(target["h_eff_0bar"])
    x_target_se = float(target["h_eff_0bar_se"])

    a_hat = y_anchor / (x_anchor**2)
    var_a = (y_anchor_se / (x_anchor**2)) ** 2 + ((2.0 * y_anchor * x_anchor_se) / (x_anchor**3)) ** 2
    y_pred = a_hat * (x_target**2)
    var_y_pred = ((x_target**2) ** 2) * var_a + ((2.0 * a_hat * x_target * x_target_se) ** 2)
    return {
        "a_hat": a_hat,
        "x": x_target,
        "x_se": x_target_se,
        "y": y_pred,
        "y_se": float(np.sqrt(var_y_pred)),
    }


def build_kc_heff_panel(ax: plt.Axes, fit_row: pd.Series, pts: pd.DataFrame, all_pts: pd.DataFrame) -> None:
    x_max = max(10.0, float(pts["h_eff_0bar"].max()) * 1.08)
    x = np.linspace(0.0, x_max, 400)
    y = float(fit_row["a_hat"]) * np.square(x)
    dag_pred = build_dag_anchor_prediction(all_pts)
    y_dag_anchor = dag_pred["a_hat"] * np.square(x)
    a_hat_se = float(fit_row["a_hat_se"])
    y_sem_low = np.clip((float(fit_row["a_hat"]) - a_hat_se) * np.square(x), a_min=0.0, a_max=None)
    y_sem_high = (float(fit_row["a_hat"]) + a_hat_se) * np.square(x)
    ax.plot(x, y_dag_anchor, color="white", linewidth=KC_FIT_LINEWIDTH, zorder=0)
    ax.fill_between(x, y_sem_low, y_sem_high, color="0.86", zorder=1)
    ax.plot(x, y, color="black", linewidth=KC_FIT_LINEWIDTH, zorder=2)

    for _, row in pts.iterrows():
        color = BACKBONE_COLORS[str(row["backbone"])]
        ax.errorbar(
            [row["h_eff_0bar"]],
            [row["y_plot"]],
            xerr=[row["h_eff_0bar_se"]],
            yerr=[row["yerr_plot"]],
            fmt="none",
            ecolor="black",
            elinewidth=KC_ERR_LINEWIDTH,
            capsize=3.6,
            capthick=KC_ERR_LINEWIDTH,
            zorder=3,
        )
        ax.scatter(
            [row["h_eff_0bar"]],
            [row["y_plot"]],
            s=MARKER_SIZE,
            facecolor=color,
            edgecolor="black",
            linewidth=LINEWIDTH,
            zorder=4,
        )

    dag_color = BACKBONE_COLORS["DAG"]
    ax.errorbar(
        [dag_pred["x"]],
        [dag_pred["y"]],
        xerr=[dag_pred["x_se"]],
        yerr=[dag_pred["y_se"]],
        fmt="none",
        ecolor="black",
        elinewidth=KC_ERR_LINEWIDTH,
        capsize=3.6,
        capthick=KC_ERR_LINEWIDTH,
        zorder=3,
    )
    ax.scatter(
        [dag_pred["x"]],
        [dag_pred["y"]],
        s=MARKER_SIZE,
        marker="s",
        facecolor=dag_color,
        edgecolor="black",
        linewidth=LINEWIDTH,
        zorder=5,
    )

    ax.set_xlim(0.0, x_max)
    ax.set_ylim(0.0, 15.0)
    ax.set_title(r"Softening vs. $h_{\mathrm{eff}}^2$", pad=2.0)
    ax.set_xlabel(r"$h_{\mathrm{eff}}$ ($\AA$)")
    ax.set_ylabel(r"$k_c$ ($k_B T$)")
    handles = [
        Line2D([0], [0], color="black", linewidth=KC_FIT_LINEWIDTH, label="Shared fit"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="0.6", markeredgecolor="black", markersize=4.5, label="Measured"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=dag_color, markeredgecolor="black", markersize=4.5, label="SOPE-DAG predicted"),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=False, handlelength=2.2)
    style_axes(ax)


def main() -> None:
    args = parse_args()
    setup_style()
    df = pd.read_csv(args.input, sep="\t")
    df = df.loc[df["temp"] == 75].copy()
    fit_df = pd.read_csv(args.fit, sep="\t")
    points_df = pd.read_csv(args.points, sep="\t")
    fit_row = fit_df.loc[fit_df["branch"] == args.branch].iloc[0]
    kc_all_pts = (
        points_df.loc[points_df["branch"] == args.branch]
        .drop_duplicates(subset=["lipid_guest", "h_eff_0bar", "y_plot", "yerr_plot"])
        .sort_values("lipid_guest")
    )
    kc_pts = kc_all_pts.loc[kc_all_pts["is_measured"].astype(bool)].copy()

    fig = plt.figure(figsize=(mm_to_in(FIG_W_MM), mm_to_in(FIG_H_MM)))
    panel_w_mm = (FIG_W_MM - LEFT_MM - RIGHT_MM - WSPACE_AB_MM - WSPACE_BC_MM) / 3.0
    gs = fig.add_gridspec(1, 5, width_ratios=[panel_w_mm, WSPACE_AB_MM, panel_w_mm, WSPACE_BC_MM, panel_w_mm])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 2], sharey=ax_a)
    ax_c = fig.add_subplot(gs[0, 4])

    y_min = float(df["r"].min()) - 0.6
    y_max = float(df["r"].max()) + 0.4

    for idx, (ax, lipid) in enumerate(zip([ax_a, ax_b], PANEL_ORDER)):
        lipid_df = df.loc[df["lipid_guest"] == lipid].copy()
        base_color = BACKBONE_COLORS["DAG" if lipid.endswith("DAG") else "AEG"]
        for pct_peg in [0, 15, 60]:
            series = lipid_df.loc[lipid_df["pct_peg"] == pct_peg].copy()
            if series.empty:
                continue
            regression_df = series.groupby("press", as_index=False)["r"].mean().sort_values("press")
            slope, intercept = np.polyfit(regression_df["press"], regression_df["r"], deg=1)
            x_line = np.linspace(float(series["press"].min()), float(series["press"].max()), 200)
            ax.plot(
                x_line,
                intercept + slope * x_line,
                color=base_color,
                linewidth=FIT_LINEWIDTH,
                linestyle=PEG_LINESTYLES[pct_peg],
                zorder=2,
            )
            ax.scatter(
                series["press"],
                series["r"],
                s=MARKER_SIZE,
                facecolor=(1.0, 1.0, 1.0, 0.0),
                edgecolor="0.15",
                linewidth=LINEWIDTH,
                zorder=3,
            )
        ax.set_title(PANEL_TITLES[lipid], pad=2.0)
        ax.set_xlabel("Hydrostatic pressure (bar)")
        ax.set_ylim(y_min, y_max)
        ax.set_xlim(-10, 1010)
        ax.set_xticks([0, 500, 1000])
        style_axes(ax)
        add_panel_letter(ax, chr(ord("A") + idx))

    ax_a.set_ylabel(r"Pivotal-plane radius $r$ ($\mathrm{\AA}$)")
    ax_b.tick_params(labelleft=False)
    peg_handles = [
        Line2D([0], [0], color="black", linewidth=FIT_LINEWIDTH, linestyle=PEG_LINESTYLES[pct], label=label)
        for pct, label in [(0, "0% PEG"), (15, "15% PEG"), (60, "60% PEG")]
    ]
    ax_a.legend(handles=peg_handles, loc="center", bbox_to_anchor=(0.60, 0.33), frameon=False, handlelength=2.8)

    build_kc_heff_panel(ax_c, fit_row, kc_pts, kc_all_pts)
    add_panel_letter(ax_c, "C")

    fig.subplots_adjust(
        left=LEFT_MM / FIG_W_MM,
        right=1.0 - (RIGHT_MM / FIG_W_MM),
        top=1.0 - (TOP_MM / FIG_H_MM),
        bottom=BOTTOM_MM / FIG_H_MM,
    )
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)


if __name__ == "__main__":
    main()
