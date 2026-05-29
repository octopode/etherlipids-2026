from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from manuscript_style import BACKBONE_COLORS
from transition_scenario_utils import get_softening_reference, interpolate_metric_with_scenario_sem


MM_PER_INCH = 25.4
FIG_W_MM = 88.0
PANEL_D_H_MM = 88.0
PANEL_E_H_MM = 40.0
TOP_MM = 3.0
BOTTOM_MM = 5.0
GAP_MM = 8.0
LEFT_MM = 20.0
RIGHT_MM = 2.0
FIG_H_MM = TOP_MM + PANEL_D_H_MM + GAP_MM + PANEL_E_H_MM + BOTTOM_MM

BASE_PT = 7.0
VALUE_PT = 8.2
PANEL_LETTER_PT = 19.0
HEADER_PT = 7.4
LINEWIDTH = 0.9
ERR_LINEWIDTH = 1.25
REG_LINEWIDTH = 1.4
RCS_COLOR = "#E36C00"
CES_COLOR = "#7A74B8"
BAND_COLOR = "#D0D0D0"

SUBSTITUTIONS = [
    {
        "comparison_id": "SOPE-DAG_minus_POPE-DAG",
        "header": "Diacyl\nC$_{16}\\to$C$_{18}$",
        "color": BACKBONE_COLORS["DAG"],
    },
    {
        "comparison_id": "POPE-DEG_minus_POPE-DAG",
        "header": "Diacyl\n$\\downarrow$\nDialkyl",
        "color": BACKBONE_COLORS["DEG"],
    },
    {
        "comparison_id": "SOPE-APG_minus_SOPE-DAG",
        "header": "Diacyl\n$\\downarrow$\nPlasmenyl",
        "color": BACKBONE_COLORS["APG"],
    },
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--percent-diff", required=True)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--sweep-value", required=True, type=float)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def mm_to_in(mm: float) -> float:
    return mm / MM_PER_INCH


def round_to_uncertainty(value: float, uncertainty: float) -> tuple[float, float, int]:
    if not np.isfinite(uncertainty) or uncertainty <= 0:
        return value, uncertainty, 1
    exponent = math.floor(math.log10(abs(uncertainty)))
    leading = abs(uncertainty) / (10**exponent)
    sig_figs = 1 if leading >= 3 else 2
    decimals = max(0, sig_figs - 1 - exponent)
    rounded_unc = round(uncertainty, decimals)
    rounded_val = round(value, decimals)
    return rounded_val, rounded_unc, decimals


def format_pm(value: float, uncertainty: float) -> str:
    rounded_val, rounded_unc, decimals = round_to_uncertainty(value, uncertainty)
    return f"{rounded_val:.{decimals}f} ± {rounded_unc:.{decimals}f}"


def build_stats(
    df: pd.DataFrame,
    scenario_pct: float,
    scenario_sem: float,
) -> list[dict[str, float | str]]:
    stats: list[dict[str, float | str]] = []
    for spec in SUBSTITUTIONS:
        comparison_id = spec["comparison_id"]
        block = df.loc[df["comparison_id"] == comparison_id].sort_values("softening_pct")
        ces = interpolate_metric_with_scenario_sem(
            block,
            "delta_delta_f_ces_la_mid_kbt_per_A2",
            scenario_pct,
            scenario_sem,
        )
        rcs = interpolate_metric_with_scenario_sem(
            block,
            "delta_delta_f_rcs_hii_kbt_per_A2",
            scenario_pct,
            scenario_sem,
        )
        mech = interpolate_metric_with_scenario_sem(
            block,
            "delta_delta_f_mech_kbt_per_A2",
            scenario_pct,
            scenario_sem,
        )
        dp = interpolate_metric_with_scenario_sem(
            block,
            "delta_ptrans_bar",
            scenario_pct,
            scenario_sem,
        )
        stats.append(
            {
                "comparison_id": comparison_id,
                "header": spec["header"],
                "color": spec["color"],
                "ces_mean": 1e3 * float(ces["mean"]),
                "ces_sd": 1e3 * float(ces["total_sd"]),
                "rcs_mean": 1e3 * float(rcs["mean"]),
                "rcs_sd": 1e3 * float(rcs["total_sd"]),
                "mech_mean": 1e3 * float(mech["mean"]),
                "mech_sd": 1e3 * float(mech["total_sd"]),
                "dp_mean": 1e-3 * float(dp["mean"]),
                "dp_sd": 1e-3 * float(dp["total_sd"]),
            }
        )
    return stats


def style_axes(ax: plt.Axes) -> None:
    ax.tick_params(direction="out", width=LINEWIDTH, length=4.0, labelsize=BASE_PT)
    for spine in ax.spines.values():
        spine.set_linewidth(LINEWIDTH)


def draw_side_arrows(ax: plt.Axes) -> None:
    purple_x = -0.21
    orange_x = -0.21
    ax.annotate(
        "",
        xy=(purple_x, 0.84),
        xytext=(purple_x, 0.73),
        xycoords=ax.transAxes,
        arrowprops=dict(
            facecolor=CES_COLOR,
            edgecolor=CES_COLOR,
            width=1.5,
            headwidth=10,
            headlength=12,
        ),
    )
    ax.text(
        -0.115,
        0.79,
        "destabilizing $L_\\alpha$",
        transform=ax.transAxes,
        rotation=90,
        va="center",
        ha="center",
        color=CES_COLOR,
        fontsize=BASE_PT,
    )
    ax.annotate(
        "",
        xy=(orange_x, 0.04),
        xytext=(orange_x, 0.23),
        xycoords=ax.transAxes,
        arrowprops=dict(
            facecolor=RCS_COLOR,
            edgecolor=RCS_COLOR,
            width=1.5,
            headwidth=10,
            headlength=12,
        ),
    )
    ax.text(
        -0.115,
        0.14,
        "stabilizing $H_{\\mathrm{II}}$",
        transform=ax.transAxes,
        rotation=90,
        va="center",
        ha="center",
        color=RCS_COLOR,
        fontsize=BASE_PT,
    )


def plot_panel_d(ax: plt.Axes, stats: list[dict[str, float | str]]) -> None:
    ces_vals = [float(row["ces_mean"]) + float(row["ces_sd"]) for row in stats]
    rcs_vals = [float(row["rcs_mean"]) - float(row["rcs_sd"]) for row in stats]
    mech_endpoints = [float(row["ces_mean"]) for row in stats] + [float(row["rcs_mean"]) for row in stats]
    data_top = max(max(ces_vals), max(mech_endpoints), 0.0)
    data_bottom = min(min(rcs_vals), min(mech_endpoints), 0.0)
    data_range = max(data_top - data_bottom, 1.0)
    top_pad = 0.12 * data_range
    bottom_pad = 0.10 * data_range

    body_y0 = data_bottom - bottom_pad
    body_y1 = data_top + top_pad + 0.22 * data_range
    header_h = 0.16 * data_range
    header_y0 = body_y1
    header_y1 = header_y0 + header_h
    value_y = body_y1 - 0.09 * data_range

    ax.set_xlim(0.0, 3.0)
    ax.set_ylim(body_y0, header_y1)

    centers = np.array([0.5, 1.5, 2.5], dtype=float)
    body_w = 0.9
    bar_w = 0.24
    bar_dx = 0.14
    mech_dx = 0.30

    ax.axhline(0.0, color="black", linewidth=0.7, zorder=1)

    for center, row in zip(centers, stats):
        color = str(row["color"])
        body_left = center - body_w / 2.0
        ax.add_patch(
            mpatches.Rectangle(
                (body_left, body_y0),
                body_w,
                body_y1 - body_y0,
                facecolor="white",
                edgecolor=color,
                linewidth=1.8,
                zorder=0,
            )
        )
        ax.add_patch(
            mpatches.Rectangle(
                (body_left, header_y0),
                body_w,
                header_y1 - header_y0,
                facecolor=color,
                edgecolor=color,
                linewidth=1.8,
                zorder=0,
            )
        )
        ax.text(
            center,
            (header_y0 + header_y1) / 2.0,
            str(row["header"]),
            ha="center",
            va="center",
            fontsize=HEADER_PT,
            linespacing=0.94,
        )
        ax.text(
            center,
            value_y,
            format_pm(float(row["mech_mean"]), float(row["mech_sd"])),
            ha="center",
            va="center",
            fontsize=VALUE_PT,
        )

        ces_x = center - bar_dx
        rcs_x = center + bar_dx
        mech_x = center + mech_dx
        ces_mean = float(row["ces_mean"])
        ces_sd = float(row["ces_sd"])
        rcs_mean = float(row["rcs_mean"])
        rcs_sd = float(row["rcs_sd"])
        mech_mean = float(row["mech_mean"])

        ax.bar(ces_x, ces_mean, width=bar_w, color=CES_COLOR, edgecolor="none", zorder=2)
        ax.bar(rcs_x, rcs_mean, width=bar_w, color=RCS_COLOR, edgecolor="none", zorder=2)
        ax.errorbar(
            [ces_x, rcs_x],
            [ces_mean, rcs_mean],
            yerr=[ces_sd, rcs_sd],
            fmt="none",
            ecolor="black",
            elinewidth=ERR_LINEWIDTH,
            capsize=0,
            zorder=3,
        )
        line_y0 = min(ces_mean, rcs_mean)
        line_y1 = max(ces_mean, rcs_mean)
        cap_halfwidth = 0.11
        ax.plot([mech_x, mech_x], [line_y0, line_y1], color=color, linewidth=2.8, zorder=4)
        ax.plot([mech_x - cap_halfwidth, mech_x + cap_halfwidth], [line_y1, line_y1], color=color, linewidth=2.8, zorder=4)
        ax.plot([mech_x - cap_halfwidth, mech_x + cap_halfwidth], [line_y0, line_y0], color=color, linewidth=2.8, zorder=4)

    ax.text(centers[0] - 0.86, value_y, r"$\Delta\Delta f$:", fontsize=VALUE_PT, ha="left", va="center")

    ax.set_xticks([])
    tick_step = 1.0
    for candidate in [1.0, 2.0, 2.5, 5.0]:
        n_ticks = (data_top - data_bottom) / candidate
        if 4 <= n_ticks <= 7:
            tick_step = candidate
            break
    ytick_min = math.floor(body_y0 / tick_step) * tick_step
    ytick_max = math.ceil((body_y1 - 0.12 * data_range) / tick_step) * tick_step
    ax.set_yticks(np.arange(ytick_min, ytick_max + 0.5 * tick_step, tick_step))
    ax.set_ylabel(r"$\Delta f$ ($10^{-3}\ \mathrm{k_B T}\ \AA^{-2}$)", fontsize=VALUE_PT)
    style_axes(ax)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    draw_side_arrows(ax)
    ax.text(-0.32, 0.99, "D", transform=ax.transAxes, fontsize=PANEL_LETTER_PT, fontweight="bold", va="top")


def plot_panel_e(ax: plt.Axes, stats: list[dict[str, float | str]]) -> None:
    mech_x = np.asarray([float(row["mech_mean"]) for row in stats], dtype=float)
    mech_xerr = np.asarray([float(row["mech_sd"]) for row in stats], dtype=float)
    dp_y = np.asarray([float(row["dp_mean"]) for row in stats], dtype=float)
    dp_yerr = np.asarray([float(row["dp_sd"]) for row in stats], dtype=float)
    weights = 1.0 / np.square(dp_yerr)
    denom = float(np.sum(weights * np.square(mech_x)))
    slope = float(np.sum(weights * mech_x * dp_y) / denom)
    slope_se = float(np.sqrt(1.0 / denom))

    x_top = max(float(np.max(mech_x + mech_xerr)), 0.0)
    y_top = max(float(np.max(dp_y + dp_yerr)), 0.0)
    x_max = 4.0
    y_max = 1.12 * y_top if y_top > 0 else 1.0

    xx = np.linspace(0.0, x_max, 250)
    yy = slope * xx
    yy_low = (slope - slope_se) * xx
    yy_high = (slope + slope_se) * xx
    ax.fill_between(xx, yy_low, yy_high, color=BAND_COLOR, zorder=0)
    ax.plot(xx, yy, color="black", linewidth=REG_LINEWIDTH, zorder=1)

    for row in stats:
        ax.errorbar(
            float(row["mech_mean"]),
            float(row["dp_mean"]),
            xerr=float(row["mech_sd"]),
            yerr=float(row["dp_sd"]),
            fmt="none",
            ecolor=str(row["color"]),
            elinewidth=2.8,
            capsize=0,
            zorder=3,
        )

    ax.set_xlim(0.0, x_max)
    ax.set_ylim(0.0, y_max)

    def choose_step(max_val: float, candidates: list[float]) -> float:
        for candidate in candidates:
            n = max_val / candidate
            if 3.5 <= n <= 6.5:
                return candidate
        return candidates[-1]

    x_step = choose_step(x_max, [0.5, 1.0, 2.0, 2.5, 5.0])
    y_step = choose_step(y_max, [0.1, 0.2, 0.25, 0.5, 1.0])
    ax.set_xticks(np.arange(0.0, math.ceil(x_max / x_step) * x_step + 0.5 * x_step, x_step))
    ax.set_yticks(np.arange(0.0, math.ceil(y_max / y_step) * y_step + 0.5 * y_step, y_step))
    ax.set_xlabel(r"$\Delta\Delta f_{\mathrm{mech}}$ ($10^{-3}\ \mathrm{k_B T}\ \AA^{-2}$)", fontsize=VALUE_PT)
    ax.set_ylabel(r"$\Delta P_{H_{\mathrm{II}}\to L_\alpha}$ (kbar)", fontsize=VALUE_PT)
    style_axes(ax)
    ax.text(-0.32, 1.02, "E", transform=ax.transAxes, fontsize=PANEL_LETTER_PT, fontweight="bold", va="top")


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.input, sep="\t")
    percent_df = pd.read_csv(args.percent_diff, sep="\t")
    predictions_df = pd.read_csv(args.predictions, sep="\t")
    _, scenario_sem = get_softening_reference(percent_df, args.branch, predictions_df)
    scenario_pct = float(args.sweep_value)
    stats = build_stats(df, scenario_pct, scenario_sem)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": BASE_PT,
            "axes.unicode_minus": True,
            "mathtext.default": "it",
        }
    )

    fig, (ax_d, ax_e) = plt.subplots(
        2,
        1,
        figsize=(mm_to_in(FIG_W_MM), mm_to_in(FIG_H_MM)),
        gridspec_kw={"height_ratios": [PANEL_D_H_MM, PANEL_E_H_MM]},
    )
    fig.subplots_adjust(
        left=LEFT_MM / FIG_W_MM,
        right=1.0 - (RIGHT_MM / FIG_W_MM),
        top=1.0 - (TOP_MM / FIG_H_MM),
        bottom=BOTTOM_MM / FIG_H_MM,
        hspace=GAP_MM / PANEL_D_H_MM,
    )

    plot_panel_d(ax_d, stats)
    plot_panel_e(ax_e, stats)

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)


if __name__ == "__main__":
    main()
