from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

from manuscript_style import BACKBONE_COLORS
from transition_scenario_utils import get_softening_reference


MM_PER_INCH = 25.4
FIG_W_MM = 180.0
FIG_H_MM = 180.0
LEFT_MM = 14.0
RIGHT_MM = 2.5
TOP_MM = 5.0
BOTTOM_MM = 9.0
WSPACE_MM = 6.0
HSPACE_MM = 10.0
BASE_PT = 7.0
LINEWIDTH = 0.9
PANEL_W_MM = (FIG_W_MM - LEFT_MM - RIGHT_MM - WSPACE_MM) / 2.0
ROW_B_INSET_SHIFT_MM = 25.0
ROW_B_INSET_SHIFT_AX = ROW_B_INSET_SHIFT_MM / PANEL_W_MM

PAIR_SPECS = [
    {
        "title": "POPE-DAG vs. POPE-DEG",
        "lipids": ["POPE-DAG", "POPE-DEG"],
        "comparison_id": "POPE-DEG_minus_POPE-DAG",
    },
    {
        "title": "SOPE-DAG vs. SOPE-APG",
        "lipids": ["SOPE-DAG", "SOPE-APG"],
        "comparison_id": "SOPE-APG_minus_SOPE-DAG",
    },
]
ROW_D_METRICS = [
    ("delta_delta_f_ces_la_mid_kbt_per_A2", r"$\Delta\Delta f_{\mathrm{ces}}^{L_\alpha}$", "#7B5BC7", "-"),
    ("delta_delta_f_rcs_hii_kbt_per_A2", r"$\Delta\Delta f_{\mathrm{rcs}}^{H_{II}}$", "#F39C12", "--"),
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--profile", required=True)
    parser.add_argument("--absolute", required=True)
    parser.add_argument("--pairwise", required=True)
    parser.add_argument("--percent-diff", required=True)
    parser.add_argument("--global-predictions", required=True)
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


def add_row_letter(ax: plt.Axes, letter: str) -> None:
    ax.text(
        -0.16,
        1.02,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=BASE_PT,
        fontweight="bold",
    )


def get_backbone(lipid_guest: str) -> str:
    return lipid_guest.split("-")[1]


def backbone_color(lipid_guest: str) -> str:
    return BACKBONE_COLORS[get_backbone(lipid_guest)]


def build_transition_lookup(absolute_df: pd.DataFrame) -> dict[str, dict[str, float]]:
    lookup = {}
    for row in absolute_df.itertuples(index=False):
        lookup[row.lipid_guest] = {
            "press_mean": float(row.press_trans_bar_mean),
            "press_sd": float(row.press_trans_bar_sd),
            "c_transition_mean": float(row.c_transition_Ainv_mean),
        }
    return lookup


def build_measurement_points(central_df: pd.DataFrame, relaxed_ts_threshold: float = 0.1) -> dict[str, dict[str, pd.DataFrame]]:
    central_df = central_df.copy()
    central_df["is_pure"] = central_df["is_pure"].astype(bool)
    central_df["headgroup"] = central_df["lipid_guest"].map(lambda x: "PC" if str(x).endswith("PC") else "PE")
    central_df = central_df.loc[
        (central_df["temp"] == 75.0)
        & central_df["is_pure"]
        & (central_df["headgroup"] == "PE")
        & central_df["lipid_guest"].isin([lipid for spec in PAIR_SPECS for lipid in spec["lipids"]])
    ].copy()

    relaxed_ts_map = {
        lipid: float(sorted(central_df.loc[(central_df["lipid_guest"] == lipid) & (central_df["ts"] > relaxed_ts_threshold), "ts"].unique())[-1])
        for lipid in central_df["lipid_guest"].drop_duplicates()
    }
    points: dict[str, dict[str, pd.DataFrame]] = {}
    for lipid_guest in relaxed_ts_map:
        unrelaxed = (
            central_df.loc[(central_df["lipid_guest"] == lipid_guest) & np.isclose(central_df["ts"], 0.0), ["press", "c"]]
            .groupby("press", as_index=False)
            .mean()
            .sort_values("press")
        )
        relaxed = (
            central_df.loc[
                (central_df["lipid_guest"] == lipid_guest) & np.isclose(central_df["ts"], relaxed_ts_map[lipid_guest]),
                ["press", "c"],
            ]
            .groupby("press", as_index=False)
            .mean()
            .sort_values("press")
        )
        points[lipid_guest] = {"c": unrelaxed, "c0": relaxed}
    return points


def build_inset_predictions(global_predictions_df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    sub = global_predictions_df.loc[
        (global_predictions_df["metric"] == "c")
        & (global_predictions_df["model_role"] == "primary")
        & np.isclose(global_predictions_df["pred_press_bar"], 0.0)
        & global_predictions_df["lipid_guest"].isin([lipid for spec in PAIR_SPECS for lipid in spec["lipids"]])
        & global_predictions_df["ts"].isin([0.0, 0.06, 0.12])
    ].copy()
    out: dict[str, pd.DataFrame] = {}
    for lipid_guest, block in sub.groupby("lipid_guest"):
        tmp = block.loc[:, ["ts", "pred_mean", "pred_se"]].copy().sort_values("ts")
        tmp["neg_c_mean"] = -tmp["pred_mean"].astype(float)
        tmp["neg_c_se"] = tmp["pred_se"].astype(float)
        out[lipid_guest] = tmp
    return out


def compute_inset_ylim(inset_predictions: dict[str, pd.DataFrame], lipids: list[str]) -> tuple[float, float]:
    y_arrays: list[np.ndarray] = []
    for lipid_guest in lipids:
        block = inset_predictions[lipid_guest]
        y = block["neg_c_mean"].to_numpy(dtype=float)
        yerr = block["neg_c_se"].to_numpy(dtype=float)
        y_arrays.extend([y - yerr, y + yerr])
    return compute_limits(y_arrays, pad_frac=0.06)


def set_shared_limits(axes: list[plt.Axes], y_limits: tuple[float, float]) -> None:
    for ax in axes:
        ax.set_ylim(*y_limits)


def compute_limits(values: list[np.ndarray], pad_frac: float = 0.05) -> tuple[float, float]:
    data_min = min(float(np.nanmin(v)) for v in values)
    data_max = max(float(np.nanmax(v)) for v in values)
    data_span = max(data_max - data_min, 1e-9)
    return data_min - (pad_frac * data_span), data_max + (pad_frac * data_span)


def plot_row_a(
    axes: list[plt.Axes],
    profile_df: pd.DataFrame,
    transition_lookup: dict[str, dict[str, float]],
    measurement_points: dict[str, dict[str, pd.DataFrame]],
) -> None:
    row_values: list[np.ndarray] = []
    for ax, spec in zip(axes, PAIR_SPECS):
        ax.set_title(spec["title"], pad=2.0)
        for lipid_guest in sorted(spec["lipids"], key=lambda x: get_backbone(x) == "DAG"):
            color = backbone_color(lipid_guest)
            block = profile_df.loc[profile_df["lipid_guest"] == lipid_guest].sort_values("press_bar")
            y_c = -block["c_Ainv_mean"].to_numpy(dtype=float)
            y_c0 = -block["c0_Ainv_mean"].to_numpy(dtype=float)
            ax.plot(block["press_bar"], y_c, color=color, linewidth=1.6, zorder=3)
            ax.plot(block["press_bar"], y_c0, color=color, linewidth=1.4, linestyle=(0, (2.5, 2.2)), zorder=2)
            trans = transition_lookup[lipid_guest]
            ax.axvspan(
                trans["press_mean"] - trans["press_sd"],
                trans["press_mean"] + trans["press_sd"],
                color=color,
                alpha=0.16,
                linewidth=0,
                zorder=0,
            )
            ax.axvline(trans["press_mean"], color=color, linewidth=1.0, zorder=1)
            c_points = measurement_points[lipid_guest]["c"]
            c0_points = measurement_points[lipid_guest]["c0"]
            ax.scatter(
                c0_points["press"],
                -c0_points["c"],
                s=18.0,
                facecolor="white",
                edgecolor=color,
                linewidth=0.9,
                zorder=4,
            )
            ax.scatter(
                c_points["press"],
                -c_points["c"],
                s=15.0,
                facecolor=color,
                edgecolor="#222222",
                linewidth=0.6,
                zorder=5,
            )
            row_values.extend([y_c, y_c0])
        style_axes(ax)
        ax.set_xlim(0.0, 2000.0)
        ax.set_xticks([0, 500, 1000, 1500, 2000])
        ax.tick_params(labelbottom=False)
    set_shared_limits(axes, compute_limits(row_values))


def plot_metric_band(
    ax: plt.Axes,
    block: pd.DataFrame,
    metric_prefix: str,
    color: str,
    scale: float,
    linestyle: str,
    x_max: float | None = None,
    zorder: int = 3,
) -> None:
    sub = block.copy()
    if x_max is not None:
        sub = sub.loc[sub["press_bar"] <= x_max].copy()
    if sub.empty:
        return
    ax.fill_between(
        sub["press_bar"],
        scale * (sub[f"{metric_prefix}_mean"] - sub[f"{metric_prefix}_sd"]),
        scale * (sub[f"{metric_prefix}_mean"] + sub[f"{metric_prefix}_sd"]),
        color=color,
        alpha=0.16,
        linewidth=0,
        zorder=zorder - 1,
    )
    ax.plot(
        sub["press_bar"],
        scale * sub[f"{metric_prefix}_mean"],
        color=color,
        linewidth=1.6,
        linestyle=linestyle,
        zorder=zorder,
    )


def add_row_b_inset(
    ax: plt.Axes,
    lipids: list[str],
    inset_predictions: dict[str, pd.DataFrame],
    anchor: tuple[float, float, float, float],
    inset_ylim: tuple[float, float],
) -> None:
    inset = inset_axes(
        ax,
        width="100%",
        height="100%",
        bbox_to_anchor=anchor,
        bbox_transform=ax.transAxes,
        loc="lower left",
        borderpad=0.0,
    )
    for lipid_guest in lipids:
        block = inset_predictions[lipid_guest]
        x = np.array([0.0, 6.0, 12.0], dtype=float)
        y = block["neg_c_mean"].to_numpy(dtype=float)
        yerr = block["neg_c_se"].to_numpy(dtype=float)
        color = backbone_color(lipid_guest)
        inset.plot(x, y, color=color, linewidth=1.25, zorder=2)
        inset.errorbar(
            x,
            y,
            yerr=yerr,
            fmt="o",
            markersize=3.4,
            markerfacecolor=color,
            markeredgecolor="#222222",
            markeredgewidth=0.55,
            color=color,
            ecolor="#222222",
            elinewidth=0.7,
            capsize=2.4,
            capthick=0.7,
            zorder=3,
        )
    inset.set_xlim(-0.8, 12.8)
    inset.set_ylim(*inset_ylim)
    inset.set_xticks([0.0, 6.0, 12.0])
    inset.set_xlabel("% w/w TS", labelpad=0.8, fontsize=BASE_PT - 0.5)
    inset.set_ylabel(r"$-c_{1\,\mathrm{bar}}$ ($\AA^{-1}$)", labelpad=0.8, fontsize=BASE_PT - 0.5)
    inset.set_xticklabels(["0", "6", "12"])
    inset.tick_params(direction="out", width=0.7, length=2.2, pad=1.6, labelsize=BASE_PT - 0.5)
    for spine in inset.spines.values():
        spine.set_linewidth(0.7)
    inset.spines["top"].set_visible(False)
    inset.spines["right"].set_visible(False)
    inset.set_facecolor("white")


def plot_row_b_or_c(
    axes: list[plt.Axes],
    profile_df: pd.DataFrame,
    transition_lookup: dict[str, dict[str, float]],
    row_label: str,
    inset_predictions: dict[str, pd.DataFrame] | None = None,
) -> None:
    row_values: list[np.ndarray] = []
    is_row_b = row_label == "B"
    inset_anchors = [
        (0.53 + ROW_B_INSET_SHIFT_AX, 0.48, 0.09, 0.38),
        (0.40 + ROW_B_INSET_SHIFT_AX, 0.48, 0.09, 0.38),
    ]
    inset_lipids = [lipid for spec in PAIR_SPECS for lipid in spec["lipids"]]
    common_inset_ylim = compute_inset_ylim(inset_predictions, inset_lipids) if inset_predictions is not None else None
    for idx, (ax, spec) in enumerate(zip(axes, PAIR_SPECS)):
        for lipid_guest in sorted(spec["lipids"], key=lambda x: get_backbone(x) == "DAG"):
            color = backbone_color(lipid_guest)
            block = profile_df.loc[profile_df["lipid_guest"] == lipid_guest].sort_values("press_bar")
            press_max_hii = transition_lookup[lipid_guest]["press_mean"]
            if is_row_b:
                plot_metric_band(
                    ax,
                    block,
                    "f_ces_hii_kbt_per_A2",
                    color=color,
                    scale=1e3,
                    linestyle="-",
                    x_max=press_max_hii,
                )
                sub = block.loc[block["press_bar"] <= press_max_hii].copy()
                if not sub.empty:
                    row_values.extend(
                        [
                            1e3 * (sub["f_ces_hii_kbt_per_A2_mean"] - sub["f_ces_hii_kbt_per_A2_sd"]).to_numpy(dtype=float),
                            1e3 * (sub["f_ces_hii_kbt_per_A2_mean"] + sub["f_ces_hii_kbt_per_A2_sd"]).to_numpy(dtype=float),
                        ]
                    )
            else:
                plot_metric_band(
                    ax,
                    block,
                    "f_ces_la_kbt_per_A2",
                    color=color,
                    scale=1e3,
                    linestyle="-",
                    zorder=4,
                )
                plot_metric_band(
                    ax,
                    block,
                    "f_ces_hii_kbt_per_A2",
                    color=color,
                    scale=1e3,
                    linestyle=(0, (2.5, 2.2)),
                    x_max=press_max_hii,
                    zorder=2,
                )
                row_values.extend(
                    [
                        1e3 * (block["f_ces_la_kbt_per_A2_mean"] - block["f_ces_la_kbt_per_A2_sd"]).to_numpy(dtype=float),
                        1e3 * (block["f_ces_la_kbt_per_A2_mean"] + block["f_ces_la_kbt_per_A2_sd"]).to_numpy(dtype=float),
                    ]
                )
                sub = block.loc[block["press_bar"] <= press_max_hii].copy()
                if not sub.empty:
                    row_values.extend(
                        [
                            1e3 * (sub["f_ces_hii_kbt_per_A2_mean"] - sub["f_ces_hii_kbt_per_A2_sd"]).to_numpy(dtype=float),
                            1e3 * (sub["f_ces_hii_kbt_per_A2_mean"] + sub["f_ces_hii_kbt_per_A2_sd"]).to_numpy(dtype=float),
                        ]
                    )

            trans = transition_lookup[lipid_guest]
            ax.axvspan(
                trans["press_mean"] - trans["press_sd"],
                trans["press_mean"] + trans["press_sd"],
                color=color,
                alpha=0.12,
                linewidth=0,
                zorder=0,
            )
            ax.axvline(trans["press_mean"], color=color, linewidth=1.0, zorder=1)

        style_axes(ax)
        ax.set_xlim(0.0, 2000.0)
        ax.set_xticks([0, 500, 1000, 1500, 2000])
        if is_row_b:
            ax.tick_params(labelbottom=False)
            if inset_predictions is not None:
                add_row_b_inset(ax, spec["lipids"], inset_predictions, inset_anchors[idx], common_inset_ylim)
    set_shared_limits(axes, compute_limits(row_values))


def plot_row_d(
    axes: list[plt.Axes],
    pairwise_df: pd.DataFrame,
    percent_diff_df: pd.DataFrame,
    branch: str,
) -> None:
    ref_pct, ref_sem = get_softening_reference(percent_diff_df, branch)
    row_values: list[np.ndarray] = []
    for ax, spec in zip(axes, PAIR_SPECS):
        block = pairwise_df.loc[pairwise_df["comparison_id"] == spec["comparison_id"]].sort_values("softening_pct")
        ax.axvspan(ref_pct - ref_sem, ref_pct + ref_sem, color="0.75", alpha=0.25, linewidth=0, zorder=0)
        ax.axvline(ref_pct, color="0.35", linewidth=1.0, linestyle=":", zorder=1)
        for metric_prefix, _, color, linestyle in ROW_D_METRICS:
            ax.fill_between(
                block["softening_pct"],
                1e3 * (block[f"{metric_prefix}_mean"] - block[f"{metric_prefix}_sd"]),
                1e3 * (block[f"{metric_prefix}_mean"] + block[f"{metric_prefix}_sd"]),
                color=color,
                alpha=0.16,
                linewidth=0,
                zorder=2,
            )
            ax.plot(
                block["softening_pct"],
                1e3 * block[f"{metric_prefix}_mean"],
                color=color,
                linewidth=1.6,
                linestyle=linestyle,
                zorder=3,
            )
            row_values.extend(
                [
                    1e3 * (block[f"{metric_prefix}_mean"] - block[f"{metric_prefix}_sd"]).to_numpy(dtype=float),
                    1e3 * (block[f"{metric_prefix}_mean"] + block[f"{metric_prefix}_sd"]).to_numpy(dtype=float),
                ]
            )
        ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.6, zorder=1)
        style_axes(ax)
        ax.set_xlim(0.0, 40.0)
        ax.set_xticks([0, 10, 20, 30, 40])
        ax.set_xlabel(r"Ether $k_c$ softening (%)")
    set_shared_limits(axes, compute_limits(row_values, pad_frac=0.07))


def main() -> None:
    args = parse_args()
    setup_style()

    central_df = pd.read_csv(args.central, sep="\t")
    profile_df = pd.read_csv(args.profile, sep="\t")
    absolute_df = pd.read_csv(args.absolute, sep="\t")
    pairwise_df = pd.read_csv(args.pairwise, sep="\t")
    percent_diff_df = pd.read_csv(args.percent_diff, sep="\t")
    global_predictions_df = pd.read_csv(args.global_predictions, sep="\t")

    profile_df = profile_df.loc[np.isclose(profile_df["softening_pct"], 0.0)].copy()
    absolute_df = absolute_df.loc[np.isclose(absolute_df["softening_pct"], 0.0)].copy()
    pairwise_df = pairwise_df.copy()
    transition_lookup = build_transition_lookup(absolute_df)
    measurement_points = build_measurement_points(central_df)
    inset_predictions = build_inset_predictions(global_predictions_df)

    fig = plt.figure(figsize=(mm_to_in(FIG_W_MM), mm_to_in(FIG_H_MM)))
    gs = fig.add_gridspec(4, 2)
    fig.subplots_adjust(
        left=LEFT_MM / FIG_W_MM,
        right=1.0 - (RIGHT_MM / FIG_W_MM),
        top=1.0 - (TOP_MM / FIG_H_MM),
        bottom=BOTTOM_MM / FIG_H_MM,
        wspace=WSPACE_MM / ((FIG_W_MM - LEFT_MM - RIGHT_MM) / 2.0),
        hspace=HSPACE_MM / ((FIG_H_MM - TOP_MM - BOTTOM_MM) / 4.0),
    )

    axes = [[fig.add_subplot(gs[row_idx, col_idx]) for col_idx in range(2)] for row_idx in range(4)]

    plot_row_a(axes[0], profile_df, transition_lookup, measurement_points)
    plot_row_b_or_c(axes[1], profile_df, transition_lookup, "B", inset_predictions=inset_predictions)
    plot_row_b_or_c(axes[2], profile_df, transition_lookup, "C")
    plot_row_d(axes[3], pairwise_df, percent_diff_df, args.branch)

    add_row_letter(axes[0][0], "A")
    add_row_letter(axes[1][0], "B")
    add_row_letter(axes[2][0], "C")
    add_row_letter(axes[3][0], "D")

    axes[0][0].set_ylabel(r"$-c$ or $-c_0$ ($\AA^{-1}$)")
    axes[1][0].set_ylabel(r"$f_{\mathrm{ces}}^{H_{\mathrm{II}}}$ ($10^{-3}\ k_B T\ \AA^{-2}$)")
    axes[2][0].set_ylabel(r"$f_{\mathrm{ces}}^{L_\alpha}$ and $f_{\mathrm{ces}}^{H_{\mathrm{II}}}$ ($10^{-3}\ k_B T\ \AA^{-2}$)")
    axes[3][0].set_ylabel(r"$\Delta\Delta f$ ($10^{-3}\ k_B T\ \AA^{-2}$)")

    axes[2][0].set_xlabel("Pressure (bar)", labelpad=2.0)
    axes[2][1].set_xlabel("Pressure (bar)", labelpad=2.0)

    for row_axes in axes:
        row_axes[1].tick_params(labelleft=False)
        row_axes[1].set_ylabel("")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)


if __name__ == "__main__":
    main()
