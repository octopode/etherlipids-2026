from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import pandas as pd
import statsmodels.api as sm

from plotting_utils import apply_common_style

MARKER_CYCLE = ["o", "s", "^", "D", "v", "P"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def ts_style_map(ts_values: list[float]) -> dict[float, tuple[str, tuple[float, float, float, float]]]:
    cmap = plt.get_cmap("tab10")
    ordered = sorted(ts_values)
    return {ts: (MARKER_CYCLE[idx % len(MARKER_CYCLE)], cmap(idx % 10)) for idx, ts in enumerate(ordered)}


def plot_local_fit_grid_by_lipid(df: pd.DataFrame, metric: str, output: str, title: str) -> None:
    apply_common_style()
    lipids = sorted(df["lipid_guest"].unique())
    n = len(lipids)
    ncols = 3
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(13, 3.8 * nrows), squeeze=False)

    style_map = ts_style_map(list(df["ts"].unique()))

    for ax, lipid in zip(axes.flat, lipids):
        lipid_df = df[df["lipid_guest"] == lipid]
        for samp, grp in lipid_df.groupby("samp"):
            grp = grp.sort_values("press")
            ts = grp["ts"].iloc[0]
            marker, color = style_map[ts]
            ax.scatter(
                grp["press"],
                grp[metric],
                s=30,
                marker=marker,
                facecolors="none",
                edgecolors=[color],
                linewidth=1.2,
            )
            if grp["press"].nunique() >= 2:
                fit = sm.OLS(grp[metric], sm.add_constant(grp["press"])).fit()
                xspan = pd.Series(sorted(grp["press"].unique()))
                ax.plot(xspan, fit.params["const"] + fit.params["press"] * xspan, color=color, lw=1.5)
        ax.set_title(lipid)
        ax.set_xlabel("Pressure (bar)")
        ax.set_ylabel(metric)

    for ax in axes.flat[n:]:
        ax.axis("off")

    legend_handles = [
        plt.Line2D(
            [0],
            [0],
            marker=marker,
            color=color,
            linestyle="-",
            markerfacecolor="none",
            markeredgecolor=color,
            label=f"ts = {ts}",
        )
        for ts, (marker, color) in sorted(style_map.items())
    ]
    fig.legend(handles=legend_handles, title="TS level", loc="center left", bbox_to_anchor=(1.0, 0.5))

    fig.suptitle(title, y=1.02, fontsize=18)
    fig.tight_layout()
    fig.savefig(output, bbox_inches="tight")


def main() -> None:
    args = parse_args()
    central = pd.read_csv(args.central, sep="\t")

    c_diag = central[
        (central["temp"] == 75)
        & ((central["frac_guest"] == 0.0) | (central["frac_guest"] == 1.0))
        & (central["pdir"] == "up")
    ]

    plot_local_fit_grid_by_lipid(c_diag, "c", args.output, "Local OLS fits for c by lipid at 75°C, by TS level")


if __name__ == "__main__":
    main()
