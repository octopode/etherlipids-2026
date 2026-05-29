from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

from plotting_utils import PDIR_MARKERS, apply_common_style, build_sample_label, fit_line, sample_palette


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    parser.add_argument("--host-samples", nargs="+", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    apply_common_style()
    df = pd.read_csv(args.input, sep="\t")
    subset = df.loc[
        (df["temp"] == args.temperature)
        & (df["lipid_guest"] == "DOPE-DAG")
        & (df["frac_guest"] == 0.0)
        & (df["samp"].isin(args.host_samples))
    ].copy()
    subset["sample_label"] = build_sample_label(subset)
    labels = sorted(subset["sample_label"].unique())
    palette = sample_palette(labels)

    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for label in labels:
        block = subset.loc[subset["sample_label"] == label].sort_values("press")
        color = palette[label]
        try:
            slope, intercept = fit_line(block["press"], block["c"])
        except ValueError:
            slope, intercept = None, None
        xspan = pd.Series(sorted(block["press"].unique()))
        if slope is not None and intercept is not None:
            ax.plot(xspan, intercept + slope * xspan, color=color, linewidth=1.8, alpha=0.9)
        for pdir, marker in PDIR_MARKERS.items():
            pts = block.loc[block["pdir"] == pdir]
            if pts.empty:
                continue
            ax.scatter(
                pts["press"],
                pts["c"],
                marker=marker,
                s=42,
                facecolors="none",
                edgecolors=color,
                linewidths=1.3,
            )

    ax.set_title(f"DOPE @ {int(args.temperature)}°C")
    ax.set_xlabel("Pressure (bar)")
    ax.set_ylabel("Monolayer curvature (1/Å)")

    sample_handles = [
        Line2D([0], [0], color=palette[label], lw=2, marker="o", markersize=6, label=label)
        for label in labels
    ]
    marker_handles = [
        Line2D([0], [0], color="black", lw=0, marker=marker, markerfacecolor="none", label=pdir)
        for pdir, marker in PDIR_MARKERS.items()
    ]
    legend1 = ax.legend(handles=marker_handles, title="pdir", loc="center left", bbox_to_anchor=(1.02, 0.72))
    ax.add_artist(legend1)
    ax.legend(handles=sample_handles, title="paste(lipid_guest, samp)", loc="center left", bbox_to_anchor=(1.02, 0.28))

    fig.tight_layout()
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight")


if __name__ == "__main__":
    main()
