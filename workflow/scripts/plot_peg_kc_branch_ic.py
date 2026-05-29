from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


DISPLAY_ORDER = [
    "shared_pressure",
    "categorical_peg",
    "categorical_shared_fraction",
    "strain_stiffening",
    "helfrich_quartic",
    "lipid_specific_pressure",
    "peg_interaction",
]

LABELS = {
    "shared_pressure": "Shared-pressure\nbaseline",
    "categorical_peg": "Categorical\nPEG levels",
    "categorical_shared_fraction": "Categorical\nshared fraction",
    "strain_stiffening": "Linear\nstiffening",
    "helfrich_quartic": "Helfrich\nthrough 4th",
    "lipid_specific_pressure": "Lipid-specific\npressure slope",
    "peg_interaction": "PEG-level\ninteraction",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.summary, sep="\t")
    df = df.loc[df["model_id"].isin(DISPLAY_ORDER)].copy()
    df["order"] = df["model_id"].map({mid: idx for idx, mid in enumerate(DISPLAY_ORDER)})
    df = df.sort_values("order")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    x = range(len(df))
    labels = [LABELS[mid] for mid in df["model_id"]]

    axes[0].bar(x, df["delta_aicc"], color="#6c8ebf", edgecolor="black", linewidth=0.8)
    axes[0].set_ylabel(r"$\Delta$AICc")
    axes[0].set_title("Relative Support")
    axes[0].set_xticks(list(x), labels, rotation=30, ha="right")
    axes[0].axhline(0.0, color="black", linewidth=1.0)

    axes[1].scatter(df["n_params"], df["weighted_r_squared"], s=90, color="#d97a27", edgecolor="black", linewidth=0.8)
    for _, row in df.iterrows():
        axes[1].annotate(
            LABELS[row["model_id"]].replace("\n", " "),
            (row["n_params"], row["weighted_r_squared"]),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=8,
        )
    axes[1].set_xlabel("Free Parameters")
    axes[1].set_ylabel(r"Weighted $R^2$")
    axes[1].set_title("Complexity vs Fit")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)


if __name__ == "__main__":
    main()
