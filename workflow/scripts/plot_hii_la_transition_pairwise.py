from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from transition_scenario_utils import get_softening_reference


METRICS = [
    ("delta_delta_f_ces_la_mid_kbt_per_A2", r"$\Delta\Delta f_{\mathrm{ces}}^{L_\alpha}$", "#7B5BC7", "-"),
    ("delta_delta_f_rcs_hii_kbt_per_A2", r"$\Delta\Delta f_{\mathrm{rcs}}^{H_{II}}$", "#F39C12", "--"),
    ("delta_delta_f_mech_kbt_per_A2", r"$\Delta\Delta f_{\mathrm{mech}}$", "#333333", "-"),
]

COMPARISON_LABELS = {
    "SOPE-DAG_minus_POPE-DAG": "SOPE-DAG minus POPE-DAG",
    "POPE-DEG_minus_POPE-DAG": "POPE-DEG minus POPE-DAG",
    "SOPE-APG_minus_SOPE-DAG": "SOPE-APG minus SOPE-DAG",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--percent-diff", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.input, sep="\t")
    pct_df = pd.read_csv(args.percent_diff, sep="\t")
    ref_pct, ref_sem = get_softening_reference(pct_df, args.branch)
    comparisons = [
        (comp_id, COMPARISON_LABELS.get(comp_id, comp_id.replace("_", " ")))
        for comp_id in df["comparison_id"].drop_duplicates().tolist()
    ]

    n_panels = len(comparisons)
    fig, axes = plt.subplots(1, n_panels, figsize=(5.2 * n_panels, 4.8), constrained_layout=True, sharey=True)
    if n_panels == 1:
        axes = [axes]
    fig.suptitle(args.branch.replace("_", " "), fontsize=15, y=1.02)
    for ax, (comparison_id, title) in zip(axes, comparisons):
        block = df.loc[df["comparison_id"] == comparison_id].sort_values("softening_pct")
        ax.axvspan(ref_pct - ref_sem, ref_pct + ref_sem, color="0.7", alpha=0.25, zorder=0)
        ax.axvline(ref_pct, color="0.35", linewidth=1.2, linestyle=":", zorder=1)
        for metric_prefix, label, color, linestyle in METRICS:
            ax.fill_between(
                block["softening_pct"],
                block[f"{metric_prefix}_q025"],
                block[f"{metric_prefix}_q975"],
                color=color,
                alpha=0.16,
                linewidth=0,
            )
            ax.plot(
                block["softening_pct"],
                block[f"{metric_prefix}_mean"],
                color=color,
                linestyle=linestyle,
                linewidth=2.0,
                label=label,
            )

        ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.6)
        ax.set_title(title)
        ax.set_xlabel(r"% softening relative to baseline $k_c$")
        ax.set_xlim(0.0, 40.0)

    axes[0].set_ylabel(r"Energy density difference ($k_B T / \AA^2$)")
    axes[0].legend(frameon=False, loc="best")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)


if __name__ == "__main__":
    main()
