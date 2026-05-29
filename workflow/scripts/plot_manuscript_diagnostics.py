from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import statsmodels.api as sm
from statsmodels.graphics.gofplots import qqplot

from manuscript_style import BACKBONE_COLORS
from plotting_utils import apply_common_style


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--central", required=True)
    parser.add_argument("--guest", required=True)
    parser.add_argument("--local-models", required=True)
    parser.add_argument("--global-coeffs", required=True)
    parser.add_argument("--local-c-output", required=True)
    parser.add_argument("--local-h-eff-output", required=True)
    parser.add_argument("--local-c-guest-output", required=True)
    parser.add_argument("--global-c-output", required=True)
    parser.add_argument("--global-h-eff-output", required=True)
    return parser.parse_args()


def plot_local_fit_grid(df: pd.DataFrame, metric: str, output: str, title: str) -> None:
    apply_common_style()
    samples = list(df["samp"].unique())
    n = len(samples)
    ncols = 3
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(13, 3.8 * nrows), squeeze=False)
    model_map = {}
    for samp, grp in df.groupby("samp"):
        fit = sm.OLS(grp[metric], sm.add_constant(grp["press"])).fit()
        model_map[samp] = fit
    for ax, samp in zip(axes.flat, samples):
        grp = df[df["samp"] == samp].sort_values("press")
        fit = model_map[samp]
        identity = grp["backbone"].iloc[0]
        ax.scatter(grp["press"], grp[metric], s=30, color=BACKBONE_COLORS[identity], edgecolor="black", linewidth=0.5)
        xspan = pd.Series(sorted(grp["press"].unique()))
        ax.plot(xspan, fit.params["const"] + fit.params["press"] * xspan, color="black", lw=1.5)
        ax.set_title(f"{grp['lipid_guest'].iloc[0]} {samp}")
        ax.set_xlabel("Pressure (bar)")
        ax.set_ylabel(metric)
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.suptitle(title, y=1.02, fontsize=18)
    fig.tight_layout()
    fig.savefig(output, bbox_inches="tight")


def plot_global_diag(coeffs: pd.DataFrame, metric: str, output: str) -> None:
    apply_common_style()
    diag = coeffs[(coeffs["metric"] == metric) & (coeffs["term"] == "__diag__")].copy()
    if "model_role" in diag.columns:
        diag = diag[diag["model_role"] == "primary"].copy()
    resid = diag["std_error"].astype(float)
    resid_std = resid.std(ddof=1)
    if resid_std > 0:
        qq_resid = (resid - resid.mean()) / resid_std
    else:
        qq_resid = resid - resid.mean()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    axes[0].scatter(diag["estimate"], resid, s=28, color="#4C72B0", alpha=0.8)
    axes[0].axhline(0, color="0.6", lw=1)
    axes[0].set_xlabel("Fitted value")
    axes[0].set_ylabel("Residual")
    axes[0].set_title(f"Robust residuals vs fitted: {metric}")
    qqplot(qq_resid, line="45", ax=axes[1], markerfacecolor="#55A868", markeredgecolor="black", alpha=0.7)
    axes[1].set_xlabel("Theoretical quantiles")
    axes[1].set_ylabel("Standardized residual quantiles")
    axes[1].set_title(f"Robust residual QQ: {metric}")
    fig.tight_layout()
    fig.savefig(output, bbox_inches="tight")


def main() -> None:
    args = parse_args()
    central = pd.read_csv(args.central, sep="\t")
    guest = pd.read_csv(args.guest, sep="\t")
    local = pd.read_csv(args.local_models, sep="\t")
    coeffs = pd.read_csv(args.global_coeffs, sep="\t")
    for frame in [central, guest]:
        if "backbone" not in frame.columns:
            frame["backbone"] = frame["lipid_guest"].str.split("-").str[-1]

    c_diag = central[(central["temp"] == 75) & (((central["frac_guest"] == 0.0) | (central["frac_guest"] == 1.0))) & (central["ts"] > 0.1)]
    h_diag = c_diag.copy()
    guest_diag = guest[guest["temp"] == 35].copy()

    plot_local_fit_grid(c_diag, "c", args.local_c_output, "Local OLS fits for c at 75°C (ts > 0.1)")
    plot_local_fit_grid(h_diag, "h_eff", args.local_h_eff_output, "Local OLS fits for h_eff at 75°C (ts > 0.1)")
    plot_local_fit_grid(guest_diag, "c_guest", args.local_c_guest_output, "Local OLS fits for c_guest at 35°C")
    plot_global_diag(coeffs, "c", args.global_c_output)
    plot_global_diag(coeffs, "h_eff", args.global_h_eff_output)


if __name__ == "__main__":
    main()
