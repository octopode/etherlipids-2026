from __future__ import annotations

from collections.abc import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PDIR_MARKERS = {"up": "^", "dn": "v"}


def fit_line(x: Iterable[float], y: Iterable[float]) -> tuple[float, float]:
    x_array = np.asarray(list(x), dtype=float)
    y_array = np.asarray(list(y), dtype=float)
    if len(np.unique(x_array)) < 2:
        raise ValueError("Need at least two distinct x values for a linear fit")
    slope, intercept = np.polyfit(x_array, y_array, deg=1)
    return float(slope), float(intercept)


def apply_common_style() -> None:
    plt.rcParams.update(
        {
            "figure.figsize": (8.0, 5.5),
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlesize": 16,
            "axes.labelsize": 14,
            "legend.fontsize": 11,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
        }
    )


def sample_palette(labels: list[str]) -> dict[str, tuple[float, float, float, float]]:
    cmap = plt.get_cmap("tab10")
    return {label: cmap(idx % 10) for idx, label in enumerate(labels)}


def build_sample_label(df: pd.DataFrame) -> pd.Series:
    return df["lipid_guest"].astype(str) + " " + df["samp"].astype(str)
