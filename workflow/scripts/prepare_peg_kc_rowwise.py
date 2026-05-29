from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


LIPID_ORDER = ["POPE-DAG", "POPE-AEG"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--rowwise-output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    return parser.parse_args()


def prepare_rowwise(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    baselines = (
        df.loc[df["pct_peg"] == 0, ["lipid_guest", "press", "r"]]
        .groupby(["lipid_guest", "press"], as_index=False)
        .agg(r0=("r", "mean"), r0_sem=("r", "sem"), n0=("r", "size"))
    )
    stressed = df.loc[df["pct_peg"] > 0].copy()
    stressed = stressed.merge(baselines, on=["lipid_guest", "press"], how="left")
    stressed["g_ang3_inv"] = (1.0 / stressed["r"] - 1.0 / stressed["r0"]) / (stressed["r"] ** 2)
    stressed["g_cm3_inv"] = stressed["g_ang3_inv"] * 1.0e24
    stressed["osmop_dyn_cm2"] = stressed["osmop"].astype(float)
    stressed["osmop_sem_dyn_cm2"] = stressed["osmop_sem"].astype(float)
    stressed = stressed.loc[np.isfinite(stressed["g_cm3_inv"]) & np.isfinite(stressed["osmop_dyn_cm2"])].copy()
    stressed = stressed.loc[stressed["g_cm3_inv"] > 0].copy()
    for lipid in LIPID_ORDER:
        stressed[f"g_{lipid}"] = np.where(stressed["lipid_guest"] == lipid, stressed["g_cm3_inv"], 0.0)
    stressed["g_press"] = stressed["g_cm3_inv"] * stressed["press"].astype(float)
    stressed["wls_weight"] = np.where(stressed["osmop_sem_dyn_cm2"] > 0, 1.0 / (stressed["osmop_sem_dyn_cm2"] ** 2), 1.0)
    return stressed


def main() -> None:
    args = parse_args()
    data = pd.read_csv(args.input, sep="\t")
    data = data.loc[data["temp"] == float(args.temperature)].copy()
    rowwise = prepare_rowwise(data)
    path = Path(args.rowwise_output)
    path.parent.mkdir(parents=True, exist_ok=True)
    rowwise.to_csv(path, sep="\t", index=False)


if __name__ == "__main__":
    main()
