from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    parser.add_argument("--host-samples", nargs="+", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.input, sep="\t")
    subset = df.loc[
        (df["temp"] == args.temperature)
        & (df["lipid_guest"] == "DOPE-DAG")
        & (df["frac_guest"] == 0.0)
        & (df["samp"].isin(args.host_samples))
    ].copy()
    slope, intercept = np.polyfit(subset["press"], subset["c"], deg=1)
    predictions = intercept + slope * subset["press"].to_numpy()
    ss_res = float(np.sum((subset["c"].to_numpy() - predictions) ** 2))
    ss_tot = float(np.sum((subset["c"].to_numpy() - subset["c"].mean()) ** 2))
    r_squared = 1.0 - ss_res / ss_tot
    output = pd.DataFrame(
        [
            {
                "temperature_c": args.temperature,
                "model_formula": "c_host = intercept + slope * press_bar",
                "intercept": float(intercept),
                "slope": float(slope),
                "r_squared": r_squared,
                "n_points": int(len(subset)),
                "samples": ",".join(args.host_samples),
            }
        ]
    )
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
