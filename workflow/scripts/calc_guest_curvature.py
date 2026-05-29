from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--host-regression", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--temperature", required=True, type=float)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    central = pd.read_csv(args.input, sep="\t")
    host_fit = pd.read_csv(args.host_regression, sep="\t").iloc[0]
    subset = central.loc[
        (central["temp"] == args.temperature)
        & (central["frac_guest"] > 0.0)
        & (central["frac_guest"] < 1.0)
    ].copy()
    subset["c_host"] = host_fit["intercept"] + host_fit["slope"] * subset["press"]
    subset["c_guest"] = (subset["c"] - (1.0 - subset["frac_guest"]) * subset["c_host"]) / subset["frac_guest"]
    subset["host_model_intercept"] = host_fit["intercept"]
    subset["host_model_slope"] = host_fit["slope"]
    subset["host_model_r_squared"] = host_fit["r_squared"]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    subset.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
