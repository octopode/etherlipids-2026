from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from ppinv_model import compute_central_estimates, load_params


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--params", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    params = load_params(args.params)
    data = pd.read_csv(args.input, sep="\t")
    results = compute_central_estimates(data, params)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
