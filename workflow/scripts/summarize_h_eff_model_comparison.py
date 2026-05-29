from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.summary, sep="\t")
    out = df.loc[df["metric"] == "h_eff"].copy()
    out = out.sort_values("pseudo_aicc_orig").reset_index(drop=True)
    out["rank_pseudo_aicc"] = out["pseudo_aicc_orig"].rank(method="dense").astype(int)
    out["delta_pseudo_aic"] = out["pseudo_aic_orig"] - out["pseudo_aic_orig"].min()
    out["delta_pseudo_bic"] = out["pseudo_bic_orig"] - out["pseudo_bic_orig"].min()
    out["delta_pseudo_aicc"] = out["pseudo_aicc_orig"] - out["pseudo_aicc_orig"].min()
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
