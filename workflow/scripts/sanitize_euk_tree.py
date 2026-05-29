from __future__ import annotations

import argparse
import re
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--matches", required=True)
    parser.add_argument("--taxa", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def sanitize_newick(text: str) -> str:
    cleaned = text
    for _ in range(50):
        updated = re.sub(
            r"\)\(([^():,]+):[0-9.]+\):([0-9.]+)",
            lambda m: ")" + re.sub(r"[^A-Za-z0-9_]+", "_", m.group(1).strip()) + ":" + m.group(2),
            cleaned,
        )
        updated = re.sub(r"\)\(:[0-9.]+:[0-9.]+\):([0-9.]+)", r"):\1", updated)
        updated = re.sub(
            r"\)([^():,]+):",
            lambda m: ")" + re.sub(r"[^A-Za-z0-9_]+", "_", m.group(1).strip()) + ":",
            updated,
        )
        if updated == cleaned:
            break
        cleaned = updated
    return cleaned


def main() -> None:
    args = parse_args()
    src = Path(args.input).read_text()
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(sanitize_newick(src))


if __name__ == "__main__":
    main()
