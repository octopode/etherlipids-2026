from __future__ import annotations

import argparse
import json

from supp_table_utils import append_markup_runs, ensure_parent, make_document, save_document


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--spec", required=True)
    parser.add_argument("--values", required=True)
    parser.add_argument("--txt-output", required=True)
    parser.add_argument("--docx-output", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with open(args.spec, "r", encoding="utf-8") as handle:
        spec = json.load(handle)
    with open(args.values, "r", encoding="utf-8") as handle:
        values = json.load(handle)

    values_by_id = {claim["id"]: claim for claim in values["claims"]}

    plain_lines: list[str] = []
    document = make_document("Quantitative Claims")
    for index, claim_spec in enumerate(spec["claims"], start=1):
        claim_values = values_by_id[claim_spec["id"]]
        plain = claim_spec["template_plain"].format(**claim_values["placeholders"])
        markup = claim_spec["template_markup"].format(**claim_values["placeholders"])
        plain_lines.append(f"{index}. {plain}")

        paragraph = document.add_paragraph()
        number_run = paragraph.add_run(f"{index}. ")
        number_run.bold = True
        append_markup_runs(paragraph, markup)

    ensure_parent(args.txt_output)
    with open(args.txt_output, "w", encoding="utf-8") as handle:
        handle.write("\n\n".join(plain_lines) + "\n")

    save_document(document, args.docx_output)


if __name__ == "__main__":
    main()
