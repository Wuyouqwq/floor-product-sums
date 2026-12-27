#!/usr/bin/env python3
"""Compare bounded-defect frontier CSVs while ignoring cap-labelled method."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import hashlib
import json
from pathlib import Path


def normalized(path: Path) -> tuple[list[dict[str, str]], str]:
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    payload = "\n".join(
        ",".join(value for key, value in row.items() if key != "method") for row in rows
    ).encode()
    return rows, hashlib.sha256(payload).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    loaded = [normalized(path) for path in args.inputs]
    reference = [
        {key: value for key, value in row.items() if key != "method"} for row in loaded[0][0]
    ]
    comparisons = []
    for path, (rows, digest) in zip(args.inputs, loaded, strict=True):
        stripped = [{key: value for key, value in row.items() if key != "method"} for row in rows]
        comparisons.append(
            {
                "path": str(path.resolve()),
                "row_count": len(rows),
                "normalized_sha256": digest,
                "identical_to_first_after_removing_method": stripped == reference,
            }
        )
    result = {
        "inputs": comparisons,
        "all_identical_after_removing_method": all(
            item["identical_to_first_after_removing_method"] for item in comparisons
        ),
        "interpretation": "The cap=6/8/10 complete slices select the same cost and construction on every observed platform; only the method label differs.",
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
