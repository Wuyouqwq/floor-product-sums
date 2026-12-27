#!/usr/bin/env python3
"""Compare per-denominator checkpoint records from two defect caps."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from collections import Counter
from pathlib import Path


def rows(path: Path):
    with _ws.open_input(path, encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                yield json.loads(line)


def compare(left: Path, right: Path) -> dict[str, object]:
    a, b = iter(rows(left)), iter(rows(right))
    x, y = next(a, None), next(b, None)
    counts: Counter[str] = Counter()
    defects: Counter[int] = Counter()
    while x is not None or y is not None:
        if y is None or (x is not None and x["l"] < y["l"]):
            kind, row = "left_only_l", x
            x = next(a, None)
        elif x is None or y["l"] < x["l"]:
            kind, row = "right_new_l", y
            y = next(b, None)
        else:
            row = y
            if x == y:
                kind = "identical"
            elif y["score"] > x["score"]:
                kind = "right_improved_score"
            elif y["score"] == x["score"]:
                kind = "same_score_changed_representative"
            else:
                kind = "right_worse_error"
            x, y = next(a, None), next(b, None)
        counts[kind] += 1
        if kind not in {"identical", "left_only_l"}:
            defects[int(row["defect_count"])] += 1
    return {
        "counts": dict(counts),
        "right_changed_defect_distribution": {
            str(key): value for key, value in sorted(defects.items())
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", type=Path, required=True)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--denominator", type=int, action="append", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = {
        str(d): compare(args.left / "parts" / f"d{d}.jsonl", args.right / "parts" / f"d{d}.jsonl")
        for d in args.denominator
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
