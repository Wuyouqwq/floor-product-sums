#!/usr/bin/env python3
"""Exact-prefix cost comparison for two compact generalized frontiers."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from decimal import Decimal, getcontext
from pathlib import Path


def load(path: Path) -> list[dict[str, object]]:
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        rows = []
        for row in csv.DictReader(handle):
            rows.append(
                {
                    "start": int(row["range_start"]),
                    "end": int(row.get("range_end", row.get("step_m"))),
                    "cost": Decimal(row.get("cost_decimal", row.get("cost"))),
                    "expression": row.get(
                        "cost_expression", f"{row.get('l')}/sqrt({row.get('d')})"
                    ),
                }
            )
        return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    old, new = load(args.old), load(args.new)
    prefix_max = old[-1]["end"]
    i = j = 0
    differences = []
    tolerance = Decimal("1e-70")
    while (
        i < len(old)
        and j < len(new)
        and old[i]["start"] <= prefix_max
        and new[j]["start"] <= prefix_max
    ):
        start = max(old[i]["start"], new[j]["start"])
        end = min(old[i]["end"], new[j]["end"], prefix_max)
        delta = new[j]["cost"] - old[i]["cost"]
        if abs(delta) > tolerance:
            differences.append(
                {
                    "range_start": start,
                    "range_end": end,
                    "old_cost": format(old[i]["cost"], "f"),
                    "new_cost": format(new[j]["cost"], "f"),
                    "delta": format(delta, "f"),
                    "old_expression": old[i]["expression"],
                    "new_expression": new[j]["expression"],
                }
            )
        if old[i]["end"] == end:
            i += 1
        if new[j]["end"] == end:
            j += 1
        if end == prefix_max:
            break
    result = {
        "old": str(args.old.resolve()),
        "new": str(args.new.resolve()),
        "prefix_max": prefix_max,
        "cost_difference_range_count": len(differences),
        "costs_identical_with_tolerance_1e-70": not differences,
        "differences": differences,
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
