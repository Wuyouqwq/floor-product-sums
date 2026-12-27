#!/usr/bin/env python3
"""Convert and exact-score-check the patterns T3000 CSV as external JSONL."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from decimal import Decimal, getcontext
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--precision", type=int, default=120)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    emitted = 0
    with (
        _ws.open_input(args.input, newline="", encoding="utf-8") as source,
        _ws.output_path(args.out).open("w", encoding="utf-8", newline="\n") as target,
    ):
        for row in csv.DictReader(source):
            r, s, tail = int(row["r"]), int(row["s"]), int(row["tail"])
            score = 5 * r * (r - 1) // 2 + 2 * s * (s - 1) // 2 + 3 * r * s
            types: list[dict[str, object]] = [
                {"multiplicity": r, "coordinate": {"kind": "sqrt", "radicand": 5}},
                {"multiplicity": s, "coordinate": {"kind": "sqrt", "radicand": 2}},
            ]
            weights = [[0, 0, 5], [1, 1, 2], [0, 1, 3]]
            if tail:
                if tail != 1 or row["family"] != "sqrt5_sqrt2_tail":
                    raise ValueError(row)
                types.append(
                    {
                        "multiplicity": 1,
                        "coordinate": {
                            "kind": "rational_over_sqrt",
                            "numerator": 2,
                            "radicand": 5,
                        },
                    }
                )
                weights.extend([[0, 2, 2], [1, 2, 1]])
                score += 2 * r + s
            if score != int(row["score"]):
                raise ValueError(("score mismatch", score, row))
            cost = Decimal(r) * Decimal(5).sqrt() + Decimal(s) * Decimal(2).sqrt()
            if tail:
                cost += Decimal(2) / Decimal(5).sqrt()
            target.write(
                json.dumps(
                    {
                        "score": score,
                        "cost_decimal": format(cost, "f"),
                        "cost_expression": row["cost_expression"],
                        "construction": {
                            "kind": "mixed_radical_types",
                            "types": types,
                            "type_floor_weights": weights,
                            "source_parameters": row["parameters"],
                        },
                        "method": "patterns_T3000_parametric_stream",
                        "source": args.input.name,
                        "search_scope": "parametric visible stream through cost 3000",
                    },
                    separators=(",", ":"),
                )
                + "\n"
            )
            emitted += 1
    print(f"converted and exact-score-checked {emitted} rows")


if __name__ == "__main__":
    main()
