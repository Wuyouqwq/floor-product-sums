#!/usr/bin/env python3
"""Independent exact-integer validation for emitted frontier files."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from fractions import Fraction
from pathlib import Path

# (candidate actual step M, L, d), representing cost L/sqrt(d).
KNOWN_100 = [
    (1, 2, 1),
    (2, 4, 2),
    (3, 3, 1),
    (4, 5, 2),
    (6, 4, 1),
    (7, 8, 3),
    (8, 12, 6),
    (9, 7, 2),
    (10, 5, 1),
    (12, 8, 2),
    (15, 6, 1),
    (16, 9, 2),
    (18, 12, 3),
    (21, 7, 1),
    (22, 13, 3),
    (25, 11, 2),
    (28, 8, 1),
    (30, 12, 2),
    (31, 20, 5),
    (36, 9, 1),
    (37, 58, 36),
    (38, 24, 6),
    (40, 17, 3),
    (42, 14, 2),
    (45, 10, 1),
    (49, 15, 2),
    (51, 19, 3),
    (55, 11, 1),
    (56, 16, 2),
    (57, 20, 3),
    (58, 41, 12),
    (66, 12, 1),
    (67, 76, 36),
    (70, 22, 3),
    (72, 18, 2),
    (78, 13, 1),
    (81, 19, 2),
    (84, 24, 3),
    (91, 14, 1),
    (92, 25, 3),
    (93, 51, 12),
    (100, 21, 2),
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("steps_csv", type=Path)
    parser.add_argument("--jsonl", type=Path)
    parser.add_argument("--check-known-100", action="store_true")
    args = parser.parse_args()

    with _ws.open_input(args.steps_csv, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    previous_cost = Fraction(-1)
    previous_end = 0
    for number, row in enumerate(rows, 1):
        start, end = int(row["range_start"]), int(row["step_m"])
        d, l, claimed = int(row["d"]), int(row["l"]), int(row["score"])
        parts = list(map(int, row["parts"].split()))
        score = sum(
            parts[i] * parts[j] // d for i in range(len(parts)) for j in range(i + 1, len(parts))
        )
        cost_squared = Fraction(l * l, d)
        assert start == previous_end + 1, (number, "range gap", previous_end, start)
        assert start <= end <= claimed, (number, "invalid score range", start, end, claimed)
        assert sum(parts) == l, (number, "bad numerator sum", sum(parts), l)
        assert score == claimed, (number, "bad exact score", score, claimed)
        assert cost_squared > previous_cost, (number, "non-increasing exact cost")
        previous_cost, previous_end = cost_squared, end

    if args.check_known_100:
        prefix = [row for row in rows if int(row["step_m"]) <= 100]
        assert len(prefix) == len(KNOWN_100), (len(prefix), len(KNOWN_100))
        for row, (m, l, d) in zip(prefix, KNOWN_100, strict=True):
            assert int(row["step_m"]) == m, (row, m)
            assert Fraction(int(row["l"]) ** 2, int(row["d"])) == Fraction(l * l, d), row

    json_count = None
    if args.jsonl:
        json_count = 0
        with _ws.open_input(args.jsonl, encoding="utf-8") as handle:
            for line in handle:
                json.loads(line)
                json_count += 1

    print(
        f"OK: {len(rows)} frontier rows through M={previous_end}; "
        f"exact integer scores/cost order valid"
        + (f"; {json_count} valid JSONL objects" if json_count is not None else "")
        + ("; known M<=100 prefix matched" if args.check_known_100 else "")
    )


if __name__ == "__main__":
    main()
