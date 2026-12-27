#!/usr/bin/env python3
"""Validate generalized common-denominator and radical-type frontier outputs."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path


def floor_sqrt_fraction(value: Fraction) -> int:
    z = math.isqrt(value.numerator // value.denominator)
    while (z + 1) ** 2 * value.denominator <= value.numerator:
        z += 1
    while z**2 * value.denominator > value.numerator:
        z -= 1
    return z


def type_square(type_row: dict[str, object]) -> Fraction:
    if "coordinate_square" in type_row:
        square = type_row["coordinate_square"]
        return Fraction(int(square["numerator"]), int(square["denominator"]))
    coordinate = type_row["coordinate"]
    if coordinate["kind"] == "sqrt":
        return Fraction(int(coordinate["radicand"]), 1)
    if coordinate["kind"] == "rational_over_sqrt":
        return Fraction(int(coordinate["numerator"]) ** 2, int(coordinate["radicand"]))
    raise ValueError(f"unknown coordinate: {coordinate}")


def exact_score(construction: dict[str, object]) -> int:
    if construction["kind"] == "common_denominator":
        d = int(construction["denominator"])
        parts = list(map(int, construction["parts"]))
        return sum(
            parts[i] * parts[j] // d for i in range(len(parts)) for j in range(i + 1, len(parts))
        )
    types = construction["types"]
    counts = [int(row["multiplicity"]) for row in types]
    squares = [type_square(row) for row in types]
    score = 0
    for i in range(len(types)):
        score += floor_sqrt_fraction(squares[i] * squares[i]) * counts[i] * (counts[i] - 1) // 2
        for j in range(i + 1, len(types)):
            score += floor_sqrt_fraction(squares[i] * squares[j]) * counts[i] * counts[j]
    return score


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("steps_csv", type=Path)
    parser.add_argument("--jsonl", type=Path)
    parser.add_argument("--precision", type=int, default=100)
    args = parser.parse_args()
    getcontext().prec = args.precision
    with _ws.open_input(args.steps_csv, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    previous_end = 0
    previous_cost = Decimal(-1)
    kinds: dict[str, int] = {}
    for index, row in enumerate(rows, 1):
        start = int(row["range_start"])
        end = int(row["range_end_observed"])
        claimed = int(row["candidate_score"])
        cost = Decimal(row["cost_decimal"])
        construction = json.loads(row["construction_json"])
        computed = exact_score(construction)
        assert start == previous_end + 1, (index, "range gap", previous_end, start)
        assert start <= end <= claimed, (index, start, end, claimed)
        assert computed == claimed, (index, "score mismatch", computed, claimed, construction)
        assert cost > previous_cost, (index, "non-increasing cost", previous_cost, cost)
        previous_end, previous_cost = end, cost
        kinds[construction["kind"]] = kinds.get(construction["kind"], 0) + 1
    json_count = None
    if args.jsonl:
        json_count = 0
        with _ws.open_input(args.jsonl, encoding="utf-8") as handle:
            for line in handle:
                json.loads(line)
                json_count += 1
    print(
        f"OK: {len(rows)} generalized frontier rows through M={previous_end}; "
        f"all floor scores exact; Decimal costs strictly increasing; kinds={kinds}"
        + (f"; {json_count} JSONL objects valid" if json_count is not None else "")
    )


if __name__ == "__main__":
    main()
