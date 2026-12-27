#!/usr/bin/env python3
"""Exact-score validation for compact common/generalized frontier platforms."""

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
    while z * z * value.denominator > value.numerator:
        z -= 1
    return z


def coordinate_square(row: dict[str, object]) -> Fraction:
    if "coordinate_square" in row:
        value = row["coordinate_square"]
        return Fraction(int(value["numerator"]), int(value["denominator"]))
    coordinate = row["coordinate"]
    if coordinate["kind"] == "sqrt":
        return Fraction(int(coordinate["radicand"]), 1)
    if coordinate["kind"] == "rational_over_sqrt":
        return Fraction(int(coordinate["numerator"]) ** 2, int(coordinate["radicand"]))
    raise ValueError(coordinate)


def exact_score(construction: dict[str, object]) -> int:
    if construction["kind"] == "common_denominator_levels":
        d = int(construction["denominator"])
        levels = construction["levels"]
        score = 0
        for i, row in enumerate(levels):
            part, count = int(row["part"]), int(row["multiplicity"])
            score += (part * part // d) * count * (count - 1) // 2
            for other in levels[i + 1 :]:
                score += (part * int(other["part"]) // d) * count * int(other["multiplicity"])
        return score
    types = construction["types"]
    counts = [int(row["multiplicity"]) for row in types]
    squares = [coordinate_square(row) for row in types]
    score = 0
    for i, count in enumerate(counts):
        score += floor_sqrt_fraction(squares[i] * squares[i]) * count * (count - 1) // 2
        for j in range(i + 1, len(counts)):
            score += floor_sqrt_fraction(squares[i] * squares[j]) * count * counts[j]
    return score


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("steps", type=Path)
    parser.add_argument("--jsonl", type=Path)
    parser.add_argument("--precision", type=int, default=120)
    args = parser.parse_args()
    getcontext().prec = args.precision
    with _ws.open_input(args.steps, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    previous_end = 0
    previous_cost = Decimal(-1)
    kinds = {}
    for index, row in enumerate(rows, 1):
        start, end = int(row["range_start"]), int(row["range_end"])
        score = int(row["candidate_score"])
        cost = Decimal(row.get("cost_decimal", row.get("cost")))
        if "construction_json" in row:
            construction = json.loads(row["construction_json"])
        else:
            levels = [
                {"part": int(item.split(":")[0]), "multiplicity": int(item.split(":")[1])}
                for item in row["levels"].split()
            ]
            construction = {
                "kind": "common_denominator_levels",
                "denominator": int(row["d"]),
                "levels": levels,
            }
        computed = exact_score(construction)
        assert start == previous_end + 1, (index, previous_end, start)
        assert start <= end <= score, (index, start, end, score)
        assert computed == score, (index, computed, score)
        assert cost > previous_cost, (index, previous_cost, cost)
        previous_end, previous_cost = end, cost
        kind = construction["kind"]
        kinds[kind] = kinds.get(kind, 0) + 1
    json_count = None
    if args.jsonl:
        with _ws.open_input(args.jsonl, encoding="utf-8") as handle:
            json_count = sum(1 for line in handle if json.loads(line))
        assert json_count == len(rows), (json_count, len(rows))
    print(
        f"OK: {len(rows)} compact platforms through M={previous_end}; exact scores and strict cost order; kinds={kinds}"
        + (f"; {json_count} JSONL objects" if json_count is not None else "")
    )


if __name__ == "__main__":
    main()
