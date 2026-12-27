"""Exact comparison of two fixed-n=4 common-denominator candidate scans."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path


def load(path: Path) -> dict[int, dict[str, object]]:
    result = {}
    with _ws.open_input(path, encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            q = tuple(int(row[f"q{i}"]) for i in range(4))
            d = int(row["d"])
            result[int(row["score"])] = {
                "d": d,
                "q": q,
                "cost_squared": Fraction(sum(q) ** 2, d),
            }
    return result


def decimal_sqrt(value: Fraction, precision: int = 60) -> Decimal:
    with localcontext() as context:
        context.prec = precision
        return Decimal(value.numerator).sqrt() / Decimal(value.denominator).sqrt()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--top", type=int, default=20)
    args = parser.parse_args()

    old, new = load(args.old), load(args.new)
    improved = []
    for score in sorted(old.keys() & new.keys()):
        previous = old[score]
        candidate = new[score]
        if candidate["cost_squared"] >= previous["cost_squared"]:
            continue
        delta = decimal_sqrt(previous["cost_squared"]) - decimal_sqrt(candidate["cost_squared"])
        improved.append(
            {
                "score": score,
                "residue_mod_6": score % 6,
                "delta": str(delta),
                "old": {"d": previous["d"], "q": previous["q"]},
                "new": {"d": candidate["d"], "q": candidate["q"]},
            }
        )

    ranked = sorted(improved, key=lambda item: Decimal(item["delta"]), reverse=True)
    result = {
        "old": str(args.old),
        "new": str(args.new),
        "common_scores": len(old.keys() & new.keys()),
        "improved_count": len(improved),
        "improved_residues_mod_6": dict(Counter(item["residue_mod_6"] for item in improved)),
        "minimum_improved_score": min((item["score"] for item in improved), default=None),
        "maximum_improved_score": max((item["score"] for item in improved), default=None),
        "maximum_new_denominator": max((item["new"]["d"] for item in improved), default=None),
        "largest_improvements": ranked[: args.top],
    }
    payload = json.dumps(result, indent=2, ensure_ascii=False)
    if args.out:
        _ws.output_path(args.out).write_text(payload, encoding="utf-8")
    print(payload)


if __name__ == "__main__":
    main()
