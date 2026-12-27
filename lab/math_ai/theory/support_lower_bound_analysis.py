"""Compare candidate support with the universal fixed-support lower bound.

If a score-M construction of cost t uses n positive coordinates, then

    M <= (n-1)t^2/(2n),

so n >= t^2/(t^2-2M).  Equality of the integer ceiling with the observed
support certifies minimal support conditional only on the candidate cost being
the true g(M).
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal, getcontext
import json
from pathlib import Path

getcontext().prec = 100


def ceiling_decimal(value: Decimal) -> int:
    integer = int(value)
    # Input costs are 100-digit decimal evaluations of algebraic numbers, so
    # an exact integer ratio can arrive a few ulps above that integer.
    tolerance = Decimal("1e-60") * max(Decimal(1), abs(value))
    if abs(value - integer) <= tolerance:
        return integer
    if abs(value - (integer + 1)) <= tolerance:
        return integer + 1
    return integer if value == integer else integer + 1


def support(construction: dict[str, object]) -> int:
    kind = construction["kind"]
    if kind == "common_denominator":
        return len(construction["parts"])
    if kind == "mixed_radical_types":
        return sum(int(item["multiplicity"]) for item in construction["types"])
    raise ValueError(f"unknown construction kind: {kind}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rows = []
    with _ws.open_input(args.input, newline="", encoding="utf-8") as handle:
        for source in csv.DictReader(handle):
            m = int(source["candidate_score"])
            t = Decimal(source["cost_decimal"])
            n = support(json.loads(source["construction_json"]))
            if m == 0:
                lower = 0
                ratio = Decimal(0)
            else:
                denominator = t * t - 2 * m
                if denominator <= 0:
                    raise ArithmeticError(f"nonpositive support denominator at M={m}")
                ratio = t * t / denominator
                lower = ceiling_decimal(ratio)
            rows.append(
                {
                    "M": m,
                    "cost": str(t),
                    "observed_support": n,
                    "continuous_support_ratio": str(ratio),
                    "support_lower_bound": lower,
                    "support_excess": n - lower,
                    "kind": source["kind"],
                    "method": source["method"],
                }
            )

    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    counts: dict[int, int] = {}
    for row in rows:
        excess = int(row["support_excess"])
        counts[excess] = counts.get(excess, 0) + 1
    largest = sorted(rows, key=lambda row: int(row["support_excess"]), reverse=True)[:20]
    print(
        json.dumps(
            {"rows": len(rows), "excess_distribution": counts, "largest_excess": largest}, indent=2
        )
    )


if __name__ == "__main__":
    main()
