#!/usr/bin/env python3
"""Generate fixed-block/variable-block radical templates with limit gap < 1.

For ``(sqrt(a))^r,(sqrt(b))^s`` with fixed r and variable s, write

    score = b*C(s,2) + floor(sqrt(ab))*r*s + a*C(r,2).

The asymptotic difference between its cost and the rigorous score lower bound
is

    r*(sqrt(a)-floor(sqrt(ab))/sqrt(b)) + (sqrt(b)-1)/2.

Only templates with this positive limit below one can repeatedly compete with
the unit triangular fallback.  Generation uses Decimal arithmetic and is
complete for the declared squarefree ranges, r>=2, and fixed block score cap.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path


def squarefree_sieve(limit: int) -> list[bool]:
    result = [True] * (limit + 1)
    if limit >= 0:
        result[0] = False
    for p in range(2, math.isqrt(limit) + 1):
        square = p * p
        for multiple in range(square, limit + 1, square):
            result[multiple] = False
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--a-max", type=int, required=True)
    parser.add_argument("--b-max-exclusive", type=int, default=9)
    parser.add_argument("--fixed-score-max", type=int, required=True)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    if args.a_max < 2 or args.b_max_exclusive <= 2:
        raise SystemExit("ranges must contain squarefree radicands >=2")
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)

    squarefree = squarefree_sieve(max(args.a_max, args.b_max_exclusive - 1))
    b_values = [b for b in range(2, args.b_max_exclusive) if squarefree[b]]
    roots = {n: Decimal(n).sqrt() for n in range(2, args.a_max + 1) if squarefree[n]}
    one = Decimal(1)
    rows = []
    for a, root_a in roots.items():
        for b in b_values:
            if a == b:
                continue
            root_b = roots.get(b, Decimal(b).sqrt())
            cross = math.isqrt(a * b)
            slope = root_a - Decimal(cross) / root_b
            intercept = (root_b - one) / Decimal(2)
            # Distinct squarefree a,b make sqrt(ab) irrational, hence slope>0.
            if slope <= 0:
                raise RuntimeError((a, b, cross, slope))
            r = 2
            while True:
                fixed_score = a * r * (r - 1) // 2
                if fixed_score > args.fixed_score_max:
                    break
                gap = Decimal(r) * slope + intercept
                if gap >= one:
                    break
                rows.append(
                    {
                        "a": a,
                        "b": b,
                        "cross_floor": cross,
                        "r": r,
                        "formal_limit_gap": format(gap, "f"),
                        "distance_to_one": format(one - gap, "f"),
                        "fixed_block_cost": format(Decimal(r) * root_a, "f"),
                        "fixed_block_score": fixed_score,
                        "score_formula": f"{b}*C(s,2)+{cross*r}*s+{fixed_score}",
                        "cost_formula": f"s*sqrt({b})+{r}*sqrt({a})",
                    }
                )
                r += 1

    rows.sort(
        key=lambda row: (
            -Decimal(str(row["formal_limit_gap"])),
            int(row["a"]),
            int(row["b"]),
            int(row["r"]),
        )
    )
    fields = [
        "a",
        "b",
        "cross_floor",
        "r",
        "formal_limit_gap",
        "distance_to_one",
        "fixed_block_cost",
        "fixed_block_score",
        "score_formula",
        "cost_formula",
    ]
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "a_max": args.a_max,
        "b_values": b_values,
        "fixed_score_max": args.fixed_score_max,
        "precision": args.precision,
        "template_count": len(rows),
        "criterion": "formal_limit_gap < 1",
        "r_min": 2,
        "squarefree_a_and_b": True,
        "csv_sha256": sha256(args.out),
    }
    _ws.output_path(args.out.with_suffix(".summary.json")).write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
