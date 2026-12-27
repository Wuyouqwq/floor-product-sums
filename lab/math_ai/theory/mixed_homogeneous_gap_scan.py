"""Rank two-square-class homogeneous templates by formal sharp-gap limit.

For fixed r and growing s,

    x_s = (sqrt(a))^r union (sqrt(b))^s,

where a,b are distinct squarefree integers.  Put c=floor(sqrt(a*b)).
Then

    M_s = a*C(r,2) + b*C(s,2) + c*r*s,
    T_s = r*sqrt(a) + s*sqrt(b),

and relative to L(M)=(1+sqrt(1+8M))/2,

    T_s-L(M_s) -> r*(sqrt(a*b)-c)/sqrt(b) + (sqrt(b)-1)/2.

Every block separately has an exact clique KKT certificate and all cross-edge
multipliers may be zero.  This does not imply survival on the global envelope.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from pathlib import Path


def squarefree(n: int) -> bool:
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--radical-max", type=int, default=200)
    parser.add_argument("--r-max", type=int, default=10_000)
    parser.add_argument("--all-r", action="store_true")
    parser.add_argument("--fixed-score-max", type=int)
    parser.add_argument("--top", type=int, default=500)
    parser.add_argument("--out", type=Path, default=Path("mixed_homogeneous_gap_templates.csv"))
    args = parser.parse_args()

    radicals = [n for n in range(2, args.radical_max + 1) if squarefree(n)]
    rows = []
    for a in radicals:
        for b in radicals:
            if a == b:
                continue
            root = math.sqrt(a * b)
            c = math.isqrt(a * b)
            if c * c == a * b:
                continue
            delta = root - c
            base = (math.sqrt(b) - 1.0) / 2.0
            slope = delta / math.sqrt(b)
            if slope <= 0 or base >= 1:
                continue
            maximum_r_below_one = min(args.r_max, math.ceil((1.0 - base) / slope) - 1)
            if maximum_r_below_one < 2:
                continue
            r_values = range(2, maximum_r_below_one + 1) if args.all_r else (maximum_r_below_one,)
            for r in r_values:
                fixed_score = a * r * (r - 1) // 2
                if args.fixed_score_max is not None and fixed_score > args.fixed_score_max:
                    break
                gap = base + r * slope
                rows.append(
                    {
                        "a": a,
                        "b": b,
                        "cross_floor": c,
                        "r": r,
                        "formal_limit_gap": gap,
                        "distance_to_one": 1.0 - gap,
                        "fixed_block_cost": r * math.sqrt(a),
                        "fixed_block_score": fixed_score,
                        "score_formula": f"{b}*C(s,2)+{c*r}*s+{fixed_score}",
                        "cost_formula": f"s*sqrt({b})+{r}*sqrt({a})",
                    }
                )
    rows.sort(key=lambda item: float(item["formal_limit_gap"]), reverse=True)
    if args.top > 0:
        rows = rows[: args.top]
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["a"])
        writer.writeheader()
        writer.writerows(rows)
    print({"radicals": len(radicals), "retained": len(rows), "top": rows[:20]})


if __name__ == "__main__":
    main()
