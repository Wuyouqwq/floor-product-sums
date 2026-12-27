"""Enumerate the all-d homogeneous-plus-one-tail backbone exactly."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=float, default=1000.0)
    parser.add_argument("--d-max", type=int, default=100)
    parser.add_argument("--out", type=Path, default=Path("backbone_winners.csv"))
    args = parser.parse_args()
    groups: dict[Fraction, list[tuple[int, int, int]]] = defaultdict(list)
    for d in range(1, args.d_max + 1):
        q_max = int(math.floor(args.t_max * math.sqrt(d) + 1e-12))
        for q in range(2 * d, q_max + 1):
            score = homogeneous_tail_score(d, q)
            groups[Fraction(q * q, d)].append((score, d, q))

    events: list[dict[str, object]] = []
    previous = -1
    for cost_squared in sorted(groups):
        best = max(score for score, _, _ in groups[cost_squared])
        if best <= previous:
            continue
        for score, d, q in groups[cost_squared]:
            if score == best:
                events.append(
                    {
                        "score": score,
                        "cost_squared": f"{cost_squared.numerator}/{cost_squared.denominator}",
                        "cost": math.sqrt(float(cost_squared)),
                        "family": "homogeneous_plus_tail",
                        "parameters": f"d={d},q={q}",
                        "status": "heuristic_backbone",
                        "d": d,
                        "q": q,
                    }
                )
        previous = best
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(events[0]))
        writer.writeheader()
        writer.writerows(events)
    winners = sorted({int(row["d"]) for row in events})
    nonclassic = [row for row in events if int(row["d"]) > 3]
    print(f"events/types={len(events)}; winning denominators={winners}")
    print(f"events with d>3: {len(nonclassic)}")
    for row in nonclassic[:100]:
        print(f"M={row['score']} cost={row['cost']:.10g} d={row['d']} q={row['q']}")


if __name__ == "__main__":
    main()
