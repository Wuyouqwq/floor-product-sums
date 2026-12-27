"""Extract asymptotic sharp-gap constants from bounded-defect frontier rows.

For a fixed template

    x_r = (q^r, p_1, ..., p_k) / sqrt(d)

with q^2/d=A integral, its score is

    A*C(r,2) + B*r + C,  B=sum floor(q*p_i/d),

and its cost is (q*r+P)/sqrt(d).  Relative to
L(M)=(1+sqrt(1+8M))/2, the formal limiting gap is

    P/sqrt(d) - (B-A/2)*sqrt(d)/q - 1/2.

Only templates actually observed on an input candidate frontier are emitted.
Survival for arbitrarily large r remains a conjecture.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


def parse_parts(raw: str) -> list[int]:
    return [int(value) for value in raw.split()]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    templates: dict[tuple[int, int, tuple[int, ...]], dict[str, object]] = {}
    with _ws.open_input(args.input, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            d = int(row["d"])
            q = int(row["main_part"])
            if (q * q) % d:
                continue
            parts = parse_parts(row["parts"])
            counts = Counter(parts)
            main_count = counts.pop(q, 0)
            tails = tuple(
                sorted((part for part, count in counts.items() for _ in range(count)), reverse=True)
            )
            if main_count == 0:
                continue
            A = q * q // d
            B = sum((q * part) // d for part in tails)
            P = sum(tails)
            alpha = q / math.sqrt(d)
            limit_gap = P / math.sqrt(d) - (B - A / 2) / alpha - 0.5
            m = int(row["step_m"])
            cost = float(row["cost"])
            lower = (1 + math.sqrt(1 + 8 * m)) / 2
            key = (d, q, tails)
            item = templates.setdefault(
                key,
                {
                    "d": d,
                    "main_part": q,
                    "tails": " ".join(map(str, tails)),
                    "A": A,
                    "B": B,
                    "P": P,
                    "formal_limit_gap": limit_gap,
                    "observations": 0,
                    "minimum_main_count": main_count,
                    "maximum_main_count": main_count,
                    "largest_M": m,
                    "gap_at_largest_M": cost - lower,
                },
            )
            item["observations"] = int(item["observations"]) + 1
            item["minimum_main_count"] = min(int(item["minimum_main_count"]), main_count)
            item["maximum_main_count"] = max(int(item["maximum_main_count"]), main_count)
            if m > int(item["largest_M"]):
                item["largest_M"] = m
                item["gap_at_largest_M"] = cost - lower

    rows = sorted(
        templates.values(), key=lambda item: float(item["formal_limit_gap"]), reverse=True
    )
    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["d"])
        writer.writeheader()
        writer.writerows(rows)
    print({"templates": len(rows), "top": rows[:10]})


if __name__ == "__main__":
    main()
