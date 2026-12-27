#!/usr/bin/env python3
"""Print compact diagnostics for a merged frontier CSV."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


def canonical(d: int, parts: list[int]) -> tuple[int, list[int]]:
    while True:
        g = math.gcd(*parts)
        divisor = next((p for p in range(2, g + 1) if g % p == 0 and d % (p * p) == 0), None)
        if divisor is None:
            return d, parts
        d //= divisor * divisor
        parts = [q // divisor for q in parts]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("--after", type=int, default=100)
    args = parser.parse_args()
    with _ws.open_input(args.csv, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    methods = Counter(row["method"] for row in rows)
    print(f"steps={len(rows)} methods={dict(methods)}")
    print("non-classical canonical denominator steps:")
    for row in rows:
        if int(row["step_m"]) <= args.after:
            continue
        parts = list(map(int, row["parts"].split()))
        d, parts = canonical(int(row["d"]), parts)
        if d in {1, 2, 3}:
            continue
        levels = []
        for q in sorted(set(parts), reverse=True):
            levels.append(f"{q}^{parts.count(q)}")
        print(
            f"{row['range_start']:>4}-{row['step_m']:<4} "
            f"T={float(row['cost']):.12f} d={d:<4} "
            f"L={sum(parts):<4} S={row['score']:<4} "
            f"[{', '.join(levels)}] {row['method']} {row['source']}"
        )


if __name__ == "__main__":
    main()
