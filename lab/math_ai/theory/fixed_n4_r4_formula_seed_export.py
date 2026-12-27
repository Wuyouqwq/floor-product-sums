"""Export deterministic M=6q+4 graph seeds directly from the closed formula.

No candidate table is read.  The output is consumable by
common/fixed_n4_graph_fast_search.cpp for non-symmetric unit-transfer search.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import math
from pathlib import Path


def winning_k(q: int) -> int:
    n = math.isqrt(q)
    return n if q < n * (n + 1) else n + 1


def cost(q: int, k: int) -> float:
    Q = q + 1
    if k * k <= q:
        return (4 * Q * Q + 2 * k * Q - k * k) / (Q * math.sqrt(Q + k))
    return (4 * Q + 2 * k - 1) / math.sqrt(Q + k)


def sample_q(q_max: int, count: int) -> list[int]:
    # Dense low range plus quadratic spacing through q_max, stable and unique.
    dense = min(250, q_max)
    values = set(range(1, dense + 1))
    remaining = max(1, count - dense)
    for index in range(remaining):
        fraction = (index + 1) / remaining
        values.add(max(1, min(q_max, round(q_max * fraction * fraction))))
    # Force branch boundaries and nearby points for every represented square.
    root_max = math.isqrt(q_max)
    stride = max(1, root_max // 250)
    for n in range(1, root_max + 1, stride):
        for q in (n * n, n * (n + 1) - 1, n * (n + 1), (n + 1) ** 2 - 1):
            if 1 <= q <= q_max:
                values.add(q)
    return sorted(values)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--q-max", type=int, default=16_666_666)
    parser.add_argument("--count", type=int, default=1500)
    args = parser.parse_args()
    rows = []
    for q in sample_q(args.q_max, args.count):
        Q = q + 1
        k = winning_k(q)
        a, b, e, c = Q + k, Q, Q - 1, Q - k
        rows.append((6 * q + 4, a, b, e, b, e, c, cost(q, k)))
    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("M", "w01", "w02", "w03", "w12", "w13", "w23", "cost"))
        writer.writerows(rows)
    print({"rows": len(rows), "q_min": rows[0][0] // 6, "q_max": (rows[-1][0] - 4) // 6})


if __name__ == "__main__":
    main()
