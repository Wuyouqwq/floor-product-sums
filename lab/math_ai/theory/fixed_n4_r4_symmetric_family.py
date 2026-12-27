"""Scan an exact one-parameter symmetric demand family for ``M = 6q+4``.

For integers ``q>=1`` and ``1<=k<=q`` consider

    (a,b,e,c) = (q+k+1, q+1, q, q-k+1)

and the reversed endpoint orientation with ``a`` and ``c`` exchanged.  Both
graphs have total demand ``a+2b+2e+c = 6q+4``.  The family was inferred from
the integer-graph local optima; near square ``q`` it often beats every finite
common-denominator representative because the fixed graph can be optimized
directly.

This script scans a generous deterministic k-window, evaluates each graph by
the exact one-dimensional symmetric reduction, and merges strict improvements
into an existing candidate table.  It is a family search, not a proof that no
other integer graph wins.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import csv
from decimal import Decimal
import json
import math
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate
from math_ai.theory.fixed_n4_symmetric_polish import reduced_value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--window-factor", type=int, default=3)
    parser.add_argument("--window-offset", type=int, default=12)
    args = parser.parse_args()

    rows = list(csv.DictReader(_ws.open_input(args.baseline, encoding="utf-8", newline="")))
    replacements = []
    candidate_rows = []
    merged = []
    for row in rows:
        m = int(row["M"])
        if m < 10 or m % 6 != 4:
            merged.append(row)
            continue
        q = (m - 4) // 6
        k_max = min(q, args.window_factor * math.isqrt(q + 1) + args.window_offset)
        best = None
        for k in range(1, k_max + 1):
            high, low = q + k + 1, q - k + 1
            for orientation, (a, c) in enumerate(((high, low), (low, high))):
                b, e = q + 1, q
                value, A, C, D = reduced_value(a, b, e, c, precision=100)
                candidate = (value, a, b, e, c, k, orientation, A, C, D)
                if best is None or candidate[0] < best[0]:
                    best = candidate
        assert best is not None
        value, a, b, e, c, k, orientation, A, C, D = best
        candidate_rows.append(
            {
                "M": m,
                "q": q,
                "k": k,
                "orientation": orientation,
                "demands": [a, b, e, c],
                "cost": str(value),
                "coordinates": [str(A), str(A), str(C), str(D)],
                "k_window_max": k_max,
            }
        )
        old_score = int(row["construction_score"])
        _, old_cost = exact_candidate(row["construction"], old_score, precision=100)
        tolerance = Decimal("2e-18") * max(Decimal(1), abs(old_cost))
        if value + tolerance >= old_cost:
            merged.append(row)
            continue
        description = f"symmetric:a={a}:b={b}:e={e}:c={c}"
        merged.append(
            {
                "M": str(m),
                "cost": format(value, ".21g"),
                "construction": description,
                "construction_score": str(m),
            }
        )
        replacements.append(
            {
                "M": m,
                "q": q,
                "k": k,
                "orientation": orientation,
                "old": row["construction"],
                "new": description,
                "delta": str(old_cost - value),
            }
        )

    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("M", "cost", "construction", "construction_score")
        )
        writer.writeheader()
        writer.writerows(merged)
    if args.candidates is not None:
        with _ws.output_path(args.candidates).open("w", encoding="utf-8") as stream:
            for item in candidate_rows:
                stream.write(json.dumps(item, ensure_ascii=False) + "\n")

    summary = {
        "baseline": str(args.baseline),
        "output": str(args.output),
        "scanned_q": len(candidate_rows),
        "replacement_count": len(replacements),
        "winning_orientation_counts": dict(Counter(item["orientation"] for item in replacements)),
        "maximum_winning_k": max((item["k"] for item in replacements), default=0),
        "largest_replacements": sorted(
            replacements, key=lambda item: Decimal(item["delta"]), reverse=True
        )[:30],
        "status": "exact symmetric family candidates; not a complete integer-graph search",
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
