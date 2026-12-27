"""High-precision merge for ``fixed_n4_symmetric_graph_scan`` winners."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate
from math_ai.theory.fixed_n4_symmetric_polish import reduced_value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("scan", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rows = list(csv.DictReader(_ws.open_input(args.baseline, encoding="utf-8", newline="")))
    scans = {
        int(row["M"]): tuple(int(row[key]) for key in ("a", "b", "e", "c"))
        for row in csv.DictReader(_ws.open_input(args.scan, encoding="utf-8", newline=""))
    }
    merged = []
    replacements = []
    for row in rows:
        m = int(row["M"])
        demands = scans.get(m)
        if demands is None:
            merged.append(row)
            continue
        a, b, e, c = demands
        if a + 2 * b + 2 * e + c != m:
            raise ArithmeticError(f"demand sum mismatch at M={m}: {demands}")
        value, _, _, _ = reduced_value(a, b, e, c, precision=120)
        old_score = int(row["construction_score"])
        _, old_cost = exact_candidate(row["construction"], old_score, precision=120)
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
    print(
        json.dumps(
            {
                "baseline": str(args.baseline),
                "scan": str(args.scan),
                "output": str(args.output),
                "replacement_count": len(replacements),
                "largest_replacements": sorted(
                    replacements, key=lambda item: Decimal(item["delta"]), reverse=True
                )[:30],
                "status": "exact symmetric-graph candidates; scan window remains heuristic",
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
