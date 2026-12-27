"""Merge exact four-tight-edge candidates from an active-set census."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate
from math_ai.theory.fixed_n4_tight4 import coordinates, cost as tight4_cost, maximum_deficit

SUPPORTED = {(0, 1, 2, 5), (0, 1, 3, 5)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("active_jsonl", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with _ws.open_input(args.baseline, encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    candidates = {}
    with _ws.open_input(args.active_jsonl, encoding="utf-8") as stream:
        for line in stream:
            item = json.loads(line)
            active = tuple(map(int, item["active_edge_indices"]))
            if active not in SUPPORTED:
                continue
            weights = tuple(map(int, item["weights"]))
            x = coordinates(weights, active, precision=120)
            deficit = maximum_deficit(weights, x)
            if deficit > Decimal("1e-90"):
                continue
            value = tight4_cost(weights, active, precision=120)
            m = int(item["M"])
            if m not in candidates or value < candidates[m][0]:
                candidates[m] = (value, weights, active)

    replacements = []
    merged = []
    for row in rows:
        m = int(row["M"])
        candidate = candidates.get(m)
        if candidate is None:
            merged.append(row)
            continue
        old_score = int(row["construction_score"])
        _, old_cost = exact_candidate(row["construction"], old_score)
        value, weights, active = candidate
        # The two exact formulas may be evaluated under different Decimal
        # contexts; ignore representation noise far below any material change.
        if value + Decimal("1e-18") * max(Decimal(1), old_cost) >= old_cost:
            merged.append(row)
            continue
        active_text = "".join(map(str, active))
        description = f"tight4:w={','.join(map(str, weights))}:h={active_text}"
        new_row = {
            "M": str(m),
            "cost": format(value, ".21g"),
            "construction": description,
            "construction_score": str(sum(weights)),
        }
        merged.append(new_row)
        replacements.append(
            {"M": m, "old": row["construction"], "new": description, "delta": str(old_cost - value)}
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
                "active_jsonl": str(args.active_jsonl),
                "output": str(args.output),
                "replacement_count": len(replacements),
                "replacements": replacements,
                "status": "exact radical fixed-graph candidates; global graph enumeration is separate",
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
