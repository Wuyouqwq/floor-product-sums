"""Merge symmetric fixed-graph polished candidates into a threshold table."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import csv
from decimal import Decimal
import json
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("polished_jsonl", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with _ws.open_input(args.baseline, encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    best = {}
    with _ws.open_input(args.polished_jsonl, encoding="utf-8") as stream:
        for line in stream:
            item = json.loads(line)
            m = int(item["M"])
            cost = Decimal(item["polished"]["cost"])
            if m not in best or cost < best[m][0]:
                best[m] = (cost, item)

    replacements = []
    merged = []
    for row in rows:
        m = int(row["M"])
        candidate = best.get(m)
        if candidate is None:
            merged.append(row)
            continue
        _, old_cost = exact_candidate(row["construction"], int(row["construction_score"]))
        new_cost, item = candidate
        tolerance = Decimal("1e-45") * max(Decimal(1), abs(old_cost))
        if new_cost + tolerance >= old_cost:
            merged.append(row)
            continue
        a, b, e, c = map(int, item["polished"]["demands"])
        score = a + 2 * b + 2 * e + c
        new_row = {
            "M": str(m),
            "cost": format(new_cost, ".21g"),
            "construction": f"symmetric:a={a}:b={b}:e={e}:c={c}",
            "construction_score": str(score),
        }
        merged.append(new_row)
        replacements.append(
            {
                "M": m,
                "residue_mod_6": m % 6,
                "old": row["construction"],
                "new": new_row["construction"],
                "delta": str(old_cost - new_cost),
            }
        )

    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("M", "cost", "construction", "construction_score")
        )
        writer.writeheader()
        writer.writerows(merged)

    summary = {
        "baseline": str(args.baseline),
        "polished_jsonl": str(args.polished_jsonl),
        "output": str(args.output),
        "replacement_count": len(replacements),
        "residues_mod_6": dict(Counter(item["residue_mod_6"] for item in replacements)),
        "largest_replacements": sorted(
            replacements, key=lambda item: Decimal(item["delta"]), reverse=True
        )[:20],
        "status": "symmetric fixed-graph candidate polishing, not global graph enumeration",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
