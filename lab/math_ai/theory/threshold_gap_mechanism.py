"""Audit the X4 -> homogeneous sqrt(2) mechanism behind large threshold gaps."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import csv
from decimal import Decimal, localcontext
import json
import re

INPUT = (
    _ws.data_dir("frontier")
    / "merged_m100000000"
    / "final_compact_cap10"
    / "final_frontier_steps_compact.csv"
)
OUTPUT = _ws.data_dir("results") / "threshold_gap_mechanism.json"


def lower_bound(m: int, precision: int = 100) -> Decimal:
    with localcontext() as context:
        context.prec = precision
        return (Decimal(1) + (Decimal(1) + Decimal(8) * m).sqrt()) / 2


def main() -> None:
    rows = list(csv.DictReader(_ws.open_input(INPUT, encoding="utf-8", newline="")))
    events = []
    all_gaps = []
    for index, row in enumerate(rows):
        start = int(row["range_start"])
        cost = Decimal(row["cost_decimal"])
        gap = cost - lower_bound(start)
        all_gaps.append((gap, start, row["cost_expression"]))
        match = re.fullmatch(r"(\d+)/sqrt\(2\)", row["cost_expression"])
        if not match or int(match.group(1)) % 2:
            continue
        r = int(match.group(1)) // 2
        if start != (r - 1) ** 2 + 3:
            continue
        previous = rows[index - 1] if index else None
        events.append(
            {
                "r": r,
                "start_threshold": start,
                "homogeneous_score": r * (r - 1),
                "previous_score": int(previous["candidate_score"]) if previous else None,
                "previous_cost_expression": previous["cost_expression"] if previous else None,
                "gap_decimal": str(gap),
            }
        )
    all_gaps.sort(reverse=True)
    with localcontext() as context:
        context.prec = 100
        limit = Decimal(2).sqrt() - Decimal(1) / 2
    result = {
        "input": str(INPUT),
        "mechanism_event_count": len(events),
        "events": events,
        "largest_observed_threshold_gap": {
            "gap": str(all_gaps[0][0]),
            "threshold": all_gaps[0][1],
            "cost_expression": all_gaps[0][2],
        },
        "mechanism_limit": str(limit),
        "largest_gap_distance_to_limit": str(limit - all_gaps[0][0]),
        "identity": "X4(s=r-7) has score r^2-2r+3; when it is the immediate predecessor, the homogeneous sqrt(2) platform starts at (r-1)^2+3.",
        "gap_formula": "r*sqrt(2) - (1+sqrt(8*r^2-16*r+33))/2",
        "status": "Exact within the recorded candidate envelope; infinitely many visible occurrences and global limsup remain conjectural.",
    }
    write_json(OUTPUT, result, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
