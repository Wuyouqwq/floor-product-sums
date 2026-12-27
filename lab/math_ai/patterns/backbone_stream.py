"""Streaming exact enumeration of the all-d homogeneous-tail backbone.

Only d in {1,2,3,5,6,7} need to be merged:

* d=4,8,9 are directly dominated by scaled d=1,2,1 candidates;
* every d>=10 with at least two full d-blocks is strictly dominated by d=1;
* candidates with fewer than two full blocks are dominated by the two-point
  homogeneous construction of their single edge weight.

The proof is recorded in BACKBONE_ANALYSIS.md.  Thus a request such as
`--claimed-d-max 5000` is covered analytically rather than by enumerating 5000
denominators.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import heapq
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score

WINNER_DENOMINATORS = (1, 2, 3, 5, 6, 7)


@dataclass(slots=True)
class Summary:
    type_count: int = 0
    cost_count: int = 0
    first: dict[str, object] | None = None
    last: dict[str, object] | None = None
    gap_sum: float = 0.0
    gap_min: float = math.inf
    gap_max: float = -math.inf


EVENT_FIELDS = (
    "score",
    "cost_squared",
    "cost",
    "universal_lower_bound",
    "gap_over_universal_lower_bound",
    "family",
    "parameters",
    "status",
    "d",
    "q",
)


def enumerate_stream(t_max: float, out_path: Path | None) -> tuple[int, int, dict[int, Summary]]:
    heap: list[tuple[Fraction, int, int, int]] = []
    q_limits: dict[int, int] = {}
    serial = 0
    for d in WINNER_DENOMINATORS:
        q = 2 * d
        q_limits[d] = math.floor(t_max * math.sqrt(d) + 1e-12)
        if q <= q_limits[d]:
            heapq.heappush(heap, (Fraction(q * q, d), serial, d, q))
            serial += 1

    summaries = {d: Summary() for d in WINNER_DENOMINATORS}
    previous_score = -1
    event_cost_count = 0
    event_type_count = 0
    if out_path is not None:
        _ws.output_path(out_path.parent).mkdir(parents=True, exist_ok=True)
        output_file = _ws.output_path(out_path).open("w", newline="", encoding="utf-8")
        writer = csv.DictWriter(output_file, fieldnames=EVENT_FIELDS)
        writer.writeheader()
    else:
        output_file = None
        writer = None
    try:
        while heap:
            cost_squared = heap[0][0]
            group: list[tuple[int, int]] = []
            while heap and heap[0][0] == cost_squared:
                _, _, d, q = heapq.heappop(heap)
                group.append((d, q))
                next_q = q + 1
                if next_q <= q_limits[d]:
                    heapq.heappush(
                        heap,
                        (Fraction(next_q * next_q, d), serial, d, next_q),
                    )
                    serial += 1

            best = max(homogeneous_tail_score(d, q) for d, q in group)
            if best <= previous_score:
                continue
            winners = [(d, q) for d, q in group if homogeneous_tail_score(d, q) == best]
            event_cost_count += 1
            event_type_count += len(winners)
            winning_ds = {d for d, _ in winners}
            for d in winning_ds:
                summaries[d].cost_count += 1
            for d, q in winners:
                row: dict[str, object] = {
                    "score": best,
                    "cost_squared": (f"{cost_squared.numerator}/{cost_squared.denominator}"),
                    "cost": math.sqrt(float(cost_squared)),
                    "universal_lower_bound": (1.0 + math.sqrt(1.0 + 8.0 * best)) / 2.0,
                    "family": "homogeneous_plus_tail",
                    "parameters": f"d={d},q={q}",
                    "status": "exact_within_generalized_backbone",
                    "d": d,
                    "q": q,
                }
                row["gap_over_universal_lower_bound"] = float(row["cost"]) - float(
                    row["universal_lower_bound"]
                )
                if writer is not None:
                    writer.writerow(row)
                summary = summaries[d]
                summary.type_count += 1
                gap = float(row["gap_over_universal_lower_bound"])
                summary.gap_sum += gap
                summary.gap_min = min(summary.gap_min, gap)
                summary.gap_max = max(summary.gap_max, gap)
                if summary.first is None:
                    summary.first = dict(row)
                summary.last = dict(row)
            previous_score = best
    finally:
        if output_file is not None:
            output_file.close()
    return event_cost_count, event_type_count, summaries


def write_summary(
    path: Path,
    t_max: float,
    claimed_d_max: int,
    event_cost_count: int,
    event_type_count: int,
    summaries: dict[int, Summary],
) -> None:
    fields = (
        "d",
        "candidate_count",
        "type_count",
        "cost_count",
        "frequency_per_cost_unit",
        "visibility_fraction",
        "gap_min",
        "gap_max",
        "gap_mean",
        "gap_last",
        "asymptotic_gap_prediction",
        "first_score",
        "first_q",
        "first_cost_squared",
        "first_cost",
        "last_score",
        "last_q",
        "last_cost_squared",
        "last_cost",
        "t_max",
        "claimed_d_max",
        "d_reduction_status",
    )
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for d in WINNER_DENOMINATORS:
            summary = summaries[d]
            first = summary.first or {}
            last = summary.last or {}
            candidate_count = max(0, math.floor(t_max * math.sqrt(d) + 1e-12) - 2 * d + 1)
            writer.writerow(
                {
                    "d": d,
                    "candidate_count": candidate_count,
                    "type_count": summary.type_count,
                    "cost_count": summary.cost_count,
                    "frequency_per_cost_unit": summary.cost_count / t_max,
                    "visibility_fraction": (
                        summary.type_count / candidate_count if candidate_count else 0.0
                    ),
                    "gap_min": summary.gap_min if summary.type_count else "",
                    "gap_max": summary.gap_max if summary.type_count else "",
                    "gap_mean": summary.gap_sum / summary.type_count if summary.type_count else "",
                    "gap_last": last.get("gap_over_universal_lower_bound", ""),
                    "asymptotic_gap_prediction": (math.sqrt(d) - 1.0) / 2.0,
                    "first_score": first.get("score", ""),
                    "first_q": first.get("q", ""),
                    "first_cost_squared": first.get("cost_squared", ""),
                    "first_cost": first.get("cost", ""),
                    "last_score": last.get("score", ""),
                    "last_q": last.get("q", ""),
                    "last_cost_squared": last.get("cost_squared", ""),
                    "last_cost": last.get("cost", ""),
                    "t_max": t_max,
                    "claimed_d_max": claimed_d_max,
                    "d_reduction_status": "proved reduction to d in {1,2,3,5,6,7}",
                }
            )

    metadata = {
        "t_max": t_max,
        "claimed_d_max": claimed_d_max,
        "enumerated_denominators": list(WINNER_DENOMINATORS),
        "excluded_denominators": {
            "4": "dominated by d=1 after q -> floor(q/2)",
            "8": "dominated by d=2 after q -> floor(q/2)",
            "9": "dominated by d=1 after q -> floor(q/3)",
            "10_and_above": "strictly dominated by d=1 for r>=2; r<2 separately dominated",
        },
        "event_cost_count": event_cost_count,
        "event_type_count": event_type_count,
        "status": "exact within the homogeneous-plus-one-tail family",
    }
    _ws.output_path(path.with_suffix(".json")).write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=float, default=100_000.0)
    parser.add_argument("--claimed-d-max", type=int, default=5000)
    parser.add_argument("--out-prefix", type=Path, default=Path("backbone_stream"))
    parser.add_argument("--summary-only", action="store_true")
    args = parser.parse_args()
    if args.t_max < 2 or args.claimed_d_max < 10:
        raise SystemExit("require t_max>=2 and claimed_d_max>=10")
    events_path = args.out_prefix.with_name(args.out_prefix.name + "_events.csv")
    summary_path = args.out_prefix.with_name(args.out_prefix.name + "_summary.csv")
    event_cost_count, event_type_count, summaries = enumerate_stream(
        args.t_max, None if args.summary_only else events_path
    )
    write_summary(
        summary_path,
        args.t_max,
        args.claimed_d_max,
        event_cost_count,
        event_type_count,
        summaries,
    )
    print(
        f"t_max={args.t_max:g}; exact event costs={event_cost_count}; "
        f"winner types={event_type_count}"
    )
    for d, summary in summaries.items():
        print(
            f"d={d}: types={summary.type_count}, costs={summary.cost_count}, "
            f"first={summary.first}, last={summary.last}"
        )


if __name__ == "__main__":
    main()
