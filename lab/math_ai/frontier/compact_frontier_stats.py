#!/usr/bin/env python3
"""Structural/gap statistics for million-scale compact generalized frontiers."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from collections import Counter, defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

from math_ai.frontier.schemas import PLATFORM_CATALOG_FIELDS, frontier_structure


def lower_bound(m: int) -> Decimal:
    return (Decimal(1) + Decimal(1 + 8 * m).sqrt()) / Decimal(2)


# Public compatibility name; implementation and schema mapping live centrally.
structure = frontier_structure


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=Path, required=True)
    parser.add_argument("--old-prefix", type=Path)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)
    by_family = Counter()
    by_source = Counter()
    max_tail_by_family = defaultdict(int)
    first_denominator = {}
    first_alphabet = {}
    first_tail_above_six = None
    max_tail = 0
    max_types = 0
    platform_count = 0
    previous = None
    narrow = None
    threshold_max = None
    threshold_min = None
    actual_max = None

    catalog_path = args.out / "platform_catalog.csv"
    with (
        _ws.open_input(args.steps, newline="", encoding="utf-8") as source,
        _ws.output_path(catalog_path).open("w", newline="", encoding="utf-8") as target,
    ):
        reader = csv.DictReader(source)
        writer = csv.DictWriter(target, fieldnames=PLATFORM_CATALOG_FIELDS)
        writer.writeheader()
        for raw in reader:
            construction = json.loads(raw["construction_json"])
            row = {
                "start": int(raw["range_start"]),
                "end": int(raw["range_end"]),
                "score": int(raw["candidate_score"]),
                "cost": Decimal(raw["cost_decimal"]),
                "expression": raw["cost_expression"],
                "kind": raw["kind"],
                "method": raw["method"],
                "source": raw["source"],
                **structure(construction),
            }
            writer.writerow(
                {
                    "range_start": row["start"],
                    "range_end": row["end"],
                    "candidate_score": row["score"],
                    "cost_decimal": format(row["cost"], "f"),
                    "cost_expression": row["expression"],
                    **{
                        key: row[key]
                        for key in ("family", "source", "tail", "types", "denominator", "alphabet")
                    },
                }
            )

            platform_count += 1
            by_family[row["family"]] += 1
            by_source[row["source"]] += 1
            max_tail = max(max_tail, row["tail"])
            max_types = max(max_types, row["types"])
            max_tail_by_family[row["family"]] = max(max_tail_by_family[row["family"]], row["tail"])
            if row["tail"] > 6 and first_tail_above_six is None:
                first_tail_above_six = {
                    "m": row["start"],
                    "family": row["family"],
                    "tail": row["tail"],
                }
            if row["denominator"] != "" and str(row["denominator"]) not in first_denominator:
                first_denominator[str(row["denominator"])] = row["start"]
            if row["alphabet"] not in first_alphabet:
                first_alphabet[row["alphabet"]] = row["start"]

            if previous is not None:
                gap = row["cost"] - previous["cost"]
                if narrow is None or gap < narrow[0]:
                    narrow = (gap, previous, row)
            for key, endpoint in (("start", "start"), ("end", "end"), ("score", "score")):
                gap = row["cost"] - lower_bound(row[endpoint])
                current = {"row": row, "gap": gap}
                if key == "start" and (threshold_max is None or gap > threshold_max["gap"]):
                    threshold_max = current
                elif key == "end" and (threshold_min is None or gap < threshold_min["gap"]):
                    threshold_min = current
                elif key == "score" and (actual_max is None or gap > actual_max["gap"]):
                    actual_max = current
            previous = row

    if platform_count == 0:
        raise ValueError("compact frontier steps CSV has no data rows")
    if narrow is None:
        raise ValueError("at least two platforms are required to compute adjacent cost gaps")

    prefix_summary = {"compared": False}
    if args.old_prefix:
        differences = []
        difference_count = 0
        old_max = 0
        checked = 0
        with (
            _ws.open_input(args.steps, newline="", encoding="utf-8") as step_handle,
            _ws.open_input(args.old_prefix, newline="", encoding="utf-8") as old_handle,
        ):
            step_reader = csv.DictReader(step_handle)
            step = next(step_reader, None)
            old_reader = csv.DictReader(old_handle)
            compact = "range_start" in (old_reader.fieldnames or ())
            for old in old_reader:
                if compact:
                    point = int(old["range_start"])
                    old_max = max(old_max, int(old["range_end"]))
                else:
                    point = int(old["m"])
                    if point == 0:
                        continue
                    old_max = max(old_max, point)
                while step is not None and point > int(step["range_end"]):
                    step = next(step_reader, None)
                if step is None:
                    raise ValueError(f"old prefix reaches beyond new frontier at {point}")
                delta = Decimal(step["cost_decimal"]) - Decimal(old["cost_decimal"])
                checked += 1
                if abs(delta) > Decimal("1e-70"):
                    difference_count += 1
                    if len(differences) < 20:
                        differences.append(point)
        prefix_summary = {
            "compared": True,
            "input_format": "compact_intervals" if compact else "per_m",
            "prefix_max": old_max,
            "rows_or_points_checked": checked,
            "cost_difference_count": difference_count,
            "first_differences": differences,
        }

    summary = {
        "m_max": int(row["end"]),
        "platform_count": platform_count,
        "platforms_by_family": dict(sorted(by_family.items())),
        "platforms_by_source": dict(sorted(by_source.items())),
        "first_denominator_events": first_denominator,
        "first_alphabet_events": first_alphabet,
        "modal_tail_structure": {
            "maximum_tail_count": max_tail,
            "maximum_distinct_types": max_types,
            "first_tail_above_six": first_tail_above_six,
            "maximum_tail_by_family": dict(sorted(max_tail_by_family.items())),
        },
        "narrowest_adjacent_cost_gap": {
            "gap": format(narrow[0], "f"),
            "previous_range": [narrow[1]["start"], narrow[1]["end"]],
            "current_range": [narrow[2]["start"], narrow[2]["end"]],
            "previous_expression": narrow[1]["expression"],
            "current_expression": narrow[2]["expression"],
        },
        "threshold_gap_extrema": {
            "maximum_gap": format(threshold_max["gap"], "f"),
            "maximum_m": threshold_max["row"]["start"],
            "minimum_gap": format(threshold_min["gap"], "f"),
            "minimum_m": threshold_min["row"]["end"],
        },
        "candidate_actual_score_gap_maximum": {
            "gap": format(actual_max["gap"], "f"),
            "score": actual_max["row"]["score"],
            "range": [actual_max["row"]["start"], actual_max["row"]["end"]],
            "family": actual_max["row"]["family"],
            "expression": actual_max["row"]["expression"],
        },
        "prefix_comparison": prefix_summary,
        "warning": "Statistics describe the compact candidate union, not proven global optima.",
    }
    _ws.output_path(args.out / "stats.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
