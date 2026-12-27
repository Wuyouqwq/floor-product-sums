"""Descriptive audit of the current M<=10000 heuristic frontier."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
import math

from ._io import iter_jsonl, write_json

FRONTIER = _ws.data_dir("frontier")
RESULTS = _ws.data_dir("results")
INPUT = FRONTIER / "merged_m10000" / "final_v2" / "final_frontier_states.jsonl"


def coordinate_value(coordinate: dict[str, object]) -> Decimal:
    kind = coordinate["kind"]
    if kind == "sqrt":
        return Decimal(int(coordinate["radicand"])).sqrt()
    if kind == "rational_over_sqrt":
        return Decimal(int(coordinate["numerator"])) / Decimal(int(coordinate["radicand"])).sqrt()
    raise ValueError(f"unknown coordinate kind: {kind}")


def features(row: dict[str, object]) -> dict[str, object]:
    construction = row["construction"]
    if construction["kind"] == "common_denominator":
        d = int(construction["denominator"])
        parts = [int(value) for value in construction["parts"]]
        root = Decimal(d).sqrt()
        support = len(parts)
        maximum_coordinate = Decimal(max(parts)) / root
        distinct_types = len(set(parts))
        denominator: int | None = d
    else:
        types = construction["types"]
        support = sum(int(item["multiplicity"]) for item in types)
        maximum_coordinate = max(coordinate_value(item["coordinate"]) for item in types)
        distinct_types = len(types)
        denominator = None

    score = int(row["candidate_score"])
    cost = Decimal(str(row["cost_decimal"]))
    lower_bound = Decimal(2 * score).sqrt() if score else Decimal(0)
    sharp_lower_bound = (
        (Decimal(1) + Decimal(1 + 8 * score).sqrt()) / Decimal(2) if score else Decimal(0)
    )
    return {
        "range_start": int(row["range_start"]),
        "range_end_observed": int(row["range_end_observed"]),
        "candidate_score": score,
        "plateau_width_observed": int(row["range_end_observed"]) - int(row["range_start"]) + 1,
        "cost": cost,
        "cost_expression": row["cost_expression"],
        "kind": row["kind"],
        "method": row["method"],
        "source": row["source"],
        "support": support,
        "distinct_coordinate_types": distinct_types,
        "denominator": denominator,
        "maximum_coordinate": maximum_coordinate,
        "all_coordinates_at_most_2": maximum_coordinate <= 2,
        "excess_over_sqrt_2m": cost - lower_bound,
        "excess_over_sharp_bound": cost - sharp_lower_bound,
        "quadratic_slack": cost * cost / 2 - Decimal(score),
    }


def compact(item: dict[str, object]) -> dict[str, object]:
    return {
        key: str(value) if isinstance(value, Decimal) else value
        for key, value in item.items()
        if key
        in {
            "candidate_score",
            "range_start",
            "range_end_observed",
            "plateau_width_observed",
            "cost",
            "cost_expression",
            "kind",
            "method",
            "support",
            "denominator",
            "maximum_coordinate",
            "excess_over_sqrt_2m",
            "excess_over_sharp_bound",
            "quadratic_slack",
        }
    }


def main() -> None:
    with localcontext() as ctx:
        ctx.prec = 80
        rows = [features(row) for row in iter_jsonl(INPUT)]

    out_csv = RESULTS / "final_frontier_features.csv"
    with _ws.output_path(out_csv).open("w", newline="", encoding="utf-8") as handle:
        fieldnames = list(rows[0]) + ["cost_gap_from_previous"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        previous_cost: Decimal | None = None
        for row in rows:
            output = dict(row)
            output["cost_gap_from_previous"] = (
                "" if previous_cost is None else row["cost"] - previous_cost
            )
            writer.writerow(output)
            previous_cost = row["cost"]

    gaps = [
        (rows[index]["cost"] - rows[index - 1]["cost"], rows[index - 1], rows[index])
        for index in range(1, len(rows))
    ]
    common_denominators = Counter(
        row["denominator"] for row in rows if row["denominator"] is not None
    )
    methods = Counter(str(row["method"]) for row in rows)
    above_two = [row for row in rows if not row["all_coordinates_at_most_2"]]
    summary = {
        "status": "descriptive_statistics_of_heuristic_frontier",
        "step_count": len(rows),
        "maximum_observed_threshold": max(row["range_end_observed"] for row in rows),
        "maximum_constructed_score": max(row["candidate_score"] for row in rows),
        "mixed_radical_step_count": sum(row["kind"] == "mixed_radical" for row in rows),
        "representatives_with_max_coordinate_over_2": len(above_two),
        "first_representatives_with_max_coordinate_over_2": [
            compact(row) for row in above_two[:20]
        ],
        "denominator_frequency": {
            str(key): value for key, value in common_denominators.most_common()
        },
        "method_frequency": dict(methods.most_common()),
        "largest_observed_plateaus": [
            compact(row)
            for row in sorted(
                rows, key=lambda row: (-row["plateau_width_observed"], row["candidate_score"])
            )[:20]
        ],
        "narrowest_adjacent_cost_gaps": [
            {
                "gap": str(gap),
                "left_score": left["candidate_score"],
                "right_score": right["candidate_score"],
                "left_cost": str(left["cost"]),
                "right_cost": str(right["cost"]),
            }
            for gap, left, right in sorted(gaps, key=lambda item: item[0])[:20]
        ],
        "largest_excess_over_sqrt_2m": [
            compact(row)
            for row in sorted(rows, key=lambda row: row["excess_over_sqrt_2m"], reverse=True)[:20]
        ],
        "smallest_excess_over_sqrt_2m": [
            compact(row) for row in sorted(rows, key=lambda row: row["excess_over_sqrt_2m"])[:20]
        ],
        "largest_excess_over_sharp_bound": [
            compact(row)
            for row in sorted(rows, key=lambda row: row["excess_over_sharp_bound"], reverse=True)[
                :20
            ]
        ],
        "smallest_positive_excess_over_sharp_bound": [
            compact(row)
            for row in sorted(
                (row for row in rows if row["excess_over_sharp_bound"] > 0),
                key=lambda row: row["excess_over_sharp_bound"],
            )[:20]
        ],
        "maximum_support": max(row["support"] for row in rows),
        "maximum_distinct_coordinate_types": max(row["distinct_coordinate_types"] for row in rows),
    }
    out_json = RESULTS / "final_frontier_feature_summary.json"
    write_json(out_json, summary, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {
                key: summary[key]
                for key in (
                    "step_count",
                    "mixed_radical_step_count",
                    "representatives_with_max_coordinate_over_2",
                    "maximum_support",
                    "maximum_distinct_coordinate_types",
                )
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
