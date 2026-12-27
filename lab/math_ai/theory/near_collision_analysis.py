"""Audit narrow adjacent costs and their Pell-type square residuals."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
import json

from ._io import iter_jsonl, write_json

FRONTIER = _ws.data_dir("frontier")
RESULTS = _ws.data_dir("results")
INPUT = FRONTIER / "merged_m10000" / "final_v2" / "final_frontier_states.jsonl"


def common_square(row: dict[str, object]) -> tuple[int, int, Fraction] | None:
    construction = row["construction"]
    if construction["kind"] != "common_denominator":
        return None
    d = int(construction["denominator"])
    total = sum(int(value) for value in construction["parts"])
    return total, d, Fraction(total * total, d)


def main() -> None:
    rows = list(iter_jsonl(INPUT))
    records = []
    with localcontext() as ctx:
        ctx.prec = 100
        for left, right in zip(rows, rows[1:]):
            left_cost = Decimal(left["cost_decimal"])
            right_cost = Decimal(right["cost_decimal"])
            left_common = common_square(left)
            right_common = common_square(right)
            record: dict[str, object] = {
                "left_score": int(left["candidate_score"]),
                "right_score": int(right["candidate_score"]),
                "cost_gap": right_cost - left_cost,
                "left_expression": left["cost_expression"],
                "right_expression": right["cost_expression"],
                "both_common": left_common is not None and right_common is not None,
            }
            if left_common is not None and right_common is not None:
                left_total, left_d, left_square = left_common
                right_total, right_d, right_square = right_common
                square_gap = right_square - left_square
                record.update(
                    {
                        "left_numerator_sum": left_total,
                        "left_denominator": left_d,
                        "right_numerator_sum": right_total,
                        "right_denominator": right_d,
                        "square_gap": square_gap,
                        "raw_pell_residual": right_total * right_total * left_d
                        - left_total * left_total * right_d,
                        "denominator_pair": tuple(sorted((left_d, right_d))),
                    }
                )
            records.append(record)

    ordered = sorted(records, key=lambda row: row["cost_gap"])
    out = RESULTS / "near_cost_collisions.csv"
    fields = [
        "left_score",
        "right_score",
        "cost_gap",
        "left_expression",
        "right_expression",
        "both_common",
        "left_numerator_sum",
        "left_denominator",
        "right_numerator_sum",
        "right_denominator",
        "square_gap",
        "raw_pell_residual",
        "denominator_pair",
    ]
    with _ws.output_path(out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in ordered:
            writer.writerow(record)

    common = [row for row in ordered if row["both_common"]]
    pair_counts = Counter(row["denominator_pair"] for row in common[:100])
    summary = {
        "status": "exact_for_common_denominator_costs; descriptive_frontier_only",
        "adjacent_pair_count": len(records),
        "narrowest_twenty": [
            {
                key: str(value) if isinstance(value, (Decimal, Fraction)) else value
                for key, value in row.items()
            }
            for row in ordered[:20]
        ],
        "denominator_pairs_among_100_narrowest_common": {
            str(key): value for key, value in pair_counts.most_common()
        },
    }
    write_json(RESULTS / "near_cost_collisions.json", summary, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {
                "adjacent_pairs": len(records),
                "narrowest_gap": str(ordered[0]["cost_gap"]),
                "narrowest_scores": [ordered[0]["left_score"], ordered[0]["right_score"]],
                "pell_residual": ordered[0].get("raw_pell_residual"),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
