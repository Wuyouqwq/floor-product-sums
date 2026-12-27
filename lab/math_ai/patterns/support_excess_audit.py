"""Classify excess over the fixed-support lower bound on a candidate frontier.

For cost ``T`` and target ``M``, every construction with ``n`` positive
coordinates satisfies

    n >= ceil(T^2 / (T^2 - 2M)).

This audit joins that numerical bound to the actual construction shape.  It
does not assume that the recorded candidate cost is the true value of g(M),
so all conclusions remain conditional on the finite candidate frontier.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows, iter_jsonl_rows
from math_ai.patterns.shapes import summarize_integer_multiplicities

FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "range_start",
    "range_end_observed",
    "support",
    "support_lower_bound",
    "support_excess",
    "support_excess_ratio",
    "kind",
    "method",
    "denominator",
    "distinct_types",
    "modal_multiplicity",
    "defect_count",
    "signature",
    "anomaly_class",
)


def common_shape(construction: dict[str, object]) -> tuple[int, int, int, int, str]:
    counts = Counter(int(part) for part in construction["parts"])
    shape = summarize_integer_multiplicities(counts)
    return (
        shape.support,
        shape.distinct_types,
        shape.main_multiplicity,
        shape.defect_count,
        shape.signature,
    )


def coordinate_name(coordinate: dict[str, object]) -> str:
    kind = str(coordinate["kind"])
    if kind == "sqrt":
        return f"sqrt({coordinate['radicand']})"
    if kind == "rational_over_sqrt":
        return f"{coordinate['numerator']}/sqrt({coordinate['radicand']})"
    return json.dumps(coordinate, sort_keys=True, separators=(",", ":"))


def mixed_shape(construction: dict[str, object]) -> tuple[int, int, int, int, str]:
    counts: list[tuple[str, int]] = []
    for item in construction["types"]:
        counts.append((coordinate_name(item["coordinate"]), int(item["multiplicity"])))
    support = sum(count for _, count in counts)
    modal = max(count for _, count in counts)
    signature = ";".join(f"{name}^{count}" for name, count in counts)
    return support, len(counts), modal, support - modal, signature


def classify(kind: str, method: str, excess: int) -> str:
    if excess == 0:
        return "support_bound_tight"
    if kind.startswith("mixed"):
        return "mixed_square_class_excess"
    if method == "regression_seed":
        return "small_exception_seed_excess"
    if method in {"exact_alphabet", "bounded_defect_cap_10"}:
        return "bounded_tail_ray_excess"
    return "other_common_denominator_excess"


def load_rows(states_path: Path, bound_path: Path) -> list[dict[str, object]]:
    bounds: dict[int, dict[str, str]] = {}
    for row in iter_csv_rows(
        bound_path, required_fields=("M", "support_lower_bound", "support_excess")
    ):
        bounds[int(row["M"])] = row

    rows: list[dict[str, object]] = []
    for state in iter_jsonl_rows(states_path):
        score = int(state["candidate_score"])
        bound = bounds[score]
        construction = state["construction"]
        if construction["kind"] == "common_denominator":
            support, types, modal, defect, signature = common_shape(construction)
            denominator: object = int(construction["denominator"])
        elif construction["kind"] == "mixed_radical_types":
            support, types, modal, defect, signature = mixed_shape(construction)
            denominator = ""
        else:
            raise ValueError(f"unknown construction kind {construction['kind']!r}")
        lower = int(bound["support_lower_bound"])
        excess = support - lower
        if excess != int(bound["support_excess"]):
            raise AssertionError(f"support join mismatch at M={score}")
        kind, method = str(state["kind"]), str(state["method"])
        rows.append(
            {
                "score": score,
                "cost": state["cost_decimal"],
                "family": method,
                "parameters": signature,
                "status": "verified_candidate_frontier_not_global_optimality_proof",
                "range_start": int(state["range_start"]),
                "range_end_observed": int(state["range_end_observed"]),
                "support": support,
                "support_lower_bound": lower,
                "support_excess": excess,
                "support_excess_ratio": f"{excess / support:.12f}",
                "kind": kind,
                "method": method,
                "denominator": denominator,
                "distinct_types": types,
                "modal_multiplicity": modal,
                "defect_count": defect,
                "signature": signature,
                "anomaly_class": classify(kind, method, excess),
            }
        )
    return rows


def grouped_summary(rows: list[dict[str, object]], key: str) -> dict[str, object]:
    groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        groups[str(row[key])].append(row)
    result: dict[str, object] = {}
    for value, group in sorted(groups.items()):
        excesses = [int(row["support_excess"]) for row in group]
        result[value] = {
            "count": len(group),
            "positive_excess_count": sum(excess > 0 for excess in excesses),
            "max_excess": max(excesses),
            "mean_excess": sum(excesses) / len(excesses),
        }
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--states",
        type=Path,
        default=Path("research/frontier/merged_m100000/final_v3/final_frontier_states.jsonl"),
    )
    parser.add_argument(
        "--bounds",
        type=Path,
        default=Path("research/results/support_lower_bound_m100000_v3.csv"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/support_excess_v3_audit.csv"),
    )
    args = parser.parse_args()
    rows = load_rows(args.states, args.bounds)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    positive = [row for row in rows if int(row["support_excess"]) > 0]
    mixed = [row for row in rows if str(row["kind"]).startswith("mixed")]
    common_bounded_tail = [row for row in rows if row["anomaly_class"] == "bounded_tail_ray_excess"]
    summary = {
        "platform_count": len(rows),
        "tight_count": len(rows) - len(positive),
        "tight_fraction": (len(rows) - len(positive)) / len(rows),
        "positive_excess_count": len(positive),
        "max_excess": max(int(row["support_excess"]) for row in rows),
        "excess_distribution": dict(
            sorted(Counter(int(row["support_excess"]) for row in rows).items())
        ),
        "by_kind": grouped_summary(rows, "kind"),
        "by_method": grouped_summary(rows, "method"),
        "by_anomaly_class": grouped_summary(rows, "anomaly_class"),
        "all_mixed_have_positive_excess": all(int(row["support_excess"]) > 0 for row in mixed),
        "mixed_count": len(mixed),
        "bounded_tail_positive_count": len(common_bounded_tail),
        "first_positive_scores": [int(row["score"]) for row in positive[:20]],
        "largest_excess_examples": sorted(
            (
                {
                    "score": int(row["score"]),
                    "support_excess": int(row["support_excess"]),
                    "support": int(row["support"]),
                    "support_lower_bound": int(row["support_lower_bound"]),
                    "kind": row["kind"],
                    "method": row["method"],
                    "signature": row["signature"],
                }
                for row in rows
            ),
            key=lambda row: int(row["support_excess"]),
            reverse=True,
        )[:20],
        "warning": (
            "Positive support excess is a useful anomaly flag, but it is neither "
            "necessary for all nonhomogeneous constructions nor a proof of optimality."
        ),
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
