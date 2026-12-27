"""Count visible platforms and decompose their recorded sources.

There are three deliberately separate samples:

* ``six_d_backbone`` is exact inside the proved homogeneous-plus-one-tail
  denominator set {1,2,3,5,6,7};
* ``recorded_family_envelope`` merges that backbone with the finite empirical
  parametric and sqrt(5)/sqrt(2) family libraries;
* ``final_v2``/``final_v3`` are the finite search frontiers produced by the
  independent frontier pipeline.

The second and third samples are evidence, not a proof that the true frontier
contains no additional platforms.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Iterable

from math_ai.patterns.io import iter_csv_rows, iter_jsonl_rows

getcontext().prec = 100
TIE_TOLERANCE = Decimal("1e-60")
BACKBONE_D = (1, 2, 3, 5, 6, 7)


@dataclass(frozen=True, slots=True)
class Candidate:
    cost: Decimal
    score: int
    category: str
    family: str
    parameters: str


@dataclass(frozen=True, slots=True)
class Platform:
    range_start: int
    score: int
    cost: Decimal
    categories: tuple[str, ...]
    families: tuple[str, ...]
    parameters: tuple[str, ...]


def load_backbone(path: Path, t_max: Decimal | None = None) -> list[Candidate]:
    rows: list[Candidate] = []
    for row in iter_csv_rows(path, required_fields=("d", "q", "score", "family", "parameters")):
        d, q = int(row["d"]), int(row["q"])
        cost = Decimal(q) / Decimal(d).sqrt()
        if t_max is not None and cost > t_max:
            break
        rows.append(
            Candidate(
                cost,
                int(row["score"]),
                "backbone",
                row["family"],
                row["parameters"],
            )
        )
    return rows


def load_csv_candidates(path: Path, category: str, t_max: Decimal | None = None) -> list[Candidate]:
    rows: list[Candidate] = []
    for row in iter_csv_rows(path, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if t_max is not None and cost > t_max:
            continue
        rows.append(
            Candidate(
                cost,
                int(row["score"]),
                category,
                row["family"],
                row["parameters"],
            )
        )
    return rows


def record_envelope(candidates: Iterable[Candidate]) -> list[Platform]:
    ordered = sorted(candidates, key=lambda row: (row.cost, -row.score, row.family))
    platforms: list[Platform] = []
    best_score = 0
    index = 0
    while index < len(ordered):
        anchor = ordered[index].cost
        tied: list[Candidate] = []
        while index < len(ordered) and ordered[index].cost - anchor <= TIE_TOLERANCE:
            tied.append(ordered[index])
            index += 1
        group_score = max(row.score for row in tied)
        if group_score <= best_score:
            continue
        winners = [row for row in tied if row.score == group_score]
        platforms.append(
            Platform(
                best_score + 1,
                group_score,
                min(row.cost for row in winners),
                tuple(sorted({row.category for row in winners})),
                tuple(sorted({row.family for row in winners})),
                tuple(sorted({row.parameters for row in winners})),
            )
        )
        best_score = group_score
    return platforms


def load_frontier_states(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for row in iter_jsonl_rows(path):
        kind = str(row.get("kind", ""))
        method = str(row.get("method", ""))
        if kind.startswith("mixed"):
            category = "mixed"
        elif method == "homogeneous":
            category = "homogeneous_common"
        else:
            category = "nonhomogeneous_common"
        rows.append(
            {
                "range_start": int(row["range_start"]),
                "score": int(row["candidate_score"]),
                "category": category,
                "kind": kind,
                "method": method,
            }
        )
    return rows


def count_platforms(
    starts: list[int], categories: list[str], target_m: int
) -> tuple[int, Counter[str]]:
    count = bisect_right(starts, target_m)
    return count, Counter(categories[:count])


def backbone_limit_rates() -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    for d in BACKBONE_D:
        probability = 1.0
        for e in BACKBONE_D:
            if e >= d:
                break
            threshold = (math.sqrt(d * e) - e) / 2.0
            probability *= 1.0 - threshold
        rate = math.sqrt(d) * probability
        rows.append(
            {
                "d": float(d),
                "visibility_probability": probability,
                "events_per_cost": rate,
                "platforms_per_sqrt_m": math.sqrt(2.0) * rate,
            }
        )
    return rows


CHECKPOINTS = (100, 1_000, 10_000, 100_000, 1_000_000, 100_000_000, 1_000_000_000)
OUT_FIELDS = (
    "sample",
    "M",
    "platform_count",
    "platform_count_over_sqrt_M",
    "backbone_count",
    "parametric_count",
    "mixed_count",
    "tie_count",
    "homogeneous_common_count",
    "nonhomogeneous_common_count",
    "status",
    "evidence_scope",
)


def checkpoint_rows(
    sample: str,
    starts: list[int],
    categories: list[str],
    checkpoints: Iterable[int],
    status: str,
    scope: str,
    coverage_max: int | None = None,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    if coverage_max is None:
        coverage_max = starts[-1]
    for target_m in checkpoints:
        if target_m > coverage_max:
            continue
        count, by_category = count_platforms(starts, categories, target_m)
        rows.append(
            {
                "sample": sample,
                "M": target_m,
                "platform_count": count,
                "platform_count_over_sqrt_M": f"{count / math.sqrt(target_m):.12f}",
                "backbone_count": by_category["backbone"],
                "parametric_count": by_category["parametric"],
                "mixed_count": by_category["mixed"],
                "tie_count": sum(
                    count for category, count in by_category.items() if "+" in category
                ),
                "homogeneous_common_count": by_category["homogeneous_common"],
                "nonhomogeneous_common_count": by_category["nonhomogeneous_common"],
                "status": status,
                "evidence_scope": scope,
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    base = Path("research/patterns")
    parser.add_argument("--backbone", type=Path, default=base / "backbone_stream_t100k_events.csv")
    parser.add_argument("--parametric", type=Path, default=base / "defect_tail_t3000.csv")
    parser.add_argument("--mixed", type=Path, default=base / "mixed_family_t3000.csv")
    parser.add_argument(
        "--final-v2",
        type=Path,
        default=Path("research/frontier/merged_m10000/final_v2/final_frontier_states.jsonl"),
    )
    parser.add_argument(
        "--final-v3",
        type=Path,
        default=Path("research/frontier/merged_m100000/final_v3/final_frontier_states.jsonl"),
    )
    parser.add_argument("--out", type=Path, default=base / "platform_count_scaling.csv")
    args = parser.parse_args()

    backbone = load_backbone(args.backbone)
    backbone_platforms = record_envelope(backbone)
    # Use the widest cached inputs but keep this historical comparison capped
    # at 2000 so each sample retains its documented range.
    family_t_max = Decimal(2000)
    family_candidates = load_backbone(args.backbone, family_t_max)
    family_candidates.extend(load_csv_candidates(args.parametric, "parametric", family_t_max))
    family_candidates.extend(load_csv_candidates(args.mixed, "mixed", family_t_max))
    family_platforms = record_envelope(family_candidates)

    rows: list[dict[str, object]] = []
    rows.extend(
        checkpoint_rows(
            "six_d_backbone",
            [row.range_start for row in backbone_platforms],
            ["backbone"] * len(backbone_platforms),
            CHECKPOINTS,
            "exact_within_generalized_backbone",
            "all six-d backbone events through cost 100000",
            backbone_platforms[-1].score,
        )
    )
    rows.extend(
        checkpoint_rows(
            "recorded_family_envelope",
            [row.range_start for row in family_platforms],
            ["+".join(row.categories) for row in family_platforms],
            (100, 1_000, 10_000, 100_000, 1_000_000),
            "finite_family_library_evidence",
            "six-d backbone + recorded parametric templates + recurrent sqrt5/sqrt2 families through cost 2000",
            family_platforms[-1].score,
        )
    )
    for label, path, checkpoints in (
        ("final_v2", args.final_v2, (100, 1_000, 10_000)),
        ("final_v3", args.final_v3, (100, 1_000, 10_000, 100_000)),
    ):
        states = load_frontier_states(path)
        rows.extend(
            checkpoint_rows(
                label,
                [int(row["range_start"]) for row in states],
                [str(row["category"]) for row in states],
                checkpoints,
                "verified_candidate_frontier_not_global_optimality_proof",
                str(path),
                max(int(row["score"]) for row in states),
            )
        )

    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    event_out = args.out.with_name("platform_count_family_events.csv")
    with _ws.output_path(event_out).open("w", newline="", encoding="utf-8") as handle:
        fields = ("score", "cost", "family", "parameters", "status", "range_start", "categories")
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in family_platforms:
            writer.writerow(
                {
                    "score": row.score,
                    "cost": str(row.cost),
                    "family": "+".join(row.families),
                    "parameters": "|".join(row.parameters),
                    "status": "visible_in_recorded_family_envelope",
                    "range_start": row.range_start,
                    "categories": "+".join(row.categories),
                }
            )

    rates = backbone_limit_rates()
    total_rate = sum(row["events_per_cost"] for row in rates)
    summary = {
        "backbone_limit_by_d": rates,
        "backbone_events_per_cost_limit": total_rate,
        "backbone_platforms_per_sqrt_m_limit": math.sqrt(2.0) * total_rate,
        "finite_t_1m_event_count": 3_231_456,
        "finite_t_1m_events_per_cost": 3.231456,
        "finite_t_1m_platforms_per_sqrt_m_proxy": math.sqrt(2.0) * 3.231456,
        "recorded_family_platform_count_through_cost_2000": len(family_platforms),
        "warnings": [
            "Only the six-d asymptotic constant is derived from an exact family reduction.",
            "Recorded-family and final-v2/v3 counts are lower bounds on the number of true platforms if undiscovered constructions exist.",
        ],
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
