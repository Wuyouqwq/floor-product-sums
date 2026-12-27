"""Predict narrow future family switches with Pell recurrences.

The input envelope is the union of

* the exact six-denominator homogeneous-tail backbone,
* the streaming envelope of the recorded integer-grid templates, and
* the two recurrent sqrt(5)/sqrt(2) mixed families.

After a chronological envelope merge, consecutive visible costs are ranked by
their gap.  If both costs are L/sqrt(D), the exact square gap and generalized
Pell residual are recorded.  Multiplication by the fundamental unit of
``x^2-(D1*D2)y^2=1`` then predicts the next lattice collision on the same
residual branch.  A recurrence prediction says nothing by itself about whether
the corresponding numerators remain visible members of the empirical family.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows

getcontext().prec = 100


@dataclass(frozen=True, slots=True)
class Event:
    cost: Decimal
    score: int
    family: str
    parameters: str
    numerator: int | None
    denominator: int | None
    source: str


def load_events(backbone: Path, parametric: Path, mixed: Path, t_max: Decimal) -> list[Event]:
    events: list[Event] = []
    for row in iter_csv_rows(backbone, required_fields=("q", "d", "score", "parameters")):
        q, d = int(row["q"]), int(row["d"])
        cost = Decimal(q) / Decimal(d).sqrt()
        if cost > t_max:
            break
        events.append(
            Event(
                cost,
                int(row["score"]),
                "homogeneous_plus_tail",
                row["parameters"],
                q,
                d,
                backbone.name,
            )
        )
    for row in iter_csv_rows(
        parametric,
        required_fields=(
            "cost",
            "score",
            "family",
            "parameters",
            "cost_numerator",
            "cost_denominator",
        ),
    ):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            events.append(
                Event(
                    cost,
                    int(row["score"]),
                    row["family"],
                    row["parameters"],
                    int(row["cost_numerator"]),
                    int(row["cost_denominator"]),
                    parametric.name,
                )
            )
    for row in iter_csv_rows(mixed, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            events.append(
                Event(
                    cost,
                    int(row["score"]),
                    row["family"],
                    row["parameters"],
                    None,
                    None,
                    mixed.name,
                )
            )
    return events


def merged_envelope(events: list[Event]) -> list[Event]:
    events.sort(key=lambda event: (event.cost, -event.score, event.family))
    frontier: list[Event] = []
    best_score = -1
    i = 0
    while i < len(events):
        j = i + 1
        while j < len(events) and abs(events[j].cost - events[i].cost) < Decimal("1e-60"):
            j += 1
        group = events[i:j]
        group_score = max(event.score for event in group)
        if group_score > best_score:
            winners = [event for event in group if event.score == group_score]
            # Prefer a common-denominator representative because it supports an
            # exact Pell audit; retain aliases in the family field.
            representative = min(
                winners,
                key=lambda event: (
                    event.numerator is None,
                    event.denominator or 0,
                    event.family,
                ),
            )
            aliases = "|".join(sorted({event.family for event in winners}))
            frontier.append(
                Event(
                    representative.cost,
                    representative.score,
                    aliases,
                    representative.parameters,
                    representative.numerator,
                    representative.denominator,
                    representative.source,
                )
            )
            best_score = group_score
        i = j
    return frontier


def fundamental_pell(non_square: int) -> tuple[int, int] | None:
    """Smallest positive (u,v) with u^2-non_square*v^2=1."""

    a0 = math.isqrt(non_square)
    if a0 * a0 == non_square:
        return None
    m, d, a = 0, 1, a0
    numerator_prev, numerator = 1, a
    denominator_prev, denominator = 0, 1
    while numerator * numerator - non_square * denominator * denominator != 1:
        m = d * a - m
        d = (non_square - m * m) // d
        a = (a0 + m) // d
        numerator_prev, numerator = numerator, a * numerator + numerator_prev
        denominator_prev, denominator = denominator, a * denominator + denominator_prev
    return numerator, denominator


def cost_expression(event: Event) -> str:
    if event.numerator is not None and event.denominator is not None:
        return f"{event.numerator}/sqrt({event.denominator})"
    return event.parameters


FIELDS = (
    "rank_by_gap",
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "left_score",
    "right_score",
    "left_cost",
    "right_cost",
    "cost_gap",
    "left_family",
    "right_family",
    "left_parameters",
    "right_parameters",
    "left_numerator",
    "left_denominator",
    "right_numerator",
    "right_denominator",
    "square_gap",
    "raw_pell_residual",
    "denominator_pair",
    "pell_u",
    "pell_v",
    "next_left_numerator",
    "next_right_numerator",
    "next_left_cost",
    "next_right_cost",
    "next_cost_gap",
    "next_score_scale_estimate",
    "recurrence_status",
    "evidence_scope",
)


def collision_rows(frontier: list[Event], score_min: int) -> list[dict[str, object]]:
    unsorted: list[dict[str, object]] = []
    for left, right in zip(frontier, frontier[1:]):
        if right.score <= score_min:
            continue
        gap = right.cost - left.cost
        square_gap = ""
        residual: int | str = ""
        pair = ""
        pell_u: int | str = ""
        pell_v: int | str = ""
        next_left: int | str = ""
        next_right: int | str = ""
        next_left_cost: Decimal | str = ""
        next_right_cost: Decimal | str = ""
        next_gap: Decimal | str = ""
        scale: int | str = ""
        recurrence_status = "not_common_denominator_pair"
        if (
            left.numerator is not None
            and left.denominator is not None
            and right.numerator is not None
            and right.denominator is not None
        ):
            left_square = Fraction(left.numerator**2, left.denominator)
            right_square = Fraction(right.numerator**2, right.denominator)
            diff = abs(right_square - left_square)
            square_gap = f"{diff.numerator}/{diff.denominator}"
            residual = right.denominator * left.numerator**2 - left.denominator * right.numerator**2
            pair = f"({left.denominator},{right.denominator})"
            fundamental = fundamental_pell(left.denominator * right.denominator)
            if fundamental is None:
                recurrence_status = "commensurate_square_class"
            else:
                pell_u, pell_v = fundamental
                next_left = pell_u * left.numerator + left.denominator * pell_v * right.numerator
                next_right = right.denominator * pell_v * left.numerator + pell_u * right.numerator
                next_left_cost = Decimal(next_left) / Decimal(left.denominator).sqrt()
                next_right_cost = Decimal(next_right) / Decimal(right.denominator).sqrt()
                next_gap = abs(next_right_cost - next_left_cost)
                scale = int((min(next_left_cost, next_right_cost) ** 2 / 2).to_integral_value())
                recurrence_status = "pell_lattice_prediction_family_visibility_unchecked"
        unsorted.append(
            {
                "rank_by_gap": 0,
                "score": right.score,
                "cost": str(right.cost),
                "family": "near_cost_collision",
                "parameters": f"{left.family} -> {right.family}",
                "status": "heuristic_prediction",
                "left_score": left.score,
                "right_score": right.score,
                "left_cost": str(left.cost),
                "right_cost": str(right.cost),
                "cost_gap": str(gap),
                "left_family": left.family,
                "right_family": right.family,
                "left_parameters": left.parameters,
                "right_parameters": right.parameters,
                "left_numerator": left.numerator if left.numerator is not None else "",
                "left_denominator": left.denominator if left.denominator is not None else "",
                "right_numerator": right.numerator if right.numerator is not None else "",
                "right_denominator": right.denominator if right.denominator is not None else "",
                "square_gap": square_gap,
                "raw_pell_residual": residual,
                "denominator_pair": pair,
                "pell_u": pell_u,
                "pell_v": pell_v,
                "next_left_numerator": next_left,
                "next_right_numerator": next_right,
                "next_left_cost": str(next_left_cost),
                "next_right_cost": str(next_right_cost),
                "next_cost_gap": str(next_gap),
                "next_score_scale_estimate": scale,
                "recurrence_status": recurrence_status,
                "evidence_scope": (
                    "merged recorded backbone/parametric/mixed envelope; Pell step exact on "
                    "cost lattices, future family membership unchecked"
                ),
            }
        )
    unsorted.sort(key=lambda row: Decimal(str(row["cost_gap"])))
    for rank, row in enumerate(unsorted, 1):
        row["rank_by_gap"] = rank
    return unsorted


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=Decimal, default=Decimal(1000))
    parser.add_argument("--score-min", type=int, default=10000)
    parser.add_argument(
        "--backbone",
        type=Path,
        default=Path("research/patterns/backbone_stream_t100k_events.csv"),
    )
    parser.add_argument(
        "--parametric",
        type=Path,
        default=Path("research/patterns/defect_tail_t3000.csv"),
    )
    parser.add_argument(
        "--mixed",
        type=Path,
        default=Path("research/patterns/mixed_family_t3000.csv"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/pell_collisions_t1000.csv"),
    )
    args = parser.parse_args()
    if args.t_max > Decimal(3000):
        raise SystemExit(
            "the cached parametric and mixed event tables cover only through cost 3000"
        )
    events = load_events(args.backbone, args.parametric, args.mixed, args.t_max)
    frontier = merged_envelope(events)
    rows = collision_rows(frontier, args.score_min)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "input_event_count": len(events),
        "merged_frontier_event_count": len(frontier),
        "collision_count_above_score_min": len(rows),
        "score_min": args.score_min,
        "t_max": str(args.t_max),
        "top_20": rows[:20],
        "warning": (
            "Pell recurrences predict exact future cost-lattice collisions; they do not prove "
            "that either recurrence point remains on the construction envelope."
        ),
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
