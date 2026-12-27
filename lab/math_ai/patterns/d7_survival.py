"""Check whether early d=7 backbone events survive recorded richer families.

The denominator reduction in :mod:`backbone_stream` proves only a statement
inside the homogeneous-plus-one-tail backbone.  This script makes the needed
second comparison against every empirical template in ``parametric_families``
and the two recurrent sqrt(5)/sqrt(2) mixed families.  A surviving row is still
heuristic relative to families not present in those lists.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path

from math_ai.patterns.mixed_radical_scan import make_candidate, sqrt_decimal
from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.parametric_families import (
    TEMPLATES,
    template_cost_numerator,
    template_score,
    template_values,
)
from math_ai.patterns.io import iter_csv_rows

getcontext().prec = 100
BACKBONE_D = (1, 2, 3, 5, 6, 7)


def floor_q_sqrt_ratio(q: int, numerator: int, denominator: int = 7) -> int:
    """floor(q*sqrt(numerator/denominator)) by integer comparisons."""

    value = math.isqrt(q * q * numerator // denominator)
    while (value + 1) ** 2 * denominator <= q * q * numerator:
        value += 1
    while value * value * denominator > q * q * numerator:
        value -= 1
    return value


def parametric_best(q7: int) -> tuple[int, str, str, str]:
    best = (-1, "", "", "")
    for template in TEMPLATES:
        numerator_budget = floor_q_sqrt_ratio(q7, template.denominator)
        tail_sum = sum(template.tail)
        r_max = (numerator_budget - tail_sum) // template.high
        for r in range(max(-1, r_max) + 1):
            if template.middle is None:
                s_values = (0,)
            else:
                s_values = (
                    max(
                        0,
                        (numerator_budget - tail_sum - r * template.high) // template.middle,
                    ),
                )
            for s in s_values:
                values = template_values(template, r, s)
                if sum(count for _, count in values) < 2:
                    continue
                score = template_score(template, r, s)
                numerator = template_cost_numerator(template, r, s)
                candidate = (
                    score,
                    template.name,
                    f"r={r},s={s}",
                    f"{numerator}/sqrt({template.denominator})",
                )
                if candidate[0] > best[0]:
                    best = candidate
    return best


def mixed_best(q7: int) -> tuple[int, str, str, str]:
    budget = Decimal(q7) / sqrt_decimal(7)
    best = (-1, "", "", "")
    for tail in (0, 2):
        tail_cost = Decimal(tail) / sqrt_decimal(5)
        r_max = int((budget - tail_cost - sqrt_decimal(2)) / sqrt_decimal(5))
        for r in range(1, max(0, r_max) + 1):
            s = int((budget - tail_cost - Decimal(r) * sqrt_decimal(5)) / sqrt_decimal(2))
            if s < 1:
                continue
            candidate = make_candidate(5, 2, r, s, tail)
            if candidate.cost > budget + Decimal("1e-70"):
                continue
            row = (
                candidate.score,
                "sqrt5_sqrt2_tail" if tail else "sqrt5_sqrt2",
                f"r={r},s={s},tail={int(bool(tail))}",
                candidate.expression,
            )
            if row[0] > best[0]:
                best = row
    return best


FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "d",
    "q",
    "universal_lower_bound",
    "gap_over_universal_lower_bound",
    "second_backbone_score",
    "second_backbone_d",
    "parametric_score",
    "parametric_family",
    "parametric_parameters",
    "parametric_cost",
    "mixed_score",
    "mixed_family",
    "mixed_parameters",
    "mixed_cost",
    "best_recorded_competitor_score",
    "margin_over_recorded_competitors",
    "evidence_scope",
)


def scan(events_path: Path, t_max: Decimal, limit: int) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for event in iter_csv_rows(
        events_path,
        required_fields=(
            "d",
            "q",
            "score",
            "universal_lower_bound",
            "gap_over_universal_lower_bound",
        ),
    ):
        if int(event["d"]) != 7:
            continue
        q7 = int(event["q"])
        cost = Decimal(q7) / sqrt_decimal(7)
        if cost > t_max:
            break
        score = int(event["score"])
        other = []
        for d in BACKBONE_D:
            if d == 7:
                continue
            qd = floor_q_sqrt_ratio(q7, d)
            other.append((homogeneous_tail_score(d, qd), d, qd))
        second_score, second_d, _ = max(other)
        p_score, p_family, p_parameters, p_cost = parametric_best(q7)
        m_score, m_family, m_parameters, m_cost = mixed_best(q7)
        competitor = max(second_score, p_score, m_score)
        margin = score - competitor
        status = (
            "survives_recorded_family_envelope"
            if margin > 0
            else "dominated_in_recorded_family_envelope"
        )
        rows.append(
            {
                "score": score,
                "cost": str(cost),
                "family": "homogeneous_plus_tail",
                "parameters": f"d=7,q={q7}",
                "status": status,
                "d": 7,
                "q": q7,
                "universal_lower_bound": event["universal_lower_bound"],
                "gap_over_universal_lower_bound": event["gap_over_universal_lower_bound"],
                "second_backbone_score": second_score,
                "second_backbone_d": second_d,
                "parametric_score": p_score,
                "parametric_family": p_family,
                "parametric_parameters": p_parameters,
                "parametric_cost": p_cost,
                "mixed_score": m_score,
                "mixed_family": m_family,
                "mixed_parameters": m_parameters,
                "mixed_cost": m_cost,
                "best_recorded_competitor_score": competitor,
                "margin_over_recorded_competitors": margin,
                "evidence_scope": (
                    "exact six-denominator backbone + recorded parametric templates + "
                    "two recurrent sqrt5/sqrt2 families; global status heuristic"
                ),
            }
        )
        if len(rows) >= limit:
            break
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--events",
        type=Path,
        default=Path("research/patterns/backbone_stream_t100k_events.csv"),
    )
    parser.add_argument("--t-max", type=Decimal, default=Decimal(1000))
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--out", type=Path, default=Path("research/patterns/d7_survival_t1000.csv"))
    args = parser.parse_args()
    rows = scan(args.events, args.t_max, args.limit)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "event_count": len(rows),
        "survivor_count": sum(row["status"] == "survives_recorded_family_envelope" for row in rows),
        "dominated_count": sum(
            row["status"] == "dominated_in_recorded_family_envelope" for row in rows
        ),
        "first_event": rows[0] if rows else None,
        "warning": "survival is relative to the explicitly recorded families, not global proof",
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
