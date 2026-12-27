"""Scan the recurrent A_6(s)=(sqrt(5)^6,sqrt(2)^s) branch.

For this branch

    score = s^2 + 17s + 75,
    cost  = 6sqrt(5) + s sqrt(2),

and the d=2 homogeneous-tail score is always exactly three lower.  The first
stage scans the exact six-denominator backbone using Beatty floors.  Floating
point is used only as a fast candidate filter; every reported hit is validated
again with 100-digit Decimal arithmetic.

For a configurable initial range, every hit is also compared against all ten
recorded parametric templates and both recurrent sqrt(5)/sqrt(2) mixed families.
That richer-envelope status remains heuristic relative to unrecorded families.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from decimal import Decimal, ROUND_FLOOR, getcontext
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.mixed_radical_scan import sqrt_decimal
from math_ai.patterns.parametric_families import TEMPLATES, pair_score

getcontext().prec = 100
DS = (1, 2, 3, 5, 6, 7)
OTHER_DS = (1, 3, 5, 6, 7)
SQRT2 = sqrt_decimal(2)
SQRT5 = sqrt_decimal(5)


def branch_score(s: int) -> int:
    return s * s + 17 * s + 75


def branch_cost(s: int) -> Decimal:
    return Decimal(6) * SQRT5 + Decimal(s) * SQRT2


def floor_decimal(value: Decimal) -> int:
    return int(value.to_integral_value(rounding=ROUND_FLOOR))


def backbone_values_exact(s: int) -> dict[int, tuple[int, int, Decimal]]:
    cost = branch_cost(s)
    values: dict[int, tuple[int, int, Decimal]] = {}
    for d in DS:
        scaled = cost * sqrt_decimal(d)
        q = floor_decimal(scaled)
        values[d] = (
            homogeneous_tail_score(d, q),
            q,
            scaled - Decimal(q),
        )
    return values


def scan_backbone(s_max: int) -> list[dict[str, object]]:
    alpha_beta = {d: (math.sqrt(2.0 * d), 6.0 * math.sqrt(5.0 * d)) for d in OTHER_DS}
    possible: list[int] = []
    ambiguous: set[int] = set()
    for s in range(1, s_max + 1):
        score = branch_score(s)
        best = score - 3  # exact d=2 value
        visible = True
        for d, (alpha, beta) in alpha_beta.items():
            scaled = s * alpha + beta
            q = math.floor(scaled)
            phase = scaled - q
            if phase < 1e-8 or phase > 1.0 - 1e-8:
                ambiguous.add(s)
            value = homogeneous_tail_score(d, q)
            if value >= score:
                visible = False
                break
            best = max(best, value)
        if visible or s in ambiguous:
            possible.append(s)

    rows: list[dict[str, object]] = []
    for s in sorted(set(possible)):
        score = branch_score(s)
        values = backbone_values_exact(s)
        backbone_score, winner_d = max((value[0], d) for d, value in values.items())
        if score <= backbone_score:
            continue
        row: dict[str, object] = {
            "score": score,
            "cost": str(branch_cost(s)),
            "family": "sqrt5_sqrt2_r6",
            "parameters": f"r=6,s={s},tail=0",
            "status": "exact_support_vs_six_d_backbone",
            "s": s,
            "backbone_score": backbone_score,
            "backbone_winner_d": winner_d,
            "margin_over_backbone": score - backbone_score,
            "d2_score": score - 3,
            "d2_is_backbone_winner": int(backbone_score == score - 3),
        }
        for d in DS:
            value, q, phase = values[d]
            row[f"q{d}"] = q
            row[f"score_d{d}"] = value
            row[f"slack_from_d2_d{d}"] = score - 3 - value
            row[f"phase_d{d}"] = str(phase)
        rows.append(row)
    return rows


def parametric_best(cost: Decimal) -> tuple[int, str, str, str]:
    best = (-1, "", "", "")
    for template in TEMPLATES:
        numerator_budget = floor_decimal(cost * sqrt_decimal(template.denominator))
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
            for middle_count in s_values:
                counts: dict[int, int] = {}
                if r:
                    counts[template.high] = r
                if template.middle is not None and middle_count:
                    counts[template.middle] = counts.get(template.middle, 0) + middle_count
                for value in template.tail:
                    counts[value] = counts.get(value, 0) + 1
                values = tuple(sorted(counts.items(), reverse=True))
                if sum(count for _, count in values) < 2:
                    continue
                score = pair_score(values, template.denominator)
                numerator = sum(value * count for value, count in values)
                candidate = (
                    score,
                    template.name,
                    f"r={r},s={middle_count}",
                    f"{numerator}/sqrt({template.denominator})",
                )
                if candidate[0] > best[0]:
                    best = candidate
    return best


def mixed_score(r: int, s: int, tail: bool) -> int:
    score = s * s + (3 * r - 1) * s + 5 * r * (r - 1) // 2
    if tail:
        score += 2 * r + s
    return score


def exact_mixed_cost(r: int, s: int, tail: bool) -> Decimal:
    return Decimal(r) * SQRT5 + Decimal(s) * SQRT2 + (Decimal(2) / SQRT5 if tail else Decimal(0))


def s_at_budget(cost: Decimal, cost_float: float, r: int, tail: bool) -> int:
    tail_float = 2.0 / math.sqrt(5.0) if tail else 0.0
    raw = (cost_float - r * math.sqrt(5.0) - tail_float) / math.sqrt(2.0)
    estimate = math.floor(raw)
    if abs(raw - round(raw)) < 1e-8:
        remaining = cost - Decimal(r) * SQRT5 - (Decimal(2) / SQRT5 if tail else Decimal(0))
        estimate = floor_decimal(remaining / SQRT2)
    while estimate >= 1 and exact_mixed_cost(r, estimate, tail) > cost:
        estimate -= 1
    while exact_mixed_cost(r, estimate + 1, tail) <= cost:
        estimate += 1
    return estimate


def mixed_other_best(target_s: int, cost: Decimal) -> tuple[int, str, str, str]:
    best = (-1, "", "", "")
    cost_float = float(cost)
    for tail in (False, True):
        tail_cost = 2.0 / math.sqrt(5.0) if tail else 0.0
        r_max = math.floor((cost_float - math.sqrt(2.0) - tail_cost) / math.sqrt(5.0))
        for r in range(1, max(0, r_max) + 1):
            s = s_at_budget(cost, cost_float, r, tail)
            if not tail and r == 6 and s == target_s:
                s -= 1
            if s < 1:
                continue
            score = mixed_score(r, s, tail)
            candidate = (
                score,
                "sqrt5_sqrt2_tail" if tail else "sqrt5_sqrt2",
                f"r={r},s={s},tail={int(tail)}",
                str(exact_mixed_cost(r, s, tail)),
            )
            if candidate[0] > best[0]:
                best = candidate
    return best


def crosscheck(row: dict[str, object]) -> None:
    s = int(row["s"])
    cost = Decimal(str(row["cost"]))
    p_score, p_family, p_parameters, p_cost = parametric_best(cost)
    m_score, m_family, m_parameters, m_cost = mixed_other_best(s, cost)
    b_score = int(row["backbone_score"])
    competitors = [
        (b_score, "six_d_backbone", f"d={row['backbone_winner_d']}", ""),
        (p_score, p_family, p_parameters, p_cost),
        (m_score, m_family, m_parameters, m_cost),
    ]
    best_score, best_family, best_parameters, best_cost = max(competitors)
    margin = int(row["score"]) - best_score
    row.update(
        {
            "parametric_score": p_score,
            "parametric_family": p_family,
            "parametric_parameters": p_parameters,
            "parametric_cost": p_cost,
            "mixed_other_score": m_score,
            "mixed_other_family": m_family,
            "mixed_other_parameters": m_parameters,
            "mixed_other_cost": m_cost,
            "recorded_competitor_score": best_score,
            "recorded_competitor_family": best_family,
            "recorded_competitor_parameters": best_parameters,
            "recorded_competitor_cost": best_cost,
            "margin_over_recorded_envelope": margin,
            "status": (
                "survives_recorded_family_envelope"
                if margin > 0
                else "dominated_in_recorded_family_envelope"
            ),
        }
    )


BASE_FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "s",
    "backbone_score",
    "backbone_winner_d",
    "margin_over_backbone",
    "d2_score",
    "d2_is_backbone_winner",
)
PER_D_FIELDS = tuple(
    field for d in DS for field in (f"q{d}", f"score_d{d}", f"slack_from_d2_d{d}", f"phase_d{d}")
)
CROSSCHECK_FIELDS = (
    "parametric_score",
    "parametric_family",
    "parametric_parameters",
    "parametric_cost",
    "mixed_other_score",
    "mixed_other_family",
    "mixed_other_parameters",
    "mixed_other_cost",
    "recorded_competitor_score",
    "recorded_competitor_family",
    "recorded_competitor_parameters",
    "recorded_competitor_cost",
    "margin_over_recorded_envelope",
)
FIELDS = BASE_FIELDS + PER_D_FIELDS + CROSSCHECK_FIELDS


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--s-max", type=int, default=1_000_000)
    parser.add_argument("--crosscheck-max-s", type=int, default=100_000)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/mixed_r6_s1m.csv"),
    )
    args = parser.parse_args()
    rows = scan_backbone(args.s_max)
    for row in rows:
        if int(row["s"]) <= args.crosscheck_max_s:
            crosscheck(row)
        else:
            row["status"] = "exact_support_vs_six_d_backbone_richer_unchecked"
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    checked = [row for row in rows if int(row["s"]) <= args.crosscheck_max_s]
    summary = {
        "s_max": args.s_max,
        "six_d_visible_count": len(rows),
        "crosscheck_max_s": args.crosscheck_max_s,
        "crosschecked_count": len(checked),
        "recorded_envelope_survivor_count": sum(
            row["status"] == "survives_recorded_family_envelope" for row in checked
        ),
        "recorded_envelope_dominated_count": sum(
            row["status"] == "dominated_in_recorded_family_envelope" for row in checked
        ),
        "first_30_six_d_hits": [int(row["s"]) for row in rows[:30]],
        "first_30_recorded_survivors": [
            int(row["s"]) for row in checked if row["status"] == "survives_recorded_family_envelope"
        ][:30],
        "formula": {
            "score": "s^2+17s+75",
            "cost": "6sqrt(5)+s sqrt(2)",
            "d2_q": "2s+18",
            "d2_score": "s^2+17s+72",
            "d2_bonus": 3,
        },
        "warning": "recorded-envelope survival is heuristic; six-d comparison is exact",
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
