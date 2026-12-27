"""Stream the recurrent sqrt(5)/sqrt(2) mixed families to large cost.

The two searched families are

    A(r,s) = (sqrt(5)^r, sqrt(2)^s)
    B(r,s) = (sqrt(5)^r, sqrt(2)^s, 2/sqrt(5)).

They contain every mixed-radical event found by the exhaustive small-radical
scan through cost 200.  A streaming merge compares them against all recorded
parametric families and the generalized all-d homogeneous-tail backbone.
The output remains heuristic relative to unrecorded families.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import heapq
from dataclasses import dataclass
from decimal import Decimal, ROUND_FLOOR
from pathlib import Path

from math_ai.patterns.mixed_radical_scan import (
    backbone_at_decimal_cost,
    make_candidate,
    sqrt_decimal,
)
from math_ai.patterns.parametric_families import (
    TEMPLATES,
    template_cost_numerator,
    template_score,
)


@dataclass(frozen=True, slots=True)
class ParamState:
    template_index: int
    r: int
    s: int
    s_max: int


def parametric_value(state: ParamState) -> tuple[Decimal, int, str]:
    template = TEMPLATES[state.template_index]
    numerator = template_cost_numerator(template, state.r, state.s)
    cost = Decimal(numerator) / sqrt_decimal(template.denominator)
    score = template_score(template, state.r, state.s)
    source = f"{template.name}:r={state.r},s={state.s}"
    return cost, score, source


def parametric_heap(t_max: Decimal):
    heap: list[tuple[Decimal, int, ParamState]] = []
    serial = 0
    for ti, template in enumerate(TEMPLATES):
        tail_sum = sum(template.tail)
        r_max = int((t_max * sqrt_decimal(template.denominator) - tail_sum) / template.high)
        for r in range(max(0, r_max) + 1):
            if template.middle is None:
                s_max = 0
            else:
                remaining = (
                    t_max * sqrt_decimal(template.denominator) - tail_sum - r * template.high
                )
                s_max = max(-1, int(remaining / template.middle))
            if s_max < 0:
                continue
            state = ParamState(ti, r, 0, s_max)
            cost, _, _ = parametric_value(state)
            if cost <= t_max:
                heapq.heappush(heap, (cost, serial, state))
                serial += 1
    return heap, serial


@dataclass(frozen=True, slots=True)
class MixedState:
    r: int
    s: int
    s_max: int
    tail: bool


def mixed_value(state: MixedState):
    candidate = make_candidate(5, 2, state.r, state.s, 2 if state.tail else 0)
    family = "sqrt5_sqrt2_tail" if state.tail else "sqrt5_sqrt2"
    return candidate.cost, candidate.score, candidate.expression, family


def mixed_heap(t_max: Decimal):
    heap: list[tuple[Decimal, int, MixedState]] = []
    serial = 0
    for tail in (False, True):
        tail_cost = Decimal(2) / sqrt_decimal(5) if tail else Decimal(0)
        r_max = int((t_max - tail_cost - sqrt_decimal(2)) / sqrt_decimal(5))
        for r in range(1, max(0, r_max) + 1):
            remaining = t_max - tail_cost - Decimal(r) * sqrt_decimal(5)
            s_max = int(remaining / sqrt_decimal(2))
            if s_max < 1:
                continue
            state = MixedState(r, 1, s_max, tail)
            cost, _, _, _ = mixed_value(state)
            heapq.heappush(heap, (cost, serial, state))
            serial += 1
    return heap, serial


FIELDS = (
    "score",
    "cost",
    "cost_expression",
    "family",
    "parameters",
    "status",
    "r",
    "s",
    "tail",
    "generalized_backbone_score",
    "generalized_backbone_d",
    "generalized_backbone_q",
    "parametric_prior_score",
    "parametric_prior_source",
    "margin_over_known",
    "frac_t_sqrt1",
    "frac_t_sqrt2",
    "frac_t_sqrt3",
    "frac_t_sqrt5",
    "frac_t_sqrt6",
    "frac_t_sqrt7",
)


def fractional(value: Decimal) -> Decimal:
    return value - value.to_integral_value(rounding=ROUND_FLOOR)


def scan(t_max: Decimal, out_path: Path) -> list[dict[str, object]]:
    p_heap, p_serial = parametric_heap(t_max)
    m_heap, m_serial = mixed_heap(t_max)
    parametric_best = -1
    parametric_source = ""
    mixed_best = -1
    rows: list[dict[str, object]] = []

    while m_heap:
        cost = m_heap[0][0]
        group: list[MixedState] = []
        while m_heap and abs(m_heap[0][0] - cost) < Decimal("1e-60"):
            _, _, state = heapq.heappop(m_heap)
            group.append(state)
            if state.s < state.s_max:
                next_state = MixedState(state.r, state.s + 1, state.s_max, state.tail)
                next_cost, _, _, _ = mixed_value(next_state)
                heapq.heappush(m_heap, (next_cost, m_serial, next_state))
                m_serial += 1

        while p_heap and p_heap[0][0] <= cost:
            _, _, state = heapq.heappop(p_heap)
            _, score, source = parametric_value(state)
            if score > parametric_best:
                parametric_best = score
                parametric_source = source
            if state.s < state.s_max:
                next_state = ParamState(state.template_index, state.r, state.s + 1, state.s_max)
                next_cost, _, _ = parametric_value(next_state)
                heapq.heappush(p_heap, (next_cost, p_serial, next_state))
                p_serial += 1

        values = [(state, *mixed_value(state)[1:]) for state in group]
        group_best = max(score for _, score, _, _ in values)
        backbone, backbone_d, backbone_q = backbone_at_decimal_cost(cost)
        known = max(mixed_best, parametric_best, backbone)
        if group_best > known:
            for state, score, expression, family in values:
                if score != group_best:
                    continue
                row: dict[str, object] = {
                    "score": score,
                    "cost": str(cost),
                    "cost_expression": expression,
                    "family": family,
                    "parameters": f"r={state.r},s={state.s},tail={int(state.tail)}",
                    "status": "heuristic_prediction",
                    "r": state.r,
                    "s": state.s,
                    "tail": int(state.tail),
                    "generalized_backbone_score": backbone,
                    "generalized_backbone_d": backbone_d,
                    "generalized_backbone_q": backbone_q,
                    "parametric_prior_score": parametric_best,
                    "parametric_prior_source": parametric_source,
                    "margin_over_known": score - max(parametric_best, backbone, mixed_best),
                }
                for d in (1, 2, 3, 5, 6, 7):
                    row[f"frac_t_sqrt{d}"] = str(fractional(cost * sqrt_decimal(d)))
                rows.append(row)
        mixed_best = max(mixed_best, group_best)

    with _ws.output_path(out_path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--t-max", type=Decimal, default=Decimal(1000))
    parser.add_argument("--out", type=Path, default=Path("mixed_family_t1000.csv"))
    args = parser.parse_args()
    rows = scan(args.t_max, args.out)
    print(f"wrote {len(rows)} visible mixed-family types through cost {args.t_max}")
    for row in rows:
        print(
            f"M={row['score']} cost={Decimal(str(row['cost'])):.12f} "
            f"r={row['r']} s={row['s']} tail={row['tail']} "
            f"margin={row['margin_over_known']}"
        )


if __name__ == "__main__":
    main()
