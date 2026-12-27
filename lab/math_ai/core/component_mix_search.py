"""Combine exact KKT-optimal one-radical components.

For square-free ``d`` consider the component

    ((sqrt(d))^r, (c/sqrt(d))^s),

represented on the integer grid as ``(d^r,c^s)/sqrt(d)``.  The exact
symmetry-reduced KKT criterion is implemented below, including the exceptional
case in which ``d`` divides ``c^2`` and tail-tail edges can carry multiplier.
Consequently any disjoint union of certified components is also fixed-graph
optimal; all cross-edge multipliers may be zero.

This script searches unions of two components with different square-root
classes.  Scores are exact integer arithmetic and costs are exact symbolic
surd sums.  Visibility is only relative to the accumulated heuristic
baseline, so output rows remain global-frontier conjectures rather than
proofs of g(M).
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from bisect import bisect_right
import csv
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path

from math_ai.core.surd_cost import SurdCost, floor_grid_product, is_squarefree

CostKey = tuple[tuple[int, int, int], ...]


@dataclass(frozen=True, slots=True)
class Component:
    d: int
    r: int
    c: int = 0
    s: int = 0

    @property
    def numerator_sum(self) -> int:
        return self.d * self.r + self.c * self.s

    @property
    def cost(self) -> SurdCost:
        return SurdCost.from_grid(self.numerator_sum, self.d)

    @property
    def internal_score(self) -> int:
        score = self.d * self.r * (self.r - 1) // 2
        if self.s:
            score += self.c * self.r * self.s
            score += (self.c * self.c // self.d) * self.s * (self.s - 1) // 2
        return score

    @property
    def groups(self) -> tuple[tuple[int, int], ...]:
        if self.s:
            return ((self.d, self.r), (self.c, self.s))
        return ((self.d, self.r),)

    @property
    def tailed(self) -> bool:
        return self.s > 0

    @property
    def description(self) -> str:
        if self.s:
            return f"d={self.d}:({self.d}^{self.r},{self.c}^{self.s})/sqrt({self.d})"
        return f"d={self.d}:({self.d}^{self.r})/sqrt({self.d})"

    def has_template_kkt_certificate(self) -> bool:
        if self.s == 0:
            return self.r >= 2
        if self.r >= 2 and self.s == 1:
            return self.d * self.r >= self.c
        divisible = (self.c * self.c) % self.d == 0
        if self.r >= 2 and self.s >= 2:
            return divisible or self.d * self.r >= self.c * self.s
        if self.r == 1 and self.s >= 2:
            return self.c * self.s >= self.d if divisible else self.c * self.s == self.d
        return self.r == self.s == 1 and self.c == self.d


@dataclass(frozen=True, slots=True)
class MixedCandidate:
    first: Component
    second: Component
    score: int
    cost: SurdCost

    @property
    def description(self) -> str:
        return self.first.description + ";" + self.second.description


def cross_score(first: Component, second: Component) -> int:
    return sum(
        first_count * second_count * floor_grid_product(first_part, first.d, second_part, second.d)
        for first_part, first_count in first.groups
        for second_part, second_count in second.groups
    )


def combine(first: Component, second: Component) -> MixedCandidate:
    return MixedCandidate(
        first,
        second,
        first.internal_score + second.internal_score + cross_score(first, second),
        first.cost + second.cost,
    )


def generate_components(
    radical_max: int,
    t_max: Decimal,
    tail_multiplicity_max: int,
    precision: int,
) -> dict[int, list[tuple[Decimal, Component]]]:
    result: dict[int, list[tuple[Decimal, Component]]] = {}
    with localcontext() as ctx:
        ctx.prec = precision
        for d in range(1, radical_max + 1):
            if not is_squarefree(d):
                continue
            root = Decimal(d).sqrt()
            rows: dict[tuple[int, int, int], Component] = {}
            r_max = int(t_max / root)
            for r in range(1, r_max + 1):
                if r >= 2:
                    homogeneous = Component(d, r)
                    rows[(r, 0, 0)] = homogeneous
                for c in range(1, d):
                    for s in range(1, tail_multiplicity_max + 1):
                        component = Component(d, r, c, s)
                        if not component.has_template_kkt_certificate():
                            continue
                        if component.cost.decimal(precision) <= t_max:
                            rows[(r, c, s)] = component
            result[d] = sorted(
                ((component.cost.decimal(precision), component) for component in rows.values()),
                key=lambda item: (item[0], item[1].description),
            )
    return result


def load_baseline(path: Path, precision: int) -> list[tuple[Decimal, int, str]]:
    rows: list[tuple[Decimal, int, str]] = []
    for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
        cost = SurdCost.from_sqrt_fraction(Fraction(row["cost_squared"]))
        rows.append((cost.decimal(precision), int(row["step_score"]), "rational-envelope"))

    patterns = path.parents[1] / "patterns"
    parametric_files = sorted(
        _ws.data_glob(patterns, "parametric_t*_frontier.csv"),
        key=lambda item: int(item.stem.split("_")[1][1:]),
    )
    if parametric_files:
        parametric = parametric_files[-1]
        for row in csv.DictReader(_ws.open_input(parametric, encoding="utf-8")):
            cost = SurdCost.from_sqrt_fraction(Fraction(row["cost_squared"]))
            rows.append(
                (cost.decimal(precision), int(row["score"]), f"parametric:{parametric.stem}")
            )

    for mixed_path in _ws.data_glob(patterns, "mixed_*_frontier.csv"):
        for row in csv.DictReader(_ws.open_input(mixed_path, encoding="utf-8")):
            a, b = int(row["a"]), int(row["b"])
            r, s, c = int(row["r"]), int(row["s"]), int(row["c"])
            multiplicity = int(row.get("m") or (1 if c else 0))
            first = Component(a, r, c, multiplicity)
            second = Component(b, s)
            cost = first.cost + second.cost
            rows.append(
                (cost.decimal(precision), int(row["score"]), f"recorded-mixed:{mixed_path.stem}")
            )
    return rows


def cumulative_baseline(rows: list[tuple[Decimal, int, str]]) -> tuple[list[Decimal], list[int]]:
    ordered = sorted(rows, key=lambda row: (row[0], -row[1], row[2]))
    costs: list[Decimal] = []
    scores: list[int] = []
    best = -1
    for cost, score, _ in ordered:
        best = max(best, score)
        costs.append(cost)
        scores.append(best)
    return costs, scores


def baseline_score(cost: Decimal, costs: list[Decimal], scores: list[int]) -> int:
    index = bisect_right(costs, cost) - 1
    return scores[index] if index >= 0 else -1


def search(
    components: dict[int, list[tuple[Decimal, Component]]],
    t_max: Decimal,
    max_tailed_components: int,
    baseline_rows: list[tuple[Decimal, int, str]],
    precision: int,
) -> tuple[int, list[dict[str, object]]]:
    baseline_costs, baseline_scores = cumulative_baseline(baseline_rows)
    retained: dict[CostKey, tuple[int, SurdCost, list[str]]] = {}
    pair_count = 0
    radicals = sorted(components)
    for left_index, left_d in enumerate(radicals):
        for right_d in radicals[left_index + 1 :]:
            right_rows = components[right_d]
            for left_cost, left in components[left_d]:
                remaining = t_max - left_cost
                for right_cost, right in right_rows:
                    if right_cost > remaining:
                        break
                    if int(left.tailed) + int(right.tailed) > max_tailed_components:
                        continue
                    pair_count += 1
                    candidate = combine(left, right)
                    cost_decimal = candidate.cost.decimal(precision)
                    if candidate.score <= baseline_score(
                        cost_decimal, baseline_costs, baseline_scores
                    ):
                        continue
                    key = candidate.cost.key()
                    previous = retained.get(key)
                    if previous is None or candidate.score > previous[0]:
                        retained[key] = (candidate.score, candidate.cost, [candidate.description])
                    elif (
                        candidate.score == previous[0] and candidate.description not in previous[2]
                    ):
                        previous[2].append(candidate.description)

    events = list(baseline_rows)
    candidate_by_key = retained
    candidate_costs: dict[Decimal, list[tuple[CostKey, int]]] = {}
    cost_by_key: dict[CostKey, Decimal] = {}
    for key, (score, cost, _) in candidate_by_key.items():
        cost_decimal = cost.decimal(precision)
        cost_by_key[key] = cost_decimal
        candidate_costs.setdefault(cost_decimal, []).append((key, score))
        events.append((cost_decimal, score, "component-mix"))
    events.sort(key=lambda row: (row[0], -row[1], row[2]))

    prior = -1
    visible_keys: set[CostKey] = set()
    i = 0
    while i < len(events):
        cost = events[i][0]
        j = i + 1
        while j < len(events) and events[j][0] == cost:
            j += 1
        group_best = max(row[1] for row in events[i:j])
        if group_best > prior:
            visible_keys.update(
                key for key, score in candidate_costs.get(cost, ()) if score == group_best
            )
            prior = group_best
        i = j

    output = []
    for key in sorted(visible_keys, key=cost_by_key.__getitem__):
        score, cost, witnesses = candidate_by_key[key]
        value = cost_by_key[key]
        output.append(
            {
                "score": score,
                "cost": str(value),
                "cost_expression": cost.expression(),
                "cost_terms": [
                    {"radicand": d, "numerator": c.numerator, "denominator": c.denominator}
                    for d, c in cost.terms
                ],
                "witness_count": len(witnesses),
                "witnesses": witnesses,
                "source": "two_exact_kkt_components",
                "status": "heuristic_global_frontier_candidate",
            }
        )
    return pair_count, output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--radical-max", type=int, default=15)
    parser.add_argument("--t-max", type=Decimal, default=Decimal(100))
    parser.add_argument("--tail-multiplicity-max", type=int, default=2)
    parser.add_argument("--max-tailed-components", type=int, default=2)
    parser.add_argument("--precision", type=int, default=80)
    parser.add_argument(
        "--baseline",
        type=Path,
        default=_ws.data_dir("results") / "exploratory_frontier.csv",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=_ws.data_dir("results") / "component_mix_frontier.jsonl",
    )
    args = parser.parse_args()

    components = generate_components(
        args.radical_max,
        args.t_max,
        args.tail_multiplicity_max,
        args.precision,
    )
    baseline = load_baseline(args.baseline, args.precision)
    pair_count, rows = search(
        components,
        args.t_max,
        args.max_tailed_components,
        baseline,
        args.precision,
    )
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(
        "\n".join((json.dumps(row, ensure_ascii=False, separators=(",", ":")) for row in rows))
        + ("\n" if rows else ""),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "components": sum(map(len, components.values())),
                "component_pairs_evaluated": pair_count,
                "visible_component_mix_events": len(rows),
                "out": str(args.out),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
