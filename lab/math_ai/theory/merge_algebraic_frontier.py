"""Merge rational-grid and multi-radical heuristic frontier candidates.

Costs are retained as exact rational combinations of square roots.  Decimal
evaluation only establishes their numerical order; rows with unusually close
costs are flagged for later interval/exact comparison.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
from dataclasses import dataclass, field
from decimal import Decimal
from fractions import Fraction
import json
from math_ai.core.surd_cost import SurdCost
from ._io import iter_jsonl, write_json

RESULTS = _ws.data_dir("results")
PATTERNS = _ws.data_dir("patterns")


PRECISION = 90


@dataclass(slots=True)
class Event:
    score: int
    cost: SurdCost
    sources: set[str] = field(default_factory=set)
    witnesses: set[str] = field(default_factory=set)


def add(
    pool: dict[tuple[tuple[int, int, int], ...], Event],
    score: int,
    cost: SurdCost,
    source: str,
    witness: str,
) -> None:
    key = cost.key()
    old = pool.get(key)
    if old is None or score > old.score:
        pool[key] = Event(score, cost, {source}, {witness})
    elif score == old.score:
        old.sources.add(source)
        old.witnesses.add(witness)


def load() -> dict[tuple[tuple[int, int, int], ...], Event]:
    pool: dict[tuple[tuple[int, int, int], ...], Event] = {}
    rational = RESULTS / "exploratory_frontier.csv"
    for row in csv.DictReader(_ws.open_input(rational, encoding="utf-8")):
        cost = SurdCost.from_sqrt_fraction(Fraction(row["cost_squared"]))
        add(pool, int(row["step_score"]), cost, "rational-grid-envelope", row["witnesses"])

    # Use the widest deterministic parametric scan available as a baseline
    # beyond t=100.  Without it, mixed-radical rows at t>100 can look visible
    # merely because the rational envelope has ended.
    parametric_files = sorted(
        _ws.data_glob(PATTERNS, "parametric_t*_frontier.csv"),
        key=lambda path: int(path.stem.split("_")[1][1:]),
    )
    if parametric_files:
        path = parametric_files[-1]
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            cost = SurdCost.from_sqrt_fraction(Fraction(row["cost_squared"]))
            witness = f"d={row['cost_denominator']}:{row['parts']}"
            add(pool, int(row["score"]), cost, f"parametric:{path.stem}", witness)

    for path in _ws.data_glob(PATTERNS, "mixed_*_frontier.csv"):
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            a, b = int(row["a"]), int(row["b"])
            r, s, c = int(row["r"]), int(row["s"]), int(row["c"])
            cost = SurdCost.make({a: Fraction(r) + Fraction(c, a), b: Fraction(s)})
            add(pool, int(row["score"]), cost, f"mixed-scan:{path.stem}", row["cost_expression"])

    for path in _ws.data_glob(RESULTS, "component_mix_frontier*.jsonl"):
        for row in iter_jsonl(path):
            terms = {
                int(term["radicand"]): Fraction(int(term["numerator"]), int(term["denominator"]))
                for term in row["cost_terms"]
            }
            cost = SurdCost.make(terms)
            for witness in row["witnesses"]:
                add(pool, int(row["score"]), cost, f"component-mix:{path.stem}", witness)

    homogeneous = RESULTS / "multiradical_homogeneous.jsonl"
    if _ws.data_is_file(homogeneous):
        for row in iter_jsonl(homogeneous):
            cost = SurdCost.make(
                {int(row["a"]): Fraction(int(row["r"])), int(row["b"]): Fraction(int(row["s"]))}
            )
            add(pool, int(row["score"]), cost, "homogeneous-mix", row["construction"])
    return pool


def main() -> None:
    pool = load()
    ordered = sorted(
        pool.values(),
        key=lambda event: (event.cost.decimal(PRECISION), -event.score, event.cost.key()),
    )
    best = -1
    frontier: list[Event] = []
    i = 0
    while i < len(ordered):
        value = ordered[i].cost.decimal(PRECISION)
        j = i + 1
        while j < len(ordered) and ordered[j].cost.key() == ordered[i].cost.key():
            j += 1
        event = max(ordered[i:j], key=lambda item: item.score)
        if event.score > best:
            frontier.append(event)
            best = event.score
        i = j

    out = RESULTS / "algebraic_exploratory_frontier.csv"
    with _ws.output_path(out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            (
                "range_start",
                "step_score",
                "cost",
                "cost_expression",
                "gap_from_previous_cost",
                "source_count",
                "sources",
                "witness_count",
                "witnesses",
            )
        )
        previous_score = -1
        previous_cost: Decimal | None = None
        for event in frontier:
            cost = event.cost.decimal(PRECISION)
            gap = "" if previous_cost is None else str(cost - previous_cost)
            writer.writerow(
                (
                    previous_score + 1,
                    event.score,
                    str(cost),
                    event.cost.expression(),
                    gap,
                    len(event.sources),
                    "+".join(sorted(event.sources)),
                    len(event.witnesses),
                    ";".join(sorted(event.witnesses)),
                )
            )
            previous_score = event.score
            previous_cost = cost

    summary = {
        "candidate_cost_count": len(pool),
        "frontier_step_count": len(frontier),
        "maximum_score": frontier[-1].score,
        "multi_radical_steps": sum(1 for event in frontier if len(event.cost.terms) > 1),
        "minimum_adjacent_cost_gap": str(
            min(
                frontier[i].cost.decimal(PRECISION) - frontier[i - 1].cost.decimal(PRECISION)
                for i in range(1, len(frontier))
            )
        ),
        "status": "heuristic-candidate-envelope",
    }
    write_json(
        RESULTS / "algebraic_exploratory_summary.json", summary, ensure_ascii=False, indent=2
    )
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
