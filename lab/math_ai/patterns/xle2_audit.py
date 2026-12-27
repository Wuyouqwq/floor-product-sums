"""Audit the weak ``there is an optimum with every x_i <= 2`` conjecture.

This is deliberately an evidence audit, not an optimizer or a proof.  It pools
every recorded frontier state from the independent searches under
``research/frontier`` and the dedicated ``grid_xle2_*.tsv`` searches, removes
constructions having a coordinate greater than two, and asks what score that
restricted pool has reached by each suspicious final-v2 cost.

The resulting CSV keeps three logically different statements separate:

* ``known_same_cost_support``: a recorded <=2 construction reaches the score;
* ``restricted_pool_shortfall``: the recorded <=2 pool falls short;
* ``not_decodable``: a source construction could not safely be decoded.

A shortfall is only counterexample evidence.  It is never called a proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any, Iterable

from math_ai.patterns.io import iter_csv_rows

getcontext().prec = 100
EPSILON = Decimal("5e-12")


@dataclass(frozen=True, slots=True)
class Candidate:
    score: int
    cost: Decimal
    expression: str
    source: str
    family: str
    parameters: str
    max_coordinate: Decimal


def decimal_sqrt(n: int) -> Decimal:
    return Decimal(n).sqrt()


def coordinate_value(coordinate: dict[str, Any]) -> Decimal | None:
    kind = coordinate.get("kind")
    if kind == "sqrt":
        return decimal_sqrt(int(coordinate["radicand"]))
    if kind == "rational_over_sqrt":
        return Decimal(int(coordinate["numerator"])) / decimal_sqrt(int(coordinate["radicand"]))
    if kind == "rational":
        return Decimal(int(coordinate["numerator"])) / Decimal(
            int(coordinate.get("denominator", 1))
        )
    if kind == "integer":
        return Decimal(int(coordinate["value"]))
    return None


def decode_max_coordinate(construction: dict[str, Any]) -> Decimal | None:
    """Return the exact/100-digit maximum when the schema is recognized."""

    kind = construction.get("kind")
    if kind in (None, "common_denominator") and "denominator" in construction:
        denominator = int(construction["denominator"])
        parts = construction.get("parts", [])
        return Decimal(max(map(int, parts), default=0)) / decimal_sqrt(denominator)
    if kind == "mixed_radical_types":
        values: list[Decimal] = []
        for item in construction.get("types", []):
            value = coordinate_value(item.get("coordinate", {}))
            if value is None:
                return None
            if int(item.get("multiplicity", 0)) > 0:
                values.append(value)
        return max(values, default=Decimal(0))
    return None


def candidate_from_state(row: dict[str, Any], path: Path) -> Candidate | None:
    construction = row.get("construction")
    if not isinstance(construction, dict):
        return None
    maximum = decode_max_coordinate(construction)
    if maximum is None:
        return None
    score_raw = row.get("candidate_score", row.get("score"))
    cost_raw = row.get("cost_decimal", row.get("cost"))
    if score_raw is None or cost_raw is None:
        return None
    score = int(score_raw)
    cost = Decimal(str(cost_raw))
    expression = str(row.get("cost_expression", row.get("cost_squared", cost_raw)))
    method = str(row.get("method", "recorded_frontier"))
    source = f"{path.parent.name}/{path.name}:{row.get('source', method)}"
    denominator = construction.get("denominator")
    parts = construction.get("parts")
    parameters = ""
    family = str(row.get("kind", kind_from_construction(construction)))
    if denominator is not None and parts is not None:
        parameters = f"D={denominator};parts={','.join(map(str, parts))}"
    else:
        parameters = json.dumps(construction, ensure_ascii=False, separators=(",", ":"))
    return Candidate(score, cost, expression, source, family, parameters, maximum)


def kind_from_construction(construction: dict[str, Any]) -> str:
    if construction.get("kind"):
        return str(construction["kind"])
    if "denominator" in construction:
        return "common_denominator"
    return "unknown"


def iter_jsonl_candidates(frontier_root: Path) -> tuple[list[Candidate], int, int]:
    candidates: list[Candidate] = []
    undecodable = 0
    malformed = 0
    for path in sorted(_ws.data_glob(frontier_root, "frontier_states.jsonl", recursive=True)):
        with _ws.open_input(path, encoding="utf-8") as f:
            for line in f:
                if not line.strip():
                    continue
                try:
                    row = json.loads(line)
                except json.JSONDecodeError:
                    malformed += 1
                    continue
                candidate = candidate_from_state(row, path)
                if candidate is None:
                    undecodable += 1
                else:
                    candidates.append(candidate)
    return candidates, undecodable, malformed


def iter_grid_candidates(patterns_root: Path) -> Iterable[Candidate]:
    for path in sorted(_ws.data_glob(patterns_root, "grid_xle2_*.tsv")):
        for row in iter_csv_rows(
            path,
            required_fields=("parts", "cost_denominator", "score", "cost", "cost_numerator"),
            delimiter="\t",
        ):
            parts = tuple(int(v) for v in row["parts"].split(",") if v)
            denominator = int(row["cost_denominator"])
            maximum = Decimal(max(parts, default=0)) / decimal_sqrt(denominator)
            yield Candidate(
                score=int(row["score"]),
                cost=Decimal(row["cost"]),
                expression=f"{row['cost_numerator']}/sqrt({denominator})",
                source=path.name,
                family=str(row.get("family", "grid_xle2")),
                parameters=str(row.get("parameters", "")),
                max_coordinate=maximum,
            )


def load_targets(final_states: Path) -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = []
    with _ws.open_input(final_states, encoding="utf-8") as f:
        for line in f:
            row = json.loads(line)
            maximum = decode_max_coordinate(row["construction"])
            if maximum is not None and maximum > Decimal(2) + Decimal("1e-80"):
                targets.append(row)
    return targets


FIELDS = (
    "target_range_start",
    "target_range_end",
    "target_score",
    "target_cost",
    "target_cost_expression",
    "target_family",
    "target_parameters",
    "target_max_coordinate",
    "restricted_score",
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "deficit",
    "restricted_cost_expression",
    "restricted_source",
    "restricted_max_coordinate",
    "evidence_scope",
)


def audit(
    final_states: Path, frontier_root: Path, patterns_root: Path
) -> tuple[list[dict[str, object]], dict[str, object]]:
    candidates, undecodable, malformed = iter_jsonl_candidates(frontier_root)
    candidates.extend(iter_grid_candidates(patterns_root))
    restricted = [c for c in candidates if c.max_coordinate <= Decimal(2) + Decimal("1e-80")]
    # A lower cost wins ties because it is the more reusable witness.
    restricted.sort(key=lambda c: (c.cost, -c.score, c.expression, c.source))
    targets = load_targets(final_states)
    rows: list[dict[str, object]] = []
    for target in targets:
        target_cost = Decimal(str(target["cost_decimal"]))
        target_score = int(target["candidate_score"])
        eligible = [c for c in restricted if c.cost <= target_cost + EPSILON]
        best = max(eligible, key=lambda c: (c.score, -c.cost))
        target_max = decode_max_coordinate(target["construction"])
        assert target_max is not None
        status = (
            "known_same_cost_support" if best.score >= target_score else "restricted_pool_shortfall"
        )
        target_construction = target["construction"]
        target_parameters = json.dumps(
            target_construction, ensure_ascii=False, separators=(",", ":")
        )
        rows.append(
            {
                "target_range_start": target["range_start"],
                "target_range_end": target["range_end_observed"],
                "target_score": target_score,
                "target_cost": str(target_cost),
                "target_cost_expression": target["cost_expression"],
                "target_family": target.get("kind", kind_from_construction(target_construction)),
                "target_parameters": target_parameters,
                "target_max_coordinate": str(target_max),
                "restricted_score": best.score,
                # Machine-readable candidate aliases requested by the research merge.
                "score": best.score,
                "cost": str(best.cost),
                "family": best.family,
                "parameters": best.parameters,
                "status": status,
                "deficit": max(0, target_score - best.score),
                "restricted_cost_expression": best.expression,
                "restricted_source": best.source,
                "restricted_max_coordinate": str(best.max_coordinate),
                "evidence_scope": (
                    "pooled recorded frontier states + dedicated D<=500-ish grid x<=2 runs; "
                    "heuristic unless separately marked exact"
                ),
            }
        )
    summary = {
        "target_count": len(targets),
        "decoded_candidate_count": len(candidates),
        "restricted_candidate_count": len(restricted),
        "undecodable_state_count": undecodable,
        "malformed_jsonl_line_count": malformed,
        "same_score_support_count": sum(row["status"] == "known_same_cost_support" for row in rows),
        "shortfall_count": sum(row["status"] == "restricted_pool_shortfall" for row in rows),
        "warning": "restricted_pool_shortfall is counterexample evidence, not a proof",
    }
    return rows, summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--final-states",
        type=Path,
        default=Path("research/frontier/merged_m10000/final_v2/final_frontier_states.jsonl"),
    )
    parser.add_argument(
        "--frontier-root",
        type=Path,
        default=Path("research/frontier"),
    )
    parser.add_argument("--patterns-root", type=Path, default=Path("research/patterns"))
    parser.add_argument("--out", type=Path, default=Path("research/patterns/xle2_audit_44.csv"))
    args = parser.parse_args()
    rows, summary = audit(args.final_states, args.frontier_root, args.patterns_root)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    summary_path = args.out.with_suffix(".json")
    _ws.output_path(summary_path).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    for row in rows:
        print(
            f"M={row['target_score']:5} restricted={row['restricted_score']:5} "
            f"deficit={row['deficit']:2} {row['status']}"
        )


if __name__ == "__main__":
    main()
