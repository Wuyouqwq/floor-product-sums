"""Merge independent heuristic candidate sources into one exact-cost envelope."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
from dataclasses import dataclass, field
from fractions import Fraction
from functools import reduce
import json
import math
import re
from math_ai.core.known_frontier import KNOWN_ENDPOINTS
from math_ai.core.polish import score_partition
from ._io import write_json

FRONTIER = _ws.data_dir("frontier")
PATTERNS = _ws.data_dir("patterns")
RESULTS = _ws.data_dir("results")


@dataclass(slots=True)
class Candidate:
    score: int
    parts: tuple[int, ...]
    d: int
    source_groups: set[str] = field(default_factory=set)
    details: set[str] = field(default_factory=set)

    @property
    def cost_squared(self) -> Fraction:
        return Fraction(sum(self.parts) ** 2, self.d) if self.parts else Fraction(0)


def canonicalize(parts: tuple[int, ...], d: int) -> tuple[tuple[int, ...], int]:
    parts = tuple(sorted((q for q in parts if q > 0), reverse=True))
    if not parts:
        return (), 1
    while True:
        common = reduce(math.gcd, parts)
        divisor = None
        for p in range(2, math.isqrt(common) + 1):
            if common % p == 0 and d % (p * p) == 0:
                divisor = p
                break
        if divisor is None and common > 1 and d % (common * common) == 0:
            divisor = common
        if divisor is None:
            return parts, d
        parts = tuple(q // divisor for q in parts)
        d //= divisor * divisor


def add(
    pool: dict[tuple[tuple[int, ...], int], Candidate],
    score: int,
    parts: tuple[int, ...],
    d: int,
    group: str,
    detail: str,
) -> None:
    parts, d = canonicalize(parts, d)
    actual = score_partition(parts, d) if parts else 0
    if actual != score:
        raise ValueError(f"bad score from {detail}: expected {score}, got {actual}")
    key = (parts, d)
    if key not in pool:
        pool[key] = Candidate(score, parts, d)
    elif pool[key].score != score:
        raise ValueError(f"same vector with conflicting scores: {key}")
    pool[key].source_groups.add(group)
    pool[key].details.add(detail)


def load() -> dict[tuple[tuple[int, ...], int], Candidate]:
    pool: dict[tuple[tuple[int, ...], int], Candidate] = {}
    for item in KNOWN_ENDPOINTS:
        add(pool, item.score, item.parts, item.denominator, "baseline", item.label)

    rust = FRONTIER / "merged_m2000" / "merged_frontier_steps.csv"
    if _ws.data_is_file(rust):
        for row in csv.DictReader(_ws.open_input(rust, encoding="utf-8")):
            parts = tuple(map(int, row["parts"].split())) if row["parts"] else ()
            add(
                pool,
                int(row["score"]),
                parts,
                int(row["d"]),
                "rust",
                f"rust:{row['source']}:{row['method']}",
            )

    for path in _ws.data_glob(PATTERNS, "grid_*_frontier.csv"):
        if "regression" in path.name:
            continue
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            parts = tuple(map(int, row["parts"].split(","))) if row["parts"] else ()
            add(
                pool,
                int(row["score"]),
                parts,
                int(row["cost_denominator"]),
                "cpp_grid",
                f"cpp:{path.stem}",
            )

    # The stochastic grid files do not contain the complete deterministic
    # parametric-family envelope.  Omitting this source creates false
    # multi-radical discoveries at larger costs (notably M=2710 and 3487).
    parametric = PATTERNS / "parametric_t100_frontier.csv"
    if _ws.data_is_file(parametric):
        for row in csv.DictReader(_ws.open_input(parametric, encoding="utf-8")):
            parts = tuple(map(int, row["parts"].split(","))) if row["parts"] else ()
            add(
                pool,
                int(row["score"]),
                parts,
                int(row["cost_denominator"]),
                "parametric_families",
                f"parametric:{row['family']}:{row['parameters']}",
            )

    for path in _ws.data_glob(RESULTS, "block_refinement_*.csv"):
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            parts = tuple(map(int, row["parts"].split(","))) if row["parts"] else ()
            add(
                pool, int(row["score"]), parts, int(row["d"]), "block_grammar", f"block:{path.stem}"
            )

    for path in _ws.data_glob(RESULTS, "canonical_d*_t*.csv"):
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            for witness in row["witnesses"].split(";"):
                match = re.fullmatch(r"d=(\d+),q=\d+,parts=([0-9,]+)", witness)
                if not match:
                    raise ValueError(f"cannot parse canonical witness {witness!r}")
                d = int(match.group(1))
                parts = tuple(map(int, match.group(2).split(",")))
                add(pool, int(row["score"]), parts, d, "all_d_canonical", f"canonical:{path.stem}")
    return pool


def envelope(
    pool: dict[tuple[tuple[int, ...], int], Candidate],
) -> list[tuple[int, int, Fraction, list[Candidate]]]:
    by_cost: dict[Fraction, list[Candidate]] = {}
    for candidate in pool.values():
        by_cost.setdefault(candidate.cost_squared, []).append(candidate)
    steps: list[tuple[int, int, Fraction, list[Candidate]]] = []
    frontier_score = -1
    for cost in sorted(by_cost):
        group = by_cost[cost]
        best_score = max(candidate.score for candidate in group)
        if best_score > frontier_score:
            best = [candidate for candidate in group if candidate.score == best_score]
            steps.append((frontier_score + 1, best_score, cost, best))
            frontier_score = best_score
    return steps


def main() -> None:
    pool = load()
    steps = envelope(pool)
    out_csv = RESULTS / "exploratory_frontier.csv"
    with _ws.output_path(out_csv).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            (
                "range_start",
                "step_score",
                "cost_squared",
                "cost",
                "witness_count",
                "source_group_count",
                "sources",
                "witnesses",
            )
        )
        for left, score, cost, candidates in steps:
            groups = sorted(set().union(*(candidate.source_groups for candidate in candidates)))
            witnesses = ";".join(f"d={c.d}:{','.join(map(str,c.parts))}" for c in candidates)
            writer.writerow(
                (
                    left,
                    score,
                    str(cost),
                    math.sqrt(float(cost)),
                    len(candidates),
                    len(groups),
                    "+".join(groups),
                    witnesses,
                )
            )

    summary = {
        "candidate_vector_count": len(pool),
        "frontier_step_count": len(steps),
        "maximum_constructed_score": max(score for _, score, _, _ in steps),
        "independently_supported_steps": sum(
            1
            for _, _, _, candidates in steps
            if len(
                set().union(*(candidate.source_groups for candidate in candidates)) - {"baseline"}
            )
            >= 2
        ),
        "source_files_are_heuristic": True,
    }
    out_json = RESULTS / "exploratory_summary.json"
    write_json(out_json, summary, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
