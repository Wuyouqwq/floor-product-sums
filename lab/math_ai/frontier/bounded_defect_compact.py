#!/usr/bin/env python3
"""Memory- and disk-light bounded-defect search for million-scale M.

Unlike ``bounded_defect_search.py`` this keeps count levels rather than expanded
part lists and emits only compressed frontier platforms.  The enumerated slice
is otherwise the same: a modal main value from each known alphabet, complete
positive core, and a bounded total multiplicity of all other values.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

from math_ai.frontier.bounded_defect_search import KNOWN_ALPHABETS, count_vectors
from math_ai.frontier.schemas import (
    COMMON_STEPS_FIELDS,
    type_floor_weights,
    write_common_frontier_record,
)


@dataclass(frozen=True)
class Candidate:
    d: int
    l: int
    score: int
    levels: tuple[tuple[int, int], ...]
    main_part: int
    main_count: int
    defect_count: int

    @property
    def support(self) -> int:
        return sum(count for _, count in self.levels)


def triangular_budget(m_max: int) -> int:
    k = max(1, math.isqrt(2 * m_max))
    while k * (k - 1) // 2 < m_max:
        k += 1
    return k


def complete_core(d: int, levels: tuple[tuple[int, int], ...]) -> bool:
    smallest = []
    for part, count in sorted(levels):
        smallest.extend([part] * min(count, 2 - len(smallest)))
        if len(smallest) == 2:
            break
    return len(smallest) == 2 and smallest[0] * smallest[1] >= d


def score_levels(d: int, levels: tuple[tuple[int, int], ...]) -> int:
    score = 0
    for index, (part, count) in enumerate(levels):
        score += (part * part // d) * count * (count - 1) // 2
        for other, other_count in levels[index + 1 :]:
            score += (part * other // d) * count * other_count
    return score


def better_values(
    d: int,
    l: int,
    score: int,
    levels: tuple[tuple[int, int], ...],
    defect_count: int,
    old: Candidate | None,
) -> bool:
    if old is None:
        return True
    left, right = l * l * old.d, old.l * old.l * d
    if left != right:
        return left < right
    if score != old.score:
        return score > old.score
    support = sum(count for _, count in levels)
    if support != old.support:
        return support < old.support
    if defect_count != old.defect_count:
        return defect_count < old.defect_count
    return (d, levels) < (old.d, old.levels)


def same_cost(a: Candidate, b: Candidate) -> bool:
    return a.l * a.l * b.d == b.l * b.l * a.d


def search(
    m_max: int, tail_cap: int, cost_max: int
) -> tuple[list[tuple[int, int, Candidate]], dict[str, object]]:
    best_reach: list[Candidate | None] = [None] * (m_max + 1)
    states = 0
    states_by_d = {}
    for d, alphabet in KNOWN_ALPHABETS.items():
        l_max = math.floor(cost_max * math.sqrt(d))
        local_states = 0
        for main in alphabet:
            defects = tuple(value for value in alphabet if value != main)
            for counts in count_vectors(len(defects), tail_cap):
                defect_count = sum(counts)
                tail_levels = tuple(
                    (part, count) for part, count in zip(defects, counts, strict=True) if count
                )
                tail_l = sum(part * count for part, count in tail_levels)
                max_main = min(cost_max, (l_max - tail_l) // main)
                min_main = 2 if defect_count == 0 else 1
                if max_main < min_main:
                    continue
                tail_score = score_levels(d, tail_levels)
                main_self = main * main // d
                main_cross = sum((main * part // d) * count for part, count in tail_levels)
                core_one = complete_core(d, tuple(sorted(((main, 1), *tail_levels), reverse=True)))
                core_two = complete_core(d, tuple(sorted(((main, 2), *tail_levels), reverse=True)))
                max_tail_multiplicity = max(counts, default=0)
                for main_count in range(min_main, max_main + 1):
                    if main_count < max_tail_multiplicity:
                        continue
                    if not (core_one if main_count == 1 else core_two):
                        continue
                    score = (
                        tail_score
                        + main_cross * main_count
                        + main_self * main_count * (main_count - 1) // 2
                    )
                    if score <= 0:
                        continue
                    local_states += 1
                    l = tail_l + main * main_count
                    levels = tuple(sorted(((main, main_count), *tail_levels), reverse=True))
                    reach = min(score, m_max)
                    if better_values(d, l, score, levels, defect_count, best_reach[reach]):
                        best_reach[reach] = Candidate(
                            d, l, score, levels, main, main_count, defect_count
                        )
        states += local_states
        states_by_d[d] = local_states

    # Build compressed suffix minima directly.  A second O(M) winner array is
    # deliberately avoided so this scales to M=1e8 without another ~800 MB of
    # Python references.
    segments_descending: list[tuple[int, int, Candidate]] = []
    current: Candidate | None = None
    current_high = m_max
    for m in range(m_max, 0, -1):
        candidate = best_reach[m]
        if candidate is not None and better_values(
            candidate.d,
            candidate.l,
            candidate.score,
            candidate.levels,
            candidate.defect_count,
            current,
        ):
            if current is not None:
                segments_descending.append((m + 1, current_high, current))
            current = candidate
            current_high = m
    if current is None:
        raise RuntimeError("unresolved target in compact bounded slice")
    segments_descending.append((1, current_high, current))
    platforms = list(reversed(segments_descending))
    if platforms[0][0] != 1 or platforms[-1][1] != m_max:
        raise RuntimeError(("unresolved compact range", platforms[0][:2], platforms[-1][:2]))
    return platforms, {"states_scored": states, "states_by_denominator": states_by_d}


def level_text(levels: tuple[tuple[int, int], ...]) -> str:
    return " ".join(f"{part}:{count}" for part, count in levels)


def type_edges(candidate: Candidate) -> list[list[int]]:
    """Compatibility wrapper for the shared common-level schema helper."""
    return type_floor_weights(candidate.d, candidate.levels)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--tail-cap", type=int, required=True)
    parser.add_argument("--cost-max", type=int)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    cost_max = args.cost_max or triangular_budget(args.m_max)
    started = time.perf_counter()
    platforms, counters = search(args.m_max, args.tail_cap, cost_max)
    elapsed = time.perf_counter() - started
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)

    csv_path = args.out / "frontier_steps_compact.csv"
    jsonl_path = args.out / "frontier_states_compact.jsonl"
    fields = COMMON_STEPS_FIELDS
    step_count = 0
    max_tail = 0
    first_above_six = None
    with (
        _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        for start, end, candidate in platforms:
            max_tail = max(max_tail, candidate.defect_count)
            if candidate.defect_count > 6 and first_above_six is None:
                first_above_six = start
            write_common_frontier_record(
                writer,
                json_handle,
                start=start,
                end=end,
                candidate=candidate,
                method=f"bounded_defect_compact_cap_{args.tail_cap}",
            )
            step_count += 1

    summary = {
        "m_max": args.m_max,
        "cost_max": cost_max,
        "tail_cap": args.tail_cap,
        "known_alphabets": {str(d): values for d, values in KNOWN_ALPHABETS.items()},
        "elapsed_seconds": elapsed,
        **counters,
        "frontier_step_count": step_count,
        "max_defect_count_on_frontier": max_tail,
        "first_frontier_range_with_more_than_six_defects": first_above_six,
        "csv_sha256": sha256(csv_path),
        "jsonl_sha256": sha256(jsonl_path),
        "coverage": "Complete known-alphabet modal-main slice through the declared defect cap; compact level representation.",
    }
    _ws.output_path(args.out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(f"done: {step_count} compact platforms in {elapsed:.3f}s")


if __name__ == "__main__":
    main()
