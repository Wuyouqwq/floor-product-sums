#!/usr/bin/env python3
"""Deterministic bounded-defect search on the known common-denominator alphabets.

A state has one repeated ``main`` part (the largest value in its alphabet) and
at most K total copies of the smaller defect parts.  For every admissible
defect count vector we enumerate every feasible main multiplicity.  Scores and
cost comparisons are exact integers; displayed square roots are floats only.

This is exhaustive *inside the declared slice*.  It is not a proof that an
optimal construction must use one of these alphabets or have at most K defects.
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
from typing import Iterator

KNOWN_ALPHABETS: dict[int, tuple[int, ...]] = {
    1: (1,),
    2: (1, 2),
    3: (1, 2, 3),
    5: (1, 2, 3, 4, 5),
    6: (1, 2, 3, 4, 5, 6),
    7: (1, 2, 3, 4, 5, 6, 7),
    12: (1, 2, 3, 4, 5, 6),
    16: (3, 4, 6, 8),
    20: (4, 5, 8),
    36: (4, 8, 9, 12),
    45: (4, 12, 15),
    # part 10 is essential: at r=18949 the B4 tail
    # (20^(r-2),16^5,10)/sqrt(80) fills M=897841529.
    80: (5, 10, 16, 20),
    147: (11, 14, 15, 21),
    180: (12, 19, 30),
    272: (11, 25, 33),
    288: (17, 24),
    379: (13, 30, 39),
}


@dataclass(frozen=True)
class Candidate:
    d: int
    l: int
    score: int
    parts: tuple[int, ...]
    main_part: int
    main_count: int
    defect_count: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--tail-cap", type=int, required=True)
    parser.add_argument("--cost-max", type=int)
    parser.add_argument("--cost-min", type=float, default=0.0)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--denominators",
        type=str,
        help="comma-separated subset of known denominators (default: all)",
    )
    return parser.parse_args()


def triangular_budget(m_max: int) -> int:
    k = max(1, math.isqrt(2 * m_max))
    while k * (k - 1) // 2 < m_max:
        k += 1
    while k > 1 and (k - 1) * (k - 2) // 2 >= m_max:
        k -= 1
    return k


def count_vectors(length: int, total_cap: int) -> Iterator[tuple[int, ...]]:
    counts = [0] * length

    def visit(index: int, remaining: int) -> Iterator[tuple[int, ...]]:
        if index == length:
            yield tuple(counts)
            return
        for value in range(remaining + 1):
            counts[index] = value
            yield from visit(index + 1, remaining - value)
        counts[index] = 0

    yield from visit(0, total_cap)


def complete_core(d: int, levels: list[tuple[int, int]]) -> bool:
    support = sum(count for _, count in levels)
    if support < 2:
        return False
    smallest: list[int] = []
    for part, count in sorted(levels):
        smallest.extend([part] * min(count, 2 - len(smallest)))
        if len(smallest) == 2:
            break
    return len(smallest) == 2 and smallest[0] * smallest[1] >= d


def score_levels(d: int, levels: list[tuple[int, int]]) -> int:
    score = 0
    for i, (part, count) in enumerate(levels):
        score += (part * part // d) * count * (count - 1) // 2
        for other, other_count in levels[i + 1 :]:
            score += (part * other // d) * count * other_count
    return score


def better(a: Candidate, b: Candidate | None) -> bool:
    if b is None:
        return True
    left, right = a.l * a.l * b.d, b.l * b.l * a.d
    if left != right:
        return left < right
    if a.score != b.score:
        return a.score > b.score
    return (len(a.parts), a.d, a.parts) < (len(b.parts), b.d, b.parts)


def better_values(
    d: int,
    l: int,
    score: int,
    levels: list[tuple[int, int]],
    defect_count: int,
    old: Candidate | None,
) -> bool:
    """Cheap comparison before materialising a possibly hundreds-long tuple."""
    if old is None:
        return True
    left, right = l * l * old.d, old.l * old.l * d
    if left != right:
        return left < right
    if score != old.score:
        return score > old.score
    support = sum(count for _, count in levels)
    if support != len(old.parts):
        return support < len(old.parts)
    if defect_count != old.defect_count:
        return defect_count < old.defect_count
    return (d, expanded(levels)) < (old.d, old.parts)


def same_cost(a: Candidate, b: Candidate) -> bool:
    return a.l * a.l * b.d == b.l * b.l * a.d


def expanded(levels: list[tuple[int, int]]) -> tuple[int, ...]:
    return tuple(part for part, count in sorted(levels, reverse=True) for _ in range(count))


def search(
    m_max: int,
    tail_cap: int,
    cost_max: int,
    cost_min: float,
    alphabets: dict[int, tuple[int, ...]],
) -> tuple[list[Candidate | None], dict[str, object]]:
    best_reach: list[Candidate | None] = [None] * (m_max + 1)
    states = 0
    admissible_tails = 0
    states_by_d: dict[int, int] = {}
    tails_by_d: dict[int, int] = {}
    for d, alphabet in alphabets.items():
        l_max = math.floor(cost_max * math.sqrt(d))
        l_min = math.ceil(cost_min * math.sqrt(d))
        local_states = 0
        local_tails = 0
        for main in alphabet:
            defects = tuple(value for value in alphabet if value != main)
            for counts in count_vectors(len(defects), tail_cap):
                defect_count = sum(counts)
                tail_levels = [
                    (value, count) for value, count in zip(defects, counts, strict=True) if count
                ]
                tail_l = sum(value * count for value, count in tail_levels)
                max_main_count = min(cost_max, (l_max - tail_l) // main)
                if max_main_count < 1:
                    continue
                # Core admissibility can change between one and two main
                # copies when main^2<d, so test every emitted state below.
                local_tails += 1
                min_main_count = 2 if defect_count == 0 else 1
                if tail_l + min_main_count * main < l_min:
                    min_main_count = max(
                        min_main_count,
                        math.ceil((l_min - tail_l) / main),
                    )
                tail_score = score_levels(d, tail_levels)
                main_self = main * main // d
                main_cross = sum((main * part // d) * count for part, count in tail_levels)
                core_with_one = complete_core(d, [(main, 1), *tail_levels])
                core_with_two = complete_core(d, [(main, 2), *tail_levels])
                for main_count in range(min_main_count, max_main_count + 1):
                    if counts and main_count < max(counts):
                        continue
                    levels = [(main, main_count), *tail_levels]
                    if not (core_with_one if main_count == 1 else core_with_two):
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
                    reach = min(score, m_max)
                    if not better_values(
                        d,
                        l,
                        score,
                        levels,
                        defect_count,
                        best_reach[reach],
                    ):
                        continue
                    candidate = Candidate(
                        d=d,
                        l=l,
                        score=score,
                        parts=expanded(levels),
                        main_part=main,
                        main_count=main_count,
                        defect_count=defect_count,
                    )
                    best_reach[reach] = candidate
        states += local_states
        admissible_tails += local_tails
        states_by_d[d] = local_states
        tails_by_d[d] = local_tails

    best_by_m: list[Candidate | None] = [None] * (m_max + 1)
    current: Candidate | None = None
    for m in range(m_max, 0, -1):
        candidate = best_reach[m]
        if candidate is not None and better(candidate, current):
            current = candidate
        best_by_m[m] = current
    return best_by_m, {
        "states_scored": states,
        "admissible_tail_vectors": admissible_tails,
        "states_by_denominator": states_by_d,
        "tail_vectors_by_denominator": tails_by_d,
    }


def edges(parts: tuple[int, ...], d: int) -> list[list[int]]:
    return [
        [i, j, parts[i] * parts[j] // d]
        for i in range(len(parts))
        for j in range(i + 1, len(parts))
        if parts[i] * parts[j] // d
    ]


def write_outputs(
    out: Path,
    best: list[Candidate | None],
    m_max: int,
    tail_cap: int,
    cost_max: int,
    cost_min: float,
    alphabets: dict[int, tuple[int, ...]],
    counters: dict[str, object],
    elapsed: float,
) -> None:
    _ws.output_path(out).mkdir(parents=True, exist_ok=True)
    csv_path = out / "candidates_by_m.csv"
    jsonl_path = out / "candidates_by_m.jsonl"
    with (
        _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        fields = ["m", "cost", "d", "l", "score", "parts", "method"]
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        writer.writerow(
            {"m": 0, "cost": 0, "d": 1, "l": 0, "score": 0, "parts": "", "method": "zero"}
        )
        json_handle.write(
            json.dumps(
                {
                    "m": 0,
                    "score": 0,
                    "cost": 0.0,
                    "cost_squared": "0",
                    "construction": {"denominator": 1, "parts": []},
                    "method": "zero",
                },
                separators=(",", ":"),
            )
            + "\n"
        )
        for m in range(1, m_max + 1):
            candidate = best[m]
            if candidate is None:
                raise RuntimeError(f"bounded slice failed to reach target {m}")
            parts_text = " ".join(map(str, candidate.parts))
            cost = candidate.l / math.sqrt(candidate.d)
            writer.writerow(
                {
                    "m": m,
                    "cost": f"{cost:.15f}",
                    "d": candidate.d,
                    "l": candidate.l,
                    "score": candidate.score,
                    "parts": parts_text,
                    "method": f"bounded_defect_cap_{tail_cap}",
                }
            )
            json_handle.write(
                json.dumps(
                    {
                        "m": m,
                        "score": candidate.score,
                        "cost": cost,
                        "cost_squared": f"{candidate.l*candidate.l}/{candidate.d}",
                        "construction": {
                            "denominator": candidate.d,
                            "parts": candidate.parts,
                            "main_part": candidate.main_part,
                            "main_count": candidate.main_count,
                            "defect_count": candidate.defect_count,
                        },
                        "method": f"bounded_defect_cap_{tail_cap}",
                        "search_scope": {
                            "known_alphabets": {str(d): values for d, values in alphabets.items()},
                            "main_part": "each modal alphabet value in turn (ties allowed)",
                            "defect_count_cap": tail_cap,
                            "complete_core": True,
                        },
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                + "\n"
            )

    steps_path = out / "frontier_states.jsonl"
    step_csv_path = out / "frontier_steps.csv"
    step_count = 0
    max_defect_on_frontier = 0
    first_above_six: int | None = None
    with (
        _ws.output_path(steps_path).open("w", encoding="utf-8", newline="\n") as json_handle,
        _ws.output_path(step_csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
    ):
        fields = [
            "range_start",
            "step_m",
            "cost",
            "d",
            "l",
            "score",
            "parts",
            "main_part",
            "main_count",
            "defect_count",
            "method",
        ]
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        start = 1
        while start <= m_max:
            candidate = best[start]
            assert candidate is not None
            end = start
            while end < m_max and best[end + 1] is not None and same_cost(candidate, best[end + 1]):
                end += 1
            max_defect_on_frontier = max(max_defect_on_frontier, candidate.defect_count)
            if candidate.defect_count > 6 and first_above_six is None:
                first_above_six = start
            cost = candidate.l / math.sqrt(candidate.d)
            parts_text = " ".join(map(str, candidate.parts))
            writer.writerow(
                {
                    "range_start": start,
                    "step_m": end,
                    "cost": f"{cost:.15f}",
                    "d": candidate.d,
                    "l": candidate.l,
                    "score": candidate.score,
                    "parts": parts_text,
                    "main_part": candidate.main_part,
                    "main_count": candidate.main_count,
                    "defect_count": candidate.defect_count,
                    "method": f"bounded_defect_cap_{tail_cap}",
                }
            )
            json_handle.write(
                json.dumps(
                    {
                        "range_start": start,
                        "step_m": end,
                        "score": candidate.score,
                        "cost": cost,
                        "cost_squared": f"{candidate.l*candidate.l}/{candidate.d}",
                        "construction": {
                            "denominator": candidate.d,
                            "parts": candidate.parts,
                            "floor_edges": edges(candidate.parts, candidate.d),
                            "main_part": candidate.main_part,
                            "main_count": candidate.main_count,
                            "defect_count": candidate.defect_count,
                        },
                        "method": f"bounded_defect_cap_{tail_cap}",
                        "search_scope": {
                            "bounded_defect_complete": True,
                            "tail_cap": tail_cap,
                            "alphabet": list(alphabets[candidate.d]),
                        },
                    },
                    separators=(",", ":"),
                )
                + "\n"
            )
            step_count += 1
            start = end + 1

    summary = {
        "m_max": m_max,
        "cost_max": cost_max,
        "cost_min": cost_min,
        "tail_cap": tail_cap,
        "known_alphabets": {str(d): values for d, values in alphabets.items()},
        "elapsed_seconds": elapsed,
        **counters,
        "frontier_step_count": step_count,
        "max_defect_count_on_slice_frontier": max_defect_on_frontier,
        "first_frontier_range_with_more_than_six_defects": first_above_six,
        "coverage": "Exhaustive over every complete-core state with a modal alphabet value selected as main and total multiplicity of all other values <= tail_cap; every alphabet value is selected in turn and ties are allowed.",
        "bias_warning": "Does not cover unknown alphabets, disconnected states, or states above the defect cap.",
    }
    summary_path = out / "summary.json"
    _ws.output_path(summary_path).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    manifest = {
        "files": {
            path.name: sha256(path)
            for path in (csv_path, jsonl_path, steps_path, step_csv_path, summary_path)
        }
    }
    _ws.output_path(out / "sha256_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    args = parse_args()
    if args.m_max < 1 or args.tail_cap < 0:
        raise SystemExit("m-max must be positive and tail-cap nonnegative")
    cost_max = args.cost_max or triangular_budget(args.m_max)
    if args.denominators:
        selected = [int(value) for value in args.denominators.split(",")]
        unknown = [d for d in selected if d not in KNOWN_ALPHABETS]
        if unknown:
            raise SystemExit(f"unknown denominator alphabets: {unknown}")
        alphabets = {d: KNOWN_ALPHABETS[d] for d in selected}
    else:
        alphabets = dict(KNOWN_ALPHABETS)
    started = time.perf_counter()
    best, counters = search(
        args.m_max,
        args.tail_cap,
        cost_max,
        args.cost_min,
        alphabets,
    )
    write_outputs(
        args.out,
        best,
        args.m_max,
        args.tail_cap,
        cost_max,
        args.cost_min,
        alphabets,
        counters,
        time.perf_counter() - started,
    )


if __name__ == "__main__":
    main()
