#!/usr/bin/env python3
"""Targeted audit of tail counts above a baseline bounded-defect cap.

For each known alphabet, enumerate only states whose modal-main defect count is
in [tail_min, tail_max].  A state can improve some threshold iff it improves at
its own reached score (capped at Mmax), so comparison against a compact baseline
requires no new full envelope.  Exact rational cross-products decide costs.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import bisect
import csv
import json
import math
import time
from pathlib import Path

from math_ai.frontier.bounded_defect_compact import complete_core, count_vectors, score_levels
from math_ai.frontier.bounded_defect_search import KNOWN_ALPHABETS


def load_baseline(path: Path) -> tuple[list[int], list[tuple[int, int]]]:
    ends, costs = [], []
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            ends.append(int(row["range_end"]))
            costs.append((int(row["l"]), int(row["d"])))
    return ends, costs


def first_r_for_score(
    lo: int,
    hi: int,
    target: int,
    tail_score: int,
    cross: int,
    self_weight: int,
) -> int:
    def score(r: int) -> int:
        return tail_score + cross * r + self_weight * r * (r - 1) // 2

    if score(hi) < target:
        return hi + 1
    while lo < hi:
        mid = (lo + hi) // 2
        if score(mid) >= target:
            hi = mid
        else:
            lo = mid + 1
    return lo


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--m-min", type=int, required=True)
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--cost-max", type=int, required=True)
    parser.add_argument("--tail-min", type=int, required=True)
    parser.add_argument("--tail-max", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    ends, baseline_costs = load_baseline(args.baseline)
    if ends[-1] != args.m_max:
        raise SystemExit((ends[-1], args.m_max))
    started = time.perf_counter()
    states = 0
    tail_vectors = 0
    improvements = []
    states_by_d = {}
    for d, alphabet in KNOWN_ALPHABETS.items():
        l_max = math.floor(args.cost_max * math.sqrt(d))
        local_states = 0
        for main in alphabet:
            defects = tuple(value for value in alphabet if value != main)
            for counts in count_vectors(len(defects), args.tail_max):
                defect_count = sum(counts)
                if not args.tail_min <= defect_count <= args.tail_max:
                    continue
                tail_levels = tuple(
                    (part, count) for part, count in zip(defects, counts, strict=True) if count
                )
                tail_l = sum(part * count for part, count in tail_levels)
                max_main = min(args.cost_max, (l_max - tail_l) // main)
                min_main = max(1, max(counts, default=0))
                if min_main > max_main:
                    continue
                core_two = complete_core(
                    d, tuple(sorted(((main, max(2, min_main)), *tail_levels), reverse=True))
                )
                if not core_two:
                    continue
                tail_vectors += 1
                tail_score = score_levels(d, tail_levels)
                self_weight = main * main // d
                cross = sum((main * part // d) * count for part, count in tail_levels)
                first = first_r_for_score(
                    min_main,
                    max_main,
                    args.m_min,
                    tail_score,
                    cross,
                    self_weight,
                )
                for main_count in range(first, max_main + 1):
                    score = (
                        tail_score
                        + cross * main_count
                        + self_weight * main_count * (main_count - 1) // 2
                    )
                    target = min(score, args.m_max)
                    if target < args.m_min:
                        continue
                    local_states += 1
                    l = tail_l + main * main_count
                    index = bisect.bisect_left(ends, target)
                    old_l, old_d = baseline_costs[index]
                    if l * l * old_d < old_l * old_l * d:
                        improvements.append(
                            {
                                "target": target,
                                "score": score,
                                "d": d,
                                "l": l,
                                "levels": sorted(((main, main_count), *tail_levels), reverse=True),
                                "defect_count": defect_count,
                                "baseline_d": old_d,
                                "baseline_l": old_l,
                            }
                        )
        states += local_states
        states_by_d[d] = local_states

    result = {
        "baseline": str(args.baseline.resolve()),
        "m_window": [args.m_min, args.m_max],
        "cost_max": args.cost_max,
        "tail_range": [args.tail_min, args.tail_max],
        "elapsed_seconds": time.perf_counter() - started,
        "admissible_tail_vectors": tail_vectors,
        "states_compared": states,
        "states_by_denominator": states_by_d,
        "improvement_count": len(improvements),
        "improvements": improvements[:100],
        "comparison": "Exact L^2/d rational cross-products at each candidate's capped score.",
        "coverage": "Complete known-alphabet modal-main states in the declared tail and score window.",
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"compared {states} extra-defect states; improvements={len(improvements)}")


if __name__ == "__main__":
    main()
