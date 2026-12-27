"""Search exact-score witnesses at fixed two-radical cost by integer repartition.

Coordinates in the two square classes are represented as q_i/sqrt(a) and
p_j/sqrt(b).  Fixing sum(q_i) and sum(p_j) fixes the algebraic cost exactly.
The within-class and cross-class floor scores are then computed with integer
arithmetic.  The first target is the possible platform hole at M=58324 under
the A6(233) cost 6*sqrt(5)+233*sqrt(2).
"""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import argparse
from collections import Counter
import json
import math
from pathlib import Path


def partitions(total: int, maximum: int | None = None):
    if total == 0:
        yield ()
        return
    if maximum is None or maximum > total:
        maximum = total
    for first in range(maximum, 0, -1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


def floor_over_sqrt(numerator: int, radicand: int) -> int:
    value = math.isqrt((numerator * numerator) // radicand)
    while radicand * (value + 1) * (value + 1) <= numerator * numerator:
        value += 1
    while radicand * value * value > numerator * numerator:
        value -= 1
    return value


def within_score(counts: Counter[int], denominator: int) -> int:
    values = sorted(counts)
    score = 0
    for i, left in enumerate(values):
        count_left = counts[left]
        score += (left * left // denominator) * count_left * (count_left - 1) // 2
        for right in values[i + 1 :]:
            score += (left * right // denominator) * count_left * counts[right]
    return score


def cross_score(left: Counter[int], right: Counter[int], radicand: int) -> int:
    return sum(
        floor_over_sqrt(q * p, radicand) * cq * cp
        for q, cq in left.items()
        for p, cp in right.items()
    )


def compressed(parts: tuple[int, ...]) -> Counter[int]:
    return Counter(parts)


def encoded(parts: tuple[int, ...]) -> list[list[int]]:
    return [[part, count] for part, count in sorted(Counter(parts).items(), reverse=True)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--a", type=int, default=5)
    parser.add_argument("--b", type=int, default=2)
    parser.add_argument("--sum-a", type=int, default=30)
    parser.add_argument("--main-b", type=int, default=2)
    parser.add_argument("--count-b", type=int, default=233)
    parser.add_argument("--replace-b-max", type=int, default=12)
    parser.add_argument("--target", type=int, default=58324)
    parser.add_argument("--out", type=Path, default=Path("mixed_exact_score_repartition.json"))
    args = parser.parse_args()

    left_variants = []
    for parts in partitions(args.sum_a):
        counts = compressed(parts)
        left_variants.append((parts, counts, within_score(counts, args.a)))

    right_by_key: dict[tuple[int, ...], tuple[tuple[int, ...], Counter[int], int, int]] = {}
    for replaced in range(args.replace_b_max + 1):
        remaining = args.count_b - replaced
        if remaining < 0:
            break
        for replacement in partitions(args.main_b * replaced):
            parts = tuple(sorted((args.main_b,) * remaining + replacement, reverse=True))
            counts = compressed(parts)
            right_by_key[parts] = (parts, counts, within_score(counts, args.b), replaced)
    right_variants = list(right_by_key.values())

    witnesses = []
    closest = []
    for left_parts, left_counts, left_internal in left_variants:
        for right_parts, right_counts, right_internal, replaced in right_variants:
            score = (
                left_internal
                + right_internal
                + cross_score(left_counts, right_counts, args.a * args.b)
            )
            distance = abs(score - args.target)
            if len(closest) < 20 or distance < closest[-1][0]:
                closest.append((distance, score, left_parts, right_parts, replaced))
                closest.sort(key=lambda item: (item[0], item[1], len(item[2]) + len(item[3])))
                del closest[20:]
            if score == args.target:
                witnesses.append(
                    {
                        "left_counts": encoded(left_parts),
                        "right_counts": encoded(right_parts),
                        "right_replaced_main_blocks": replaced,
                        "support": len(left_parts) + len(right_parts),
                    }
                )
                # One witness is enough to decide the platform-hole question.
                break
        if witnesses:
            break

    result = {
        "a": args.a,
        "b": args.b,
        "sum_a": args.sum_a,
        "sum_b": args.main_b * args.count_b,
        "target": args.target,
        "left_partition_count": len(left_variants),
        "right_local_partition_count": len(right_variants),
        "replace_b_max": args.replace_b_max,
        "witnesses": witnesses,
        "closest": [
            {
                "distance": distance,
                "score": score,
                "left_counts": encoded(left),
                "right_counts": encoded(right),
                "right_replaced_main_blocks": replaced,
            }
            for distance, score, left, right, replaced in closest
        ],
        "coverage": "all partitions in the a-class; b-class variants obtained by replacing at most K original main blocks",
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    write_json(args.out, result, indent=2)
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "left_partition_count",
                    "right_local_partition_count",
                    "target",
                    "witnesses",
                    "closest",
                )
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
