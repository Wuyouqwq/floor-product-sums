"""Exact score spectrum of every integer partition at fixed (D,L).

This is exponential in L and is meant for focused checks such as D=5,L=49
or D=5,L=60.  It gives exact grid multiplicities and exact-realization data;
it says nothing about non-grid real vectors.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def enumerate_spectrum(denominator: int, total: int, max_part: int | None = None):
    counts: Counter[int] = Counter()
    examples: dict[int, tuple[int, ...]] = {}
    partitions = 0
    parts: list[int] = []
    best_seen = -1
    best_examples: list[tuple[int, ...]] = []

    def recurse(remaining: int, ceiling: int, score: int) -> None:
        nonlocal partitions, best_seen, best_examples
        if remaining == 0:
            partitions += 1
            counts[score] += 1
            examples.setdefault(score, tuple(parts))
            if score > best_seen:
                best_seen = score
                best_examples = [tuple(parts)]
            elif score == best_seen and len(best_examples) < 100:
                best_examples.append(tuple(parts))
            return
        ceiling = min(ceiling, remaining)
        for q in range(ceiling, 0, -1):
            delta = sum((q * p) // denominator for p in parts)
            parts.append(q)
            recurse(remaining - q, q, score + delta)
            parts.pop()

    recurse(total, min(total, max_part or total), 0)
    return partitions, counts, examples, best_examples


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--denominator", "-D", type=int, required=True)
    parser.add_argument("--total", "-L", type=int, required=True)
    parser.add_argument("--max-part", type=int)
    parser.add_argument("--out-prefix", type=Path, required=True)
    args = parser.parse_args()
    if args.denominator <= 0 or args.total <= 0:
        raise SystemExit("D and L must be positive")
    partitions, counts, examples, best_examples = enumerate_spectrum(
        args.denominator, args.total, args.max_part
    )
    max_score = max(counts)
    missing = [score for score in range(max_score + 1) if score not in counts]
    summary = {
        "denominator": args.denominator,
        "total": args.total,
        "max_part": args.max_part,
        "partition_count": partitions,
        "min_score": min(counts),
        "max_score": max_score,
        "max_score_partition_count": counts[max_score],
        "max_score_examples": [list(parts) for parts in best_examples],
        "missing_score_count_0_to_max": len(missing),
        "first_missing_scores": missing[:100],
        "status": "exact_within_fixed_integer_grid",
    }
    json_path = args.out_prefix.with_suffix(".json")
    csv_path = args.out_prefix.with_suffix(".csv")
    _ws.output_path(json_path).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    with _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=("score", "partition_count", "example"))
        writer.writeheader()
        for score in sorted(counts):
            writer.writerow(
                {
                    "score": score,
                    "partition_count": counts[score],
                    "example": ",".join(map(str, examples[score])),
                }
            )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
