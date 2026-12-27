"""Aggressive equal-mass block-refinement candidate generator.

Fix d.  A block type P is an integer partition of d and represents replacing
one coordinate sqrt(d) by coordinates p/sqrt(d), p in P.  For k total blocks,
the baseline score is d*C(k,2).  Refinement P contributes an internal bonus

    b(P) = sum floor(p_i*p_j/d),

while two refined blocks P,Q lose

    delta(P,Q) = d - sum floor(p*q/d).

Thus selected refined block types have exact gain

    sum b(P) - sum delta(P,Q).

This tiny grammar explains M=31 and the M=8/38 pair and is much cheaper than
searching arbitrary integer partitions of the whole numerator sum.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
import math
from pathlib import Path
from typing import Iterator, Sequence

from math_ai.core.polish import score_partition
from math_ai.core.canonical_all_d import canonical_score


def integer_partitions(
    n: int, max_len: int, max_part: int | None = None
) -> Iterator[tuple[int, ...]]:
    if n == 0:
        yield ()
        return
    if max_len == 0:
        return
    upper = min(n, n if max_part is None else max_part)
    for first in range(upper, 0, -1):
        for tail in integer_partitions(n - first, max_len - 1, first):
            yield (first,) + tail


def internal_bonus(parts: Sequence[int], d: int) -> int:
    return score_partition(parts, d)


@lru_cache(maxsize=None)
def cross_score(left: tuple[int, ...], right: tuple[int, ...], d: int) -> int:
    return sum(a * b // d for a in left for b in right)


def h(classical_d: int, q: int) -> int:
    """The three classical formulas are restrictions of the same H_d(q)."""
    if classical_d not in (1, 2, 3):
        raise ValueError(classical_d)
    return canonical_score(classical_d, q)


def classical_score_at_cost(numerator: int, denominator: int) -> int:
    best = 0
    for classical_d in (1, 2, 3):
        q = math.isqrt(numerator * numerator * classical_d // denominator)
        best = max(best, h(classical_d, q))
    return best


@dataclass(frozen=True, slots=True)
class RefinementCandidate:
    d: int
    k: int
    score: int
    baseline: int
    classical: int
    gain: int
    block_types: tuple[tuple[int, ...], ...]
    parts: tuple[int, ...]

    @property
    def cost_squared(self) -> Fraction:
        return Fraction(self.k * self.k * self.d)


def best_refinements(
    d: int,
    *,
    max_parts: int,
    max_splits: int,
    top_types: int,
) -> dict[int, tuple[int, tuple[tuple[int, ...], ...]]]:
    types = []
    for parts in integer_partitions(d, max_parts):
        if parts == (d,):
            continue
        bonus = internal_bonus(parts, d)
        if bonus > 0:
            types.append((parts, bonus))
    types.sort(key=lambda item: (-item[1], len(item[0]), item[0]))
    types = types[:top_types]

    best: dict[int, tuple[int, tuple[tuple[int, ...], ...]]] = {}
    for count in range(1, max_splits + 1):
        best_gain = -(10**9)
        best_combo: tuple[tuple[int, ...], ...] = ()
        for indices in combinations_with_replacement(range(len(types)), count):
            combo = tuple(types[i][0] for i in indices)
            gain = sum(types[i][1] for i in indices)
            for i in range(count):
                for j in range(i + 1, count):
                    gain -= d - cross_score(combo[i], combo[j], d)
            if gain > best_gain:
                best_gain = gain
                best_combo = combo
        if best_combo:
            best[count] = (best_gain, best_combo)
    return best


def search(
    *,
    d_max: int,
    t_max: float,
    max_parts: int,
    max_splits: int,
    top_types: int,
) -> list[RefinementCandidate]:
    rows: list[RefinementCandidate] = []
    for d in range(2, d_max + 1):
        refinements = best_refinements(
            d,
            max_parts=max_parts,
            max_splits=max_splits,
            top_types=top_types,
        )
        k_max = int(t_max / math.sqrt(d))
        for k in range(2, k_max + 1):
            choices = [(gain, combo) for count, (gain, combo) in refinements.items() if count <= k]
            if not choices:
                continue
            gain, combo = max(choices, key=lambda item: item[0])
            baseline = d * k * (k - 1) // 2
            parts = tuple(sorted((d,) * (k - len(combo)) + sum(combo, ()), reverse=True))
            score = score_partition(parts, d)
            if score != baseline + gain:
                raise AssertionError((d, k, score, baseline, gain, combo))
            classical = classical_score_at_cost(k * d, d)
            if score > classical:
                rows.append(
                    RefinementCandidate(
                        d=d,
                        k=k,
                        score=score,
                        baseline=baseline,
                        classical=classical,
                        gain=gain,
                        block_types=combo,
                        parts=parts,
                    )
                )
    rows.sort(key=lambda row: (row.cost_squared, -row.score, row.d, row.parts))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--d-max", type=int, default=30)
    parser.add_argument("--t-max", type=float, default=50.0)
    parser.add_argument("--max-parts", type=int, default=6)
    parser.add_argument("--max-splits", type=int, default=3)
    parser.add_argument("--top-types", type=int, default=80)
    parser.add_argument("--out", type=Path, default=Path("block_refinement.csv"))
    args = parser.parse_args()
    rows = search(
        d_max=args.d_max,
        t_max=args.t_max,
        max_parts=args.max_parts,
        max_splits=args.max_splits,
        top_types=args.top_types,
    )
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            (
                "d",
                "k",
                "score",
                "cost_squared",
                "cost",
                "classical",
                "surplus",
                "gain",
                "block_types",
                "parts",
            )
        )
        for row in rows:
            writer.writerow(
                (
                    row.d,
                    row.k,
                    row.score,
                    str(row.cost_squared),
                    math.sqrt(float(row.cost_squared)),
                    row.classical,
                    row.score - row.classical,
                    row.gain,
                    repr(row.block_types),
                    ",".join(map(str, row.parts)),
                )
            )
    print(f"wrote {len(rows)} candidates to {args.out}")


if __name__ == "__main__":
    main()
