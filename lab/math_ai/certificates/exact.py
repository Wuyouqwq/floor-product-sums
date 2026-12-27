"""Shared exact integer helpers for certificate and frontier audits."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Iterator


def partitions_desc(total: int, maximum: int | None = None) -> Iterator[tuple[int, ...]]:
    """Yield integer partitions in descending-part order."""
    if total < 0:
        return
    if total == 0:
        yield ()
        return
    if maximum is None or maximum > total:
        maximum = total
    if maximum <= 0:
        return
    for head in range(maximum, 0, -1):
        yield from ((head,) + tail for tail in partitions_desc(total - head, head))


def pairwise_floor_score(values: Sequence[int], denominator: int) -> int:
    """Compute ``sum floor(a_i*a_j/d)`` exactly for integer coordinates."""
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    if any(value <= 0 for value in values):
        raise ValueError("coordinates must be positive")
    return sum(
        (values[i] * values[j]) // denominator
        for i in range(len(values))
        for j in range(i + 1, len(values))
    )


def compressed_pairwise_floor_score(
    values: Sequence[int], counts: Sequence[int], denominator: int
) -> int:
    """Score repeated values without materializing the expanded vector."""
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    if len(values) != len(counts):
        raise ValueError("values and counts must have the same length")
    if any(value <= 0 for value in values) or any(count < 0 for count in counts):
        raise ValueError("values must be positive and multiplicities nonnegative")
    total = 0
    for index, (value, count) in enumerate(zip(values, counts)):
        total += count * (count - 1) // 2 * (value * value // denominator)
        for other, other_count in zip(values[index + 1 :], counts[index + 1 :]):
            total += count * other_count * (value * other // denominator)
    return total


def score_count_report(
    score_counts: Mapping[int, int], target: int
) -> dict[str, int | bool | None]:
    """Summarize exact hits and strict overruns from a score histogram."""
    if target < 0:
        raise ValueError("target score must be nonnegative")
    if any(count < 0 for count in score_counts.values()):
        raise ValueError("score counts must be nonnegative")
    nonempty = [score for score, count in score_counts.items() if count]
    maximum = max(nonempty, default=None)
    above = sum(count for score, count in score_counts.items() if score > target)
    exact = int(score_counts.get(target, 0))
    return {
        "target_score": target,
        "exact_count": exact,
        "exact_reachable": exact > 0,
        "above_target_count": above,
        "maximum_score": maximum,
        "overrun": maximum is not None and maximum > target,
    }
