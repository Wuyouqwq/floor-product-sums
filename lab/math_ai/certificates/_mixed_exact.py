"""Exact integer-grid primitives shared by the mixed/A6 certificates."""

from __future__ import annotations

import math
from collections.abc import Iterator


def partitions_desc(total: int, maximum: int | None = None) -> Iterator[tuple[int, ...]]:
    """Yield nonincreasing positive-integer partitions of ``total``."""
    if total < 0:
        raise ValueError("partition total must be nonnegative")
    if maximum is not None and maximum < 0:
        raise ValueError("maximum part must be nonnegative")
    if total == 0:
        yield ()
        return
    remaining = total
    next_part = total if maximum is None else min(total, maximum)
    parts: list[int] = []
    while True:
        if remaining == 0:
            yield tuple(parts)
        elif next_part > 0:
            parts.append(next_part)
            remaining -= next_part
            next_part = min(remaining, next_part)
            continue
        if not parts:
            return
        previous = parts.pop()
        remaining += previous
        next_part = previous - 1


def floor_ratio_sqrt(numerator: int, radicand: int) -> int:
    """Return ``floor(numerator / sqrt(radicand))`` using integer checks."""
    if numerator < 0:
        raise ValueError("numerator must be nonnegative")
    if radicand <= 0:
        raise ValueError("radicand must be positive")
    # For positive d, k² <= n²/d < (k+1)² iff k² <= floor(n²/d) < (k+1)².
    # Integer sqrt already gives the exact bracket; corrective loops are redundant.
    return math.isqrt(numerator * numerator // radicand)


def floor_over_sqrt10(product: int) -> int:
    """Return the exact floor of ``product / sqrt(10)``."""
    return floor_ratio_sqrt(product, 10)


def pairwise_floor_sum(parts: tuple[int, ...] | list[int], denominator: int) -> int:
    """Sum ``floor(parts[i]*parts[j]/denominator)`` over unordered pairs."""
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    return sum(
        parts[i] * parts[j] // denominator
        for i in range(len(parts))
        for j in range(i + 1, len(parts))
    )
