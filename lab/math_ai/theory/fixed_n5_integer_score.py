"""Exact integer floor-score helpers for fixed-n=5 certificates."""

from __future__ import annotations

from operator import index
from typing import Iterable

N5_PAIRS = tuple((i, j) for i in range(5) for j in range(i + 1, 5))


def integer_floor_pair_score(numerators: Iterable[int], denominator: int = 1) -> int:
    """Return sum(floor(q_i*q_j/d)) using integer arithmetic only.

    The helper is dimension-generic, although its current callers use five
    coordinates.  Non-integral inputs and non-positive denominators are
    rejected so certificate checks cannot silently acquire float semantics.
    """

    values = tuple(index(value) for value in numerators)
    divisor = index(denominator)
    if divisor <= 0:
        raise ValueError("denominator must be a positive integer")
    if any(value < 0 for value in values):
        raise ValueError("numerators must be nonnegative integers")
    return (
        sum((values[i] * values[j]) // divisor for i, j in N5_PAIRS if j < len(values))
        if len(values) == 5
        else sum(
            (values[i] * values[j]) // divisor
            for i in range(len(values))
            for j in range(i + 1, len(values))
        )
    )
