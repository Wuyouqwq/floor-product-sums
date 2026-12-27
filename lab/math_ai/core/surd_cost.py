"""Exact symbolic bookkeeping for positive sums of square roots.

The search code only needs a small algebraic language:

    sum_d c_d * sqrt(d),  c_d in Q,

with square-free ``d`` (and ``d=1`` for rational terms).  Distinct terms are
kept symbolically exact; Decimal evaluation is used only to order unequal
costs during heuristic frontier sweeps.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import math


def is_squarefree(n: int) -> bool:
    """Whether a positive integer has no repeated prime factor."""
    return n > 0 and squarefree_decomposition(n)[1] == 1


def squarefree_decomposition(n: int) -> tuple[int, int]:
    """Return ``(s, k)`` with ``n = s*k*k`` and square-free ``s``."""
    if n <= 0:
        raise ValueError("n must be positive")
    remaining = n
    square_part = 1
    square_free = 1
    p = 2
    while p * p <= remaining:
        exponent = 0
        while remaining % p == 0:
            remaining //= p
            exponent += 1
        square_part *= p ** (exponent // 2)
        if exponent % 2:
            square_free *= p
        p += 1
    if remaining > 1:
        square_free *= remaining
    return square_free, square_part


@dataclass(frozen=True, slots=True)
class SurdCost:
    """Canonical finite positive rational combination of square roots."""

    terms: tuple[tuple[int, Fraction], ...]

    @classmethod
    def make(cls, terms: dict[int, Fraction] | list[tuple[int, Fraction]]) -> "SurdCost":
        combined: dict[int, Fraction] = {}
        iterable = terms.items() if isinstance(terms, dict) else terms
        for radicand, coefficient in iterable:
            if radicand <= 0:
                raise ValueError("radicands must be positive")
            sf, factor = squarefree_decomposition(radicand)
            value = Fraction(coefficient) * factor
            if value:
                combined[sf] = combined.get(sf, Fraction(0)) + value
        return cls(tuple(sorted((d, c) for d, c in combined.items() if c)))

    @classmethod
    def from_grid(cls, numerator_sum: int, denominator: int) -> "SurdCost":
        """Create the cost ``numerator_sum/sqrt(denominator)``."""
        if numerator_sum < 0 or denominator <= 0:
            raise ValueError("invalid grid cost")
        sf, factor = squarefree_decomposition(denominator)
        return cls.make({sf: Fraction(numerator_sum, factor * sf)})

    @classmethod
    def from_sqrt_fraction(cls, value: Fraction) -> "SurdCost":
        """Create ``sqrt(value)`` for a nonnegative rational value."""
        value = Fraction(value)
        if value < 0:
            raise ValueError("cannot take a real square root of a negative value")
        if value == 0:
            return cls(())
        sf, factor = squarefree_decomposition(value.numerator * value.denominator)
        return cls.make({sf: Fraction(factor, value.denominator)})

    def __add__(self, other: "SurdCost") -> "SurdCost":
        return SurdCost.make(list(self.terms) + list(other.terms))

    def decimal(self, precision: int = 80) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = precision
            total = Decimal(0)
            for radicand, coefficient in self.terms:
                total += (
                    Decimal(coefficient.numerator)
                    / Decimal(coefficient.denominator)
                    * Decimal(radicand).sqrt()
                )
            return +total

    def expression(self) -> str:
        if not self.terms:
            return "0"
        pieces = []
        for radicand, coefficient in self.terms:
            if radicand == 1:
                pieces.append(str(coefficient))
            else:
                pieces.append(f"({coefficient})*sqrt({radicand})")
        return "+".join(pieces)

    def key(self) -> tuple[tuple[int, int, int], ...]:
        return tuple((d, c.numerator, c.denominator) for d, c in self.terms)


def floor_grid_product(p: int, d: int, q: int, e: int) -> int:
    """Return floor((p/sqrt(d))*(q/sqrt(e))) exactly."""
    if min(p, q, d, e) <= 0:
        raise ValueError("grid entries and denominators must be positive")
    numerator = p * q
    return math.isqrt((numerator * numerator) // (d * e))
