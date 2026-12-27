"""Machine-readable high-confidence baseline through M=100.

The records here are exact constructions (therefore certified upper bounds),
not a claim that every listed cost is globally optimal.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

from math_ai.core.polish import score_partition


@dataclass(frozen=True, slots=True)
class RadicalConstruction:
    score: int
    parts: tuple[int, ...]
    denominator: int
    label: str = ""

    @property
    def numerator_sum(self) -> int:
        return sum(self.parts)

    @property
    def cost_squared(self) -> Fraction:
        return Fraction(self.numerator_sum**2, self.denominator)

    @property
    def support(self) -> int:
        return len(self.parts)

    def validate(self) -> None:
        actual = score_partition(self.parts, self.denominator) if self.parts else 0
        if actual != self.score:
            raise ValueError(f"{self.label or self.score}: expected {self.score}, got {actual}")


def _ones(k: int) -> tuple[int, ...]:
    return (1,) * k


KNOWN_ENDPOINTS: tuple[RadicalConstruction, ...] = (
    RadicalConstruction(0, (), 1, "zero"),
    RadicalConstruction(1, _ones(2), 1, "U2"),
    RadicalConstruction(2, (2, 2), 2, "B2"),
    RadicalConstruction(3, _ones(3), 1, "U3"),
    RadicalConstruction(4, (2, 2, 1), 2, "C2"),
    RadicalConstruction(6, _ones(4), 1, "U4"),
    RadicalConstruction(7, (3, 3, 2), 3, "F2"),
    RadicalConstruction(8, (4, 3, 3, 2), 6, "G0"),
    RadicalConstruction(9, (2, 2, 2, 1), 2, "C3"),
    RadicalConstruction(10, _ones(5), 1, "U5"),
    RadicalConstruction(12, (2,) * 4, 2, "B4"),
    RadicalConstruction(15, _ones(6), 1, "U6"),
    RadicalConstruction(16, (2,) * 4 + (1,), 2, "C4"),
    RadicalConstruction(18, (3,) * 4, 3, "D4"),
    RadicalConstruction(21, _ones(7), 1, "U7"),
    RadicalConstruction(22, (3,) * 4 + (1,), 3, "E4"),
    RadicalConstruction(25, (2,) * 5 + (1,), 2, "C5"),
    RadicalConstruction(28, _ones(8), 1, "U8"),
    RadicalConstruction(30, (2,) * 6, 2, "B6"),
    RadicalConstruction(31, (5, 5, 5, 3, 2), 5, "J3"),
    RadicalConstruction(36, _ones(9), 1, "U9"),
    RadicalConstruction(37, (12, 12, 12, 9, 9, 4), 36, "R2"),
    RadicalConstruction(38, (6, 6, 4, 3, 3, 2), 6, "G2"),
    RadicalConstruction(40, (3,) * 5 + (2,), 3, "F5"),
    RadicalConstruction(42, (2,) * 7, 2, "B7"),
    RadicalConstruction(45, _ones(10), 1, "U10"),
    RadicalConstruction(49, (2,) * 7 + (1,), 2, "C7"),
    RadicalConstruction(51, (3,) * 6 + (1,), 3, "E6"),
    RadicalConstruction(55, _ones(11), 1, "U11"),
    RadicalConstruction(56, (2,) * 8, 2, "B8"),
    RadicalConstruction(57, (3,) * 6 + (2,), 3, "F6"),
    RadicalConstruction(58, (6,) * 5 + (4, 4, 3), 12, "H5"),
    RadicalConstruction(66, _ones(12), 1, "U12"),
    RadicalConstruction(67, (12, 12, 12, 9, 9, 9, 9, 4), 36, "R4"),
    RadicalConstruction(70, (3,) * 7 + (1,), 3, "E7"),
    RadicalConstruction(72, (2,) * 9, 2, "B9"),
    RadicalConstruction(78, _ones(13), 1, "U13"),
    RadicalConstruction(81, (2,) * 9 + (1,), 2, "C9"),
    RadicalConstruction(84, (3,) * 8, 3, "D8"),
    RadicalConstruction(91, _ones(14), 1, "U14"),
    RadicalConstruction(92, (3,) * 8 + (1,), 3, "E8"),
    RadicalConstruction(93, (6,) * 6 + (4, 4, 4, 3), 12, "H6"),
    RadicalConstruction(100, (2,) * 10 + (1,), 2, "C10"),
)


# Inclusive score intervals sharing one candidate cost.
KNOWN_PLATEAUS: tuple[tuple[int, int, Fraction], ...] = (
    (item.score if i == 0 else KNOWN_ENDPOINTS[i - 1].score + 1, item.score, item.cost_squared)
    for i, item in enumerate(KNOWN_ENDPOINTS)
)
KNOWN_PLATEAUS = tuple(KNOWN_PLATEAUS)


def validate_known_frontier(records: Iterable[RadicalConstruction] = KNOWN_ENDPOINTS) -> None:
    previous_score = -1
    previous_cost = Fraction(-1)
    for item in records:
        item.validate()
        if item.score <= previous_score:
            raise ValueError("scores must be strictly increasing")
        if item.cost_squared <= previous_cost:
            raise ValueError(f"candidate costs must increase at {item.score}")
        previous_score = item.score
        previous_cost = item.cost_squared


if __name__ == "__main__":
    validate_known_frontier()
    for item in KNOWN_ENDPOINTS:
        print(item.score, item.cost_squared, item.parts, item.denominator, item.label)
