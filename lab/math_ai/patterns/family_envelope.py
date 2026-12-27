"""Analyze classical and recorded exceptional construction families.

This is a candidate-envelope experiment, not a proof that a listed point is
globally optimal.  All scores and comparisons between costs L/sqrt(d) are
performed with integer arithmetic.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import Iterable


@dataclass(frozen=True, slots=True)
class Candidate:
    score: int
    numerator: int
    denominator: int
    family: str
    parameter: str
    parts: str = ""

    @property
    def cost_squared(self) -> Fraction:
        return Fraction(self.numerator * self.numerator, self.denominator)


def h(d: int, q: int) -> int:
    """Score of the canonical classical construction P_{d,q}, d=1,2,3."""
    if d == 1:
        return q * (q - 1) // 2
    if d == 2:
        return (q * (q - 2) + 3) // 4
    if d == 3:
        return (q * (q - 3) + 5) // 6
    raise ValueError(d)


def homogeneous_tail_score(d: int, q: int) -> int:
    """Score of P_{d,q}=(d^r,j)/sqrt(d), q=dr+j."""
    if d <= 0 or q < 0:
        raise ValueError((d, q))
    r, j = divmod(q, d)
    return d * r * (r - 1) // 2 + r * j


def common_denominator_pair_score(values: tuple[tuple[int, int], ...], denominator: int) -> int:
    """Score a compressed integer vector on one common denominator.

    Each pair of numerator values ``a,b`` contributes ``floor(a*b/d)``;
    repeated values are represented by ``(value, multiplicity)``.  This is
    the shared exact formula used by the recorded parametric families.
    """
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    total = 0
    for index, (value, count) in enumerate(values):
        if value <= 0 or count < 0:
            raise ValueError("values must be positive and multiplicities nonnegative")
        total += count * (count - 1) // 2 * (value * value // denominator)
        for other, other_count in values[index + 1 :]:
            if other <= 0 or other_count < 0:
                raise ValueError("values must be positive and multiplicities nonnegative")
            total += count * other_count * (value * other // denominator)
    return total


def floor_sqrt_fraction(numerator: int, denominator: int) -> int:
    """Return floor(sqrt(numerator/denominator)) exactly."""
    q = isqrt(numerator // denominator if numerator >= denominator else 0)
    while (q + 1) * (q + 1) * denominator <= numerator:
        q += 1
    while q * q * denominator > numerator:
        q -= 1
    return q


def classical_score_at_cost(numerator: int, denominator: int) -> int:
    """F_cl(L/sqrt(D)) using exact floors."""
    return max(h(d, floor_sqrt_fraction(numerator * numerator * d, denominator)) for d in (1, 2, 3))


def generalized_backbone_at_cost(numerator: int, denominator: int) -> tuple[int, int, int]:
    """Best homogeneous-plus-one-tail family over every relevant integer d.

    Returns (score, d, q).  A continuous support bound safely terminates the
    d scan, so this remains quick even at large costs.
    """
    best, best_d, best_q = -1, 1, 0
    d = 1
    while True:
        # P_{d,q} has at most floor(t/sqrt(d))+1 positive coordinates.  All
        # larger denominators have no more support, hence no larger continuous
        # upper bound.
        r_whole = floor_sqrt_fraction(numerator * numerator, denominator * d)
        support = r_whole + 1
        upper = ((support - 1) * numerator * numerator) // (2 * support * denominator)
        if upper <= best:
            break
        q = floor_sqrt_fraction(numerator * numerator * d, denominator)
        value = homogeneous_tail_score(d, q)
        if value > best:
            best, best_d, best_q = value, d, q
        d += 1
    return best, best_d, best_q


def classical_candidates(max_m: int) -> Iterable[Candidate]:
    for d in (1, 2, 3):
        q = 2
        while h(d, q) <= max_m + 4 * isqrt(max_m + 1) + 20:
            yield Candidate(h(d, q), q, d, f"classic_d{d}", f"q={q}")
            q += 1


def exceptional_candidates(max_m: int) -> Iterable[Candidate]:
    # G_p=(6^p,4,3^2,2)/sqrt(6)
    p = 0
    while True:
        score = 3 * p * p + 9 * p + 8
        if score > max_m:
            break
        yield Candidate(score, 6 * (p + 2), 6, "G", f"p={p}", f"6^{p},4,3^2,2")
        p += 1

    # R_s=(2^3,(3/2)^s,2/3) = (12^3,9^s,4)/sqrt(36)
    s = 0
    while True:
        score = s * s + 9 * s + 15
        if score > max_m:
            break
        yield Candidate(score, 40 + 9 * s, 36, "R", f"s={s}", f"12^3,9^{s},4")
        s += 1

    # H_r=(6^r,4^(r-3),3)/sqrt(12), valid for r>=3.
    r = 3
    while True:
        score = 4 * r * r - 9 * r + 3
        if score > max_m:
            break
        yield Candidate(score, 10 * r - 9, 12, "H", f"r={r}", f"6^{r},4^{r-3},3")
        r += 1

    # The two M=31 constructions, retained independently of their families.
    if max_m >= 31:
        yield Candidate(31, 20, 5, "M31_A", "", "5^3,3,2")
        yield Candidate(31, 40, 20, "M31_B", "", "8^2,5^4,4")


def cost_lt(a: Candidate, b: Candidate) -> bool:
    return a.cost_squared < b.cost_squared


def candidate_rows(max_m: int) -> list[dict[str, object]]:
    candidates = list(classical_candidates(max_m)) + list(exceptional_candidates(max_m))
    rows: list[dict[str, object]] = []
    for c in sorted(candidates, key=lambda z: (z.cost_squared, z.score, z.family)):
        baseline = classical_score_at_cost(c.numerator, c.denominator)
        generalized, generalized_d, generalized_q = generalized_backbone_at_cost(
            c.numerator, c.denominator
        )
        rows.append(
            {
                "score": c.score,
                "cost_squared": f"{c.cost_squared.numerator}/{c.cost_squared.denominator}",
                "cost": float(c.cost_squared) ** 0.5,
                "family": c.family,
                "parameter": c.parameter,
                "parameters": c.parameter,
                "parts": c.parts,
                "status": (
                    "baseline"
                    if c.family.startswith("classic")
                    else "known_range_support" if c.score <= 100 else "heuristic_prediction"
                ),
                "classical_score_at_cost": baseline,
                "surplus_over_classical": c.score - baseline,
                "beats_classical": int(c.score > baseline),
                "generalized_backbone_score": generalized,
                "generalized_backbone_d": generalized_d,
                "generalized_backbone_q": generalized_q,
                "surplus_over_generalized": c.score - generalized,
                "beats_generalized": int(c.score > generalized),
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-m", type=int, default=5000)
    parser.add_argument("--out", type=Path, default=Path("family_envelope.csv"))
    args = parser.parse_args()
    rows = candidate_rows(args.max_m)
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    exceptional = [
        r for r in rows if r["beats_classical"] and not str(r["family"]).startswith("classic")
    ]
    print(f"wrote {len(rows)} candidates to {args.out}")
    print("recorded-family points strictly above the classical envelope:")
    for row in exceptional:
        print(
            f"  M={row['score']:4d} cost={row['cost']:.12g} "
            f"family={row['family']} {row['parameter']} surplus={row['surplus_over_classical']}"
        )


if __name__ == "__main__":
    main()
