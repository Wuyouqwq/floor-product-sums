#!/usr/bin/env python3
"""Exact finite audit of the even-dimensional balanced-cut plateau theorem."""

from __future__ import annotations

from math_ai import workspace as _ws

from fractions import Fraction
import json
import math
from pathlib import Path

HERE = _ws.data_dir("verify")


def floor_fraction(value: Fraction) -> int:
    return value.numerator // value.denominator


def perturbed_score(n: int, a: int, h: int) -> int:
    numerators = [a - h] + [a] * (n - 2) + [a + h]
    return sum(
        floor_fraction(Fraction(numerators[i] * numerators[j], a))
        for i in range(n)
        for j in range(i + 1, n)
    )


def main() -> None:
    ratio_checks = []
    vector_checks = 0
    for m in range(2, 31):
        n = 2 * m
        total_unordered_balanced_cuts = math.comb(n, m) // 2
        cuts_separating_fixed_edge = math.comb(n - 2, m - 1)
        ratio = Fraction(cuts_separating_fixed_edge, total_unordered_balanced_cuts)
        assert ratio == Fraction(m, 2 * m - 1)
        ratio_checks.append(
            {
                "n": n,
                "balanced_cuts": total_unordered_balanced_cuts,
                "cuts_containing_fixed_edge": cuts_separating_fixed_edge,
                "edge_crossing_ratio": f"{ratio.numerator}/{ratio.denominator}",
            }
        )
        edge_count = math.comb(n, 2)
        for a in range(1, 201):
            left = edge_count * a - 1
            bound_left = 4 * math.ceil(Fraction(m * left, 2 * m - 1))
            bound_right = 4 * math.ceil(Fraction(m * edge_count * a, 2 * m - 1))
            assert bound_left == n * n * a
            assert bound_right == n * n * a
            for h in range(1, math.isqrt(a) + 1):
                assert perturbed_score(n, a, h) == left
                vector_checks += 1

    output = {
        "dimension_range_checked": [4, 60],
        "a_range_checked": [1, 200],
        "perturbed_vectors_checked": vector_checks,
        "balanced_cut_ratio_checks": ratio_checks,
        "general_lower_bound": "g_(2m)(M)^2 >= 4*ceil(m*M/(2m-1))",
        "plateau_theorem": (
            "for m>=2, C=binom(2m,2), a>=1: " "g_(2m)(C*a-1)=g_(2m)(C*a)=2m*sqrt(a)"
        ),
        "exact_score_family": (
            "((a-h)/sqrt(a), sqrt(a) repeated 2m-2 times, (a+h)/sqrt(a)), " "1<=h<=floor(sqrt(a))"
        ),
        "status": "exact arithmetic regression; theorem itself is analytic",
    }
    out = HERE / "even_n_balanced_cut_plateau_audit.json"
    _ws.output_path(out).write_text(
        json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {k: v for k, v in output.items() if k != "balanced_cut_ratio_checks"},
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
