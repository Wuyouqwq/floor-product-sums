#!/usr/bin/env python3
"""Audit the exact-score family at fixed n=4, M=6d-1."""

from __future__ import annotations

from math_ai import workspace as _ws

from fractions import Fraction
import json
import math
from pathlib import Path

HERE = _ws.data_dir("verify")


def floor_fraction(value: Fraction) -> int:
    return value.numerator // value.denominator


def score(d: int, h: int) -> int:
    # Numerators of x relative to sqrt(d): d-h,d,d,d+h.
    numerators = (d - h, d, d, d + h)
    return sum(
        floor_fraction(Fraction(numerators[i] * numerators[j], d))
        for i in range(4)
        for j in range(i + 1, 4)
    )


def main() -> None:
    exhaustive_d = 10_000
    checked_vectors = 0
    for d in range(1, exhaustive_d + 1):
        for h in range(1, math.isqrt(d) + 1):
            assert score(d, h) == 6 * d - 1
            checked_vectors += 1
        assert score(d, 0) == 6 * d

    full_rows = []
    for interval in ("1_42", "43_54", "55_100"):
        full_rows.extend(
            json.loads(
                _ws.read_text(HERE / f"fixed_n4_full_enum_{interval}_audit.json", encoding="utf-8")
            )["rows"]
        )
    comparisons = []
    for row in full_rows:
        M = int(row["M"])
        if M % 6 != 5:
            continue
        d = (M + 1) // 6
        scores = [
            certificate["actual_floor_score_of_minimizer"]
            for certificate in row["equality_certificates"]
        ]
        expected_exact = math.isqrt(d)
        expected_all = expected_exact + 1
        assert scores.count(M) == expected_exact
        assert scores.count(M + 1) == 1
        assert len(scores) == expected_all
        comparisons.append(
            {
                "M": M,
                "d": d,
                "observed_exact_score_vector_orbits": scores.count(M),
                "predicted_exact_score_family_orbits": expected_exact,
                "observed_all_equality_vector_orbits": len(scores),
                "predicted_family_plus_uniform_orbits": expected_all,
            }
        )

    output = {
        "family": "x_h=((d-h)/sqrt(d),sqrt(d),sqrt(d),(d+h)/sqrt(d))",
        "parameter_range": "d>=1 and 1<=h<=floor(sqrt(d))",
        "cost": "4*sqrt(d)",
        "actual_floor_score": "6*d-1",
        "fixed_graph_demands": "(d-h,d-h,d-1,d,d+h,d+h)",
        "positive_log_KKT_multipliers": (
            "lambda_01=lambda_02=(d-h)/(2*sqrt(d)); "
            "lambda_13=lambda_23=(d+h)/(2*sqrt(d)); all others zero"
        ),
        "exhaustive_integer_identity_check_through_d": exhaustive_d,
        "exhaustive_family_vectors_checked": checked_vectors,
        "full_graph_comparison_range": [1, 100],
        "full_graph_comparisons": comparisons,
        "status": (
            "analytic construction for every d; finite audit confirms all equality vectors "
            "on M<=100 are exactly the floor(sqrt(d)) exact-score family orbits plus uniform"
        ),
    }
    out = HERE / "fixed_n4_r5_exact_score_family_audit.json"
    _ws.output_path(out).write_text(
        json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
