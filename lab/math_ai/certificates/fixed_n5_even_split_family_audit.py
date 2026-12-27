#!/usr/bin/env python3
"""Exact no-loss repartition families tied with the fixed-n=5 4+1 vector."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")
from math_ai.certificates.fixed_n4_full_enum_55_100_audit import Surd, ZERO
from math_ai.theory.fixed_n5_four_plus_one_certificate import optimal_parameters


def score(parts: tuple[int, ...], a: int) -> int:
    return integer_floor_pair_score(parts, a)


def vector_key(parts: tuple[int, ...], a: int) -> tuple[str, ...]:
    root = Surd.sqrt_fraction(Fraction(a))
    return tuple(sorted((root.scale(Fraction(p, a)) if p else ZERO).text() for p in parts))


def predicted(M: int, a: int, c: int):
    target = (a, a, a, a, c)
    candidates = {vector_key(target, a): {"mechanisms": {"4+1"}, "parts": sorted(target)}}
    # Split one high numerator a and the tail c into b+e=a+c.
    # Cost is unchanged.  Score is unchanged iff floor(be/a)=c.
    for b in range(a + c + 1):
        e = a + c - b
        if b > e or b * e // a != c:
            continue
        parts = (a, a, a, b, e)
        assert score(parts, a) == M
        key = vector_key(parts, a)
        candidates.setdefault(key, {"mechanisms": set(), "parts": sorted(parts)})["mechanisms"].add(
            "3+1+1_split"
        )
    # A second exact repartition uses two highs and three equal lows b.
    # Equal cost forces c=3b-2a; equal score is again
    # floor(b^2/a)=2b-a, equivalently (b-a)^2<a.
    numerator = c + 2 * a
    if numerator % 3 == 0:
        b = numerator // 3
        if b >= 0 and b * b // a == 2 * b - a:
            parts = (a, a, b, b, b)
            assert score(parts, a) == M
            key = vector_key(parts, a)
            candidates.setdefault(key, {"mechanisms": set(), "parts": sorted(parts)})[
                "mechanisms"
            ].add("2+3_equal")
    return candidates


def main() -> None:
    low = json.loads(_ws.read_text(HERE / "fixed_n5_full_enum_1_35_audit.json", encoding="utf-8"))
    observed = {
        row["M"]: {tuple(cert["vector_orbit_key"]) for cert in row["equality_certificates"]}
        for row in low["rows"]
    }
    rows = []
    low_failures = []
    multiplicities = Counter()
    multi = []
    for M in range(6, 1001, 2):
        N = M // 2
        try:
            a, c, label = optimal_parameters(N)
        except ValueError:
            continue
        candidates = predicted(M, a, c)
        multiplicities[len(candidates)] += 1
        row = {
            "M": M,
            "a": a,
            "c": c,
            "family_label": label,
            "predicted_vector_multiplicity": len(candidates),
            "vectors": [
                {"key": list(key), "parts": item["parts"], "mechanisms": sorted(item["mechanisms"])}
                for key, item in sorted(candidates.items())
            ],
        }
        if M in observed:
            predicted_keys = set(candidates)
            row["observed_full_graph_vector_multiplicity"] = len(observed[M])
            row["exact_match_to_full_graph_census"] = predicted_keys == observed[M]
            if predicted_keys != observed[M]:
                low_failures.append(
                    {"M": M, "predicted": len(predicted_keys), "observed": len(observed[M])}
                )
        rows.append(row)
        if len(candidates) > 1:
            multi.append(M)
    output = {
        "range_even_M": [6, 1000],
        "split_identity": "b+e=a+c and floor(be/a)=c preserves both cost and score for (a,a,a,b,e)",
        "two_plus_three_identity": "c=3b-2a and floor(b^2/a)=2b-a (equiv (b-a)^2<a) preserves both for (a,a,b,b,b)",
        "predicted_multiplicity_histogram": dict(multiplicities),
        "multi_M_count": len(multi),
        "first_multi_M": multi[:100],
        "full_graph_comparison_range": [6, 34],
        "full_graph_comparison_failures": low_failures,
        "all_low_full_graph_vectors_explained": not low_failures,
        "rows": rows,
        "status": "exact same-cost feasible-construction multiplicity inside two no-loss repartition mechanisms; global-optimum multiplicity completeness only established by full graph scan at M<=35",
    }
    out = HERE / "fixed_n5_even_split_family_audit.json"
    write_json_report(out, output)
    print(
        json.dumps(
            {key: value for key, value in output.items() if key != "rows"},
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
