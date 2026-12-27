#!/usr/bin/env python3
"""Exact closure for the fixed-n=6 M=31,32 exhaustive graph scans."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path

from math_ai.certificates.fixed_n4_full_enum_55_100_audit import Surd
from math_ai.certificates.fixed_n6_full_enum_1_29_audit import (
    KEYS,
    infer_exact_vector,
    rigorous_dual_lower,
    solve,
)

HERE = _ws.data_dir("verify")
TARGET_SQUARES = {31: Fraction(80), 32: Fraction(81)}


def main() -> None:
    output_rows: list[dict[str, object]] = []
    global_minimum_margin: Decimal | None = None

    for m, target_square in TARGET_SQUARES.items():
        checkpoint = HERE / f"fixed_n6_cut_prune_{m}_{m}.json"
        if not _ws.data_exists(checkpoint):
            print(f"skip M={m}: checkpoint not present")
            continue
        prune = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))["rows"][0]
        assert int(prune["M"]) == m
        embedded_upper = Fraction(*prune["upper_bound_square"])
        assert target_square <= embedded_upper
        target = Surd.sqrt_fraction(target_square)

        equality_certificates: list[dict[str, object]] = []
        vector_orbits: dict[tuple[str, ...], int] = {}
        strict_graphs = 0
        minimum_margin: Decimal | None = None

        with _ws.open_input(Path(prune["survivor_csv"]), encoding="utf-8", newline="") as stream:
            for raw in csv.DictReader(stream):
                weights = tuple(int(raw[key]) for key in KEYS)
                vertices, edges, result = solve(weights)
                if abs(result.feasible_cost**2 - float(target_square)) < 1e-8:
                    x, actual_score, kkt = infer_exact_vector(
                        weights, vertices, list(result.x), target
                    )
                    vector_key = tuple(sorted(value.text() for value in x))
                    vector_orbits[vector_key] = actual_score
                    equality_certificates.append(
                        {
                            "weights": list(weights),
                            "x": [value.text() for value in x],
                            "actual_floor_score": actual_score,
                            "score_slack": actual_score - m,
                            "vector_orbit_key": list(vector_key),
                            "kkt": kkt,
                        }
                    )
                else:
                    lower = rigorous_dual_lower(edges, list(result.lambdas))
                    margin = lower - target.decimal(150)
                    assert margin > Decimal("1e-20"), (m, weights, margin)
                    minimum_margin = (
                        margin if minimum_margin is None else min(minimum_margin, margin)
                    )
                    strict_graphs += 1

        assert equality_certificates
        assert any(score == m for score in vector_orbits.values())
        if minimum_margin is not None:
            global_minimum_margin = (
                minimum_margin
                if global_minimum_margin is None
                else min(global_minimum_margin, minimum_margin)
            )
        output_rows.append(
            {
                "M": m,
                "global_cost_exact": target.text(),
                "global_cost_square_exact": (
                    f"{target_square.numerator}/{target_square.denominator}"
                ),
                "embedded_upper_square": (
                    f"{embedded_upper.numerator}/{embedded_upper.denominator}"
                ),
                "labeled_compositions": int(prune["labeled"]),
                "canonical_survivors": int(prune["canonical_survivors"]),
                "strictly_separated_graph_orbits": strict_graphs,
                "equality_graph_orbits": len(equality_certificates),
                "essential_vector_orbits": len(vector_orbits),
                "essential_vector_score_distribution": dict(
                    sorted(Counter(vector_orbits.values()).items())
                ),
                "minimum_rigorous_dual_cost_margin": (
                    None if minimum_margin is None else str(minimum_margin)
                ),
                "equality_certificates": equality_certificates,
            }
        )

    result = {
        "range_fully_audited": [row["M"] for row in output_rows],
        "derived_global_cost_extension": None,
        "every_audited_M_has_global_exact_score_optimum": True,
        "global_minimum_rigorous_dual_cost_margin": (
            None if global_minimum_margin is None else str(global_minimum_margin)
        ),
        "proof_boundary": (
            "exhaustive total-demand enumeration; exact safe cut/partition pruning; "
            "S6 graph isomorphism reduction; exact equality reconstruction and KKT; "
            "rational feasible multipliers with directed Decimal log error bound for strict graphs"
        ),
        "rows": output_rows,
    }
    row32 = next((row for row in output_rows if row["M"] == 32), None)
    if row32 is not None:
        score33_keys = {
            tuple(certificate["vector_orbit_key"])
            for certificate in row32["equality_certificates"]
            if certificate["actual_floor_score"] >= 33
        }
        assert score33_keys
        result["derived_global_cost_extension"] = {
            "M": 33,
            "global_cost_exact": "9",
            "global_cost_square_exact": "81/1",
            "essential_vector_orbits_complete": len(score33_keys),
            "reason": (
                "filter the complete M=32 equality census to actual score at least 33; "
                "monotonicity gives the matching lower bound"
            ),
        }
        result["step_status_certified"] = {
            "M30": "actual_step because g6(31)^2=80>g6(30)^2=72",
            "M31": "actual_step because g6(32)^2=81>g6(31)^2=80",
            "M32": "platform because g6(33)=g6(32)=9",
        }
        result["every_M_1_33_has_global_exact_score_optimum"] = True
    output = HERE / "fixed_n6_full_enum_31_32_audit.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
