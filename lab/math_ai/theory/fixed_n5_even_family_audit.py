"""Exact audit of the fixed-n=5 four-equal-plus-tail family.

For x=((sqrt(a))^4,c/sqrt(a)), the exact score and cost are
6a+4c and (4a+c)/sqrt(a).  This module proves the discrete minimizer
inside that family for every feasible even score and compares it with the
exploratory n=5 candidate envelope through M=1000.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path

DEFAULT_INPUT = _ws.data_dir("results") / "fixed_n5_candidates_m1000_d4000_k28.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n5_even_family_audit.json"


def best_four_plus_one(m: int) -> tuple[int, int] | None:
    """Return the unique minimizing (a,c) for exact even score m, if feasible."""
    if m <= 0 or m % 2:
        return None
    n = m // 2
    candidates = []
    for a in range(1, n // 3 + 1):
        residual = n - 3 * a
        if residual < 0 or residual % 2:
            continue
        c = residual // 2
        # Compare squared costs without floating point.  The common positive
        # factor 1/4 is irrelevant: T^2=(n^2/a+10n+25a)/4.
        candidates.append((n * n + (10 * n + 25 * a) * a, a, c))
    if not candidates:
        return None
    # The first component is a*T^2, so cross multiply rather than compare it
    # directly between different a values.
    best_a = candidates[0][1]
    best_c = candidates[0][2]
    for _, a, c in candidates[1:]:
        lhs = (n + 5 * a) ** 2 * best_a
        rhs = (n + 5 * best_a) ** 2 * a
        if lhs < rhs:
            best_a, best_c = a, c
    return best_a, best_c


def closed_parameters(m: int) -> tuple[int, int] | None:
    """Residue formula for the family minimizer (small infeasible scores excepted)."""
    if m <= 0 or m % 2:
        return None
    k, residue = divmod(m, 20)
    if residue == 0:
        return (2 * k, 2 * k) if k >= 1 else None
    if residue == 2:
        return (2 * k + 1, 2 * k - 1) if k >= 1 else None
    if residue == 4:
        return (2 * k, 2 * k + 1) if k >= 1 else None
    if residue == 6:
        return 2 * k + 1, 2 * k
    if residue == 8:
        return (2 * k, 2 * k + 2) if k >= 1 else None
    if residue == 10:
        return 2 * k + 1, 2 * k + 1
    if residue == 12:
        return 2 * k + 2, 2 * k
    if residue == 14:
        return 2 * k + 1, 2 * k + 2
    if residue == 16:
        return 2 * k + 2, 2 * k + 1
    if residue == 18:
        return (3, 0) if k == 0 else (2 * k + 1, 2 * k + 3)
    raise AssertionError(residue)


def cost(a: int, c: int, precision: int = 120) -> Decimal:
    with localcontext() as context:
        context.prec = precision + 24
        value = Decimal(4 * a + c) / Decimal(a).sqrt()
        context.prec = precision
        return +value


def main(input_path: Path, output_path: Path) -> None:
    rows = {
        int(row["M"]): row
        for row in csv.DictReader(_ws.open_input(input_path, encoding="utf-8", newline=""))
    }
    formula_failures = []
    envelope_failures = []
    feasible = 0
    digest = []
    for m in range(2, max(rows) + 1, 2):
        brute = best_four_plus_one(m)
        formula = closed_parameters(m)
        if brute != formula:
            formula_failures.append({"M": m, "brute": brute, "formula": formula})
            continue
        if formula is None:
            digest.append(f"{m}:infeasible")
            continue
        feasible += 1
        a, c = formula
        exact_score = 6 * a + 4 * c
        exact_cost = cost(a, c)
        stored = Decimal(rows[m]["cost"])
        error = abs(exact_cost - stored)
        if exact_score != m or error > Decimal("2e-13"):
            envelope_failures.append(
                {
                    "M": m,
                    "a": a,
                    "c": c,
                    "score": exact_score,
                    "family_cost": str(exact_cost),
                    "envelope_cost": str(stored),
                    "absolute_error": str(error),
                }
            )
        digest.append(f"{m}:{a}:{c}:{exact_cost}")

    result = {
        "input": str(input_path),
        "input_sha256": hashlib.sha256(_ws.read_bytes(input_path)).hexdigest(),
        "even_scores_checked": len(range(2, max(rows) + 1, 2)),
        "family_feasible_scores": feasible,
        "infeasible_small_even_scores": [
            m for m in range(2, max(rows) + 1, 2) if closed_parameters(m) is None
        ],
        "formula_vs_exact_discrete_minimization_failures": formula_failures,
        "family_vs_candidate_envelope_failures": envelope_failures,
        "all_feasible_even_rows_match_candidate_envelope": not formula_failures
        and not envelope_failures,
        "discrete_comparison_identity": (
            "For parity-compatible a, T(a+2)^2-T(a)^2 has the sign of "
            "25*a*(a+2)-N^2, where N=M/2.  Equality has no positive integer solution."
        ),
        "interpretation": (
            "Within the four-equal-plus-tail family the minimizer is unique.  Through M=1000 it "
            "matches every feasible even row of the exploratory envelope.  This does not prove "
            "global fixed-n=5 optimality or that every even M is a true actual step."
        ),
        "digest_sha256": hashlib.sha256("\n".join(digest).encode()).hexdigest(),
    }
    write_json_report(output_path, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    main(args.input, args.output)
