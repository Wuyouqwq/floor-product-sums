"""Independent high-precision audit of an exploratory fixed-n=5 envelope.

Every stored row is reconstructed from its textual witness.  Integer scores
are recomputed exactly and algebraic costs are recomputed with Decimal square
roots.  The script deliberately does *not* claim that the candidate envelope
is globally optimal.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import re

from math_ai.theory.fixed_n4_closed_form_audit import closed_cost as fixed_n4_closed_cost

DEFAULT_INPUT = _ws.data_dir("results") / "fixed_n5_candidates_m1000_d4000_k28.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n5_candidates_m1000_d4000_k28.audit.json"


def decimal_sqrt(value: int, precision: int) -> Decimal:
    with localcontext() as context:
        context.prec = precision + 24
        root = Decimal(value).sqrt()
        context.prec = precision
        return +root


def reconstruct(
    description: str, advertised_score: int, precision: int = 120
) -> tuple[int, Decimal, str]:
    """Return the exact score, high-precision cost, and witness kind."""
    if description.startswith("common:"):
        match = re.fullmatch(r"common:d=(\d+):q=([0-9,]+)", description)
        if not match:
            raise ValueError(f"malformed common witness: {description}")
        denominator = int(match.group(1))
        parts = tuple(int(item) for item in match.group(2).split(","))
        if len(parts) != 5 or any(item <= 0 for item in parts):
            raise ValueError(f"common witness must contain five positive parts: {description}")
        score = integer_floor_pair_score(parts, denominator)
        with localcontext() as context:
            context.prec = precision + 24
            cost = Decimal(sum(parts)) / Decimal(denominator).sqrt()
            context.prec = precision
            return score, +cost, "common"

    match = re.fullmatch(r"mixed_(\d+)x(\d+):a=(\d+):b=(\d+)", description)
    if match:
        k, ell, a, b = map(int, match.groups())
        if k + ell != 5 or min(k, ell, a, b) <= 0:
            raise ValueError(f"invalid mixed witness: {description}")
        score = math.comb(k, 2) * a + math.comb(ell, 2) * b + k * ell * math.isqrt(a * b)
        with localcontext() as context:
            context.prec = precision + 24
            cost = Decimal(k) * Decimal(a).sqrt() + Decimal(ell) * Decimal(b).sqrt()
            context.prec = precision
            return score, +cost, f"mixed_{k}x{ell}"

    match = re.fullmatch(r"same_(\d+)x(\d+):a=(\d+):c=(\d+)", description)
    if match:
        k, ell, a, c = map(int, match.groups())
        if k + ell != 5 or min(k, ell, a, c) <= 0:
            raise ValueError(f"invalid same-class witness: {description}")
        score = math.comb(k, 2) * a + k * ell * c + math.comb(ell, 2) * (c * c // a)
        with localcontext() as context:
            context.prec = precision + 24
            cost = Decimal(k * a + ell * c) / Decimal(a).sqrt()
            context.prec = precision
            return score, +cost, f"same_{k}x{ell}"

    if description == "support4_closed_candidate":
        # The fixed-n=4 closed-form audit separately reconstructs an exact-score
        # four-coordinate witness for every positive score.  Appending a zero
        # embeds it in dimension five without changing either score or cost.
        cost, branch = fixed_n4_closed_cost(advertised_score, precision=precision)
        return advertised_score, cost, f"support4_{branch}"

    raise ValueError(f"unknown witness: {description}")


def main(input_path: Path, output_path: Path, precision: int = 120) -> None:
    rows = list(csv.DictReader(_ws.open_input(input_path, encoding="utf-8", newline="")))
    failures: list[dict[str, object]] = []
    kind_counts: Counter[str] = Counter()
    score_surpluses: Counter[int] = Counter()
    maximum_cost_error = Decimal(0)
    previous_cost = Decimal("-Infinity")
    previous_m = 0
    digest_lines: list[str] = []

    for expected_m, row in enumerate(rows, start=1):
        m = int(row["M"])
        advertised_score = int(row["construction_score"])
        description = row["construction"]
        stored_cost = Decimal(row["cost"])
        row_errors: list[str] = []
        try:
            score, cost, kind = reconstruct(description, advertised_score, precision=precision)
        except (
            Exception
        ) as exc:  # keep a complete audit report instead of aborting at the first bad row
            failures.append(
                {"M": m, "construction": description, "errors": [f"parse/reconstruction: {exc}"]}
            )
            continue

        if m != expected_m:
            row_errors.append(f"nonconsecutive M: expected {expected_m}, got {m}")
        if m <= previous_m:
            row_errors.append(f"M is not strictly increasing after {previous_m}")
        if score != advertised_score:
            row_errors.append(f"score mismatch: exact {score}, advertised {advertised_score}")
        if score < m:
            row_errors.append(f"witness is infeasible for threshold: score {score} < M {m}")
        if cost < previous_cost:
            row_errors.append(f"threshold cost decreases: {cost} < {previous_cost}")

        cost_error = abs(cost - stored_cost)
        maximum_cost_error = max(maximum_cost_error, cost_error)
        # CSV stores 17 significant decimal digits.  This is much tighter than
        # the tolerance below for all costs in this input range.
        if cost_error > Decimal("2e-13"):
            row_errors.append(f"stored cost error {cost_error} exceeds 2e-13")

        kind_counts[kind] += 1
        score_surpluses[score - m] += 1
        previous_cost = cost
        previous_m = m
        digest_lines.append(f"{m}|{score}|{kind}|{cost}|{description}")
        if row_errors:
            failures.append(
                {
                    "M": m,
                    "construction": description,
                    "stored_cost": str(stored_cost),
                    "recomputed_cost": str(cost),
                    "errors": row_errors,
                }
            )

    # A row is an actual candidate plateau endpoint exactly when the next row
    # has strictly larger reconstructed cost.  This census is descriptive only.
    reconstructed = []
    for row in rows:
        score, cost, kind = reconstruct(
            row["construction"], int(row["construction_score"]), precision=precision
        )
        reconstructed.append((int(row["M"]), score, cost, kind))
    endpoints = [
        m
        for (m, _, cost, _), (_, _, next_cost, _) in zip(reconstructed, reconstructed[1:])
        if cost < next_cost
    ]
    endpoint_residues = Counter(m % 10 for m in endpoints)
    swallowed = [
        m
        for (m, _, cost, _), (_, _, next_cost, _) in zip(reconstructed, reconstructed[1:])
        if cost == next_cost
    ]

    result = {
        "input": str(input_path),
        "input_sha256": hashlib.sha256(_ws.read_bytes(input_path)).hexdigest(),
        "rows": len(rows),
        "range": [int(rows[0]["M"]), int(rows[-1]["M"])],
        "precision_digits": precision,
        "witness_kind_counts": dict(sorted(kind_counts.items())),
        "score_surplus_histogram": {
            str(key): value for key, value in sorted(score_surpluses.items())
        },
        "candidate_endpoints_before_right_boundary": len(endpoints),
        "endpoint_residues_mod_10": {
            str(key): value for key, value in sorted(endpoint_residues.items())
        },
        "swallowed_thresholds_before_right_boundary": len(swallowed),
        "all_swallowed_thresholds_are_odd": all(m % 2 == 1 for m in swallowed),
        "maximum_csv_cost_absolute_error": str(maximum_cost_error),
        "failures": failures,
        "all_rows_exact_score_feasible_and_monotone": not failures and len(rows) == 1000,
        "reconstruction_digest_sha256": hashlib.sha256(
            "\n".join(digest_lines).encode()
        ).hexdigest(),
        "evidence_boundary": (
            "This certifies the stored constructions and their candidate threshold ordering only. "
            "It does not prove global optimality, search completeness, or convergence in d/K."
        ),
    }
    write_json_report(output_path, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--precision", type=int, default=120)
    args = parser.parse_args()
    main(args.input, args.output, precision=args.precision)
