"""Audit the six residue-class closed-form candidate for fixed n=4.

The comparison is made against algebraic costs reconstructed from the stored
candidate descriptions at 160-digit precision.  Matching all rows certifies
that the *candidate table* has a compact closed form; it does not prove the
candidate is globally optimal outside the exhaustively enumerated range.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate
from math_ai.theory.fixed_n4_r4_family_identity_audit import r4_closed_cost

ROOT = _ws.project_root()
DEFAULT_INPUT = _ws.data_dir("results") / "fixed_n4_fast_candidates_10000_r4_family.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n4_closed_form_audit_10000.json"


def closed_cost(m: int, precision: int = 160) -> tuple[Decimal, str]:
    if m < 1:
        raise ValueError("this audit uses M>=1")
    q, residue = divmod(m, 6)
    with localcontext() as context:
        context.prec = precision + 24
        if residue == 0:
            value, label = 4 * Decimal(q).sqrt(), "r0"
        elif residue == 1:
            n = math.isqrt(q)
            if q <= n * (n + 1):
                value = Decimal(2 * (2 * q + n + 1)) / Decimal(q + n + 1).sqrt()
                label = "r1_same_square_class"
            else:
                value = 2 * (Decimal(q - n).sqrt() + Decimal(q + n + 1).sqrt())
                label = "r1_two_square_classes"
        elif residue == 2:
            value, label = 2 * Decimal(4 * q + 2).sqrt(), "r2"
        elif residue == 3:
            value = Decimal(4 * q + 3) / Decimal(q + 1).sqrt()
            label = "r3"
        elif residue == 4:
            value, _, branch = r4_closed_cost(q, precision=precision + 16)
            label = f"r4_{branch}"
        else:
            value, label = 4 * Decimal(q + 1).sqrt(), "r5_shared_with_successor"
        context.prec = precision
        return +value, label


def main(input_path: Path, output_path: Path) -> None:
    rows = list(csv.DictReader(_ws.open_input(input_path, encoding="utf-8", newline="")))
    failures = []
    branch_counts = Counter()
    maximum_error = Decimal(0)
    maximum_stored_error = Decimal(0)
    previous = Decimal("-Infinity")
    nonmonotone = []
    digest_lines = []
    for row in rows:
        m = int(row["M"])
        expected, label = closed_cost(m)
        _, reconstructed = exact_candidate(
            row["construction"], int(row["construction_score"]), precision=160
        )
        error = abs(expected - reconstructed)
        stored_error = abs(expected - Decimal(row["cost"]))
        maximum_error = max(maximum_error, error)
        maximum_stored_error = max(maximum_stored_error, stored_error)
        branch_counts[label] += 1
        if error > Decimal("1e-145"):
            failures.append(
                {
                    "M": m,
                    "branch": label,
                    "construction": row["construction"],
                    "expected": str(expected),
                    "reconstructed": str(reconstructed),
                    "absolute_error": str(error),
                }
            )
        if expected < previous:
            nonmonotone.append({"M": m, "previous": str(previous), "current": str(expected)})
        previous = expected
        digest_lines.append(f"{m},{label},{expected}")

    result = {
        "input": str(input_path),
        "input_sha256": hashlib.sha256(_ws.read_bytes(input_path)).hexdigest(),
        "rows": len(rows),
        "range": [int(rows[0]["M"]), int(rows[-1]["M"])],
        "branch_counts": dict(branch_counts),
        "maximum_exact_absolute_error": str(maximum_error),
        "maximum_rounded_csv_absolute_error": str(maximum_stored_error),
        "identity_failures": failures,
        "nonmonotone_closed_form_rows": nonmonotone,
        "all_10000_rows_match_at_145_digits": not failures and len(rows) == 10000,
        "closed_form_digest_sha256": hashlib.sha256("\n".join(digest_lines).encode()).hexdigest(),
        "actual_step_pattern_implied_by_formula": "M mod 6 != 5 (right boundary M=10000 excluded from this statement)",
        "status": "exact candidate-table identity audit; global optimality remains conjectural beyond full graph enumeration",
    }
    _ws.output_path(output_path).write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    main(args.input, args.output)
