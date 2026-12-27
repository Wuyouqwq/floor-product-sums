"""High-precision identity audit for the fixed-n=4 residue-four family.

For ``M=6q+4`` the candidate table empirically collapses to a two-branch
closed form.  This script compares that form against the exact algebraic
cost reconstructed from every stored candidate, rather than against the
rounded CSV cost.

This is an identity/candidate audit.  It is not a lower-bound proof over all
integer demand graphs.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate

ROOT = _ws.project_root()
DEFAULT_INPUT = _ws.data_dir("results") / "fixed_n4_fast_candidates_10000_r4_family.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n4_r4_family_identity_audit.json"


def r4_closed_cost(q: int, precision: int = 160) -> tuple[Decimal, int, str]:
    """Return the conjectural residue-four cost, winning k, and branch."""
    if q < 0:
        raise ValueError("q must be nonnegative")
    n = math.isqrt(q)
    with localcontext() as context:
        context.prec = precision + 24
        Q = Decimal(q + 1)
        if q >= 1 and q < n * (n + 1):
            k = n
            a = Decimal(q + k + 1)
            numerator = 4 * Q * Q + 2 * Decimal(k) * Q - Decimal(k * k)
            value = numerator / (Q * a.sqrt())
            branch = "tight_cd"
        else:
            # This also handles q=0: k=1 gives 5/sqrt(2).
            k = n + 1
            a = Decimal(q + k + 1)
            value = Decimal(4 * q + 2 * k + 3) / a.sqrt()
            branch = "slack_cd"
        context.prec = precision
        return +value, k, branch


def main(input_path: Path, output_path: Path) -> None:
    rows = list(csv.DictReader(_ws.open_input(input_path, encoding="utf-8", newline="")))
    checked = []
    failures = []
    branch_counts: dict[str, int] = {}
    construction_counts: dict[str, int] = {}
    maximum_error = Decimal(0)
    maximum_stored_error = Decimal(0)
    for row in rows:
        m = int(row["M"])
        if m % 6 != 4:
            continue
        q = (m - 4) // 6
        closed, k, branch = r4_closed_cost(q)
        _, reconstructed = exact_candidate(
            row["construction"], int(row["construction_score"]), precision=160
        )
        error = abs(closed - reconstructed)
        stored_error = abs(closed - Decimal(row["cost"]))
        maximum_error = max(maximum_error, error)
        maximum_stored_error = max(maximum_stored_error, stored_error)
        kind = row["construction"].split(":", 1)[0]
        branch_counts[branch] = branch_counts.get(branch, 0) + 1
        construction_counts[kind] = construction_counts.get(kind, 0) + 1
        if error > Decimal("1e-145"):
            failures.append(
                {
                    "M": m,
                    "q": q,
                    "k": k,
                    "branch": branch,
                    "construction": row["construction"],
                    "closed": str(closed),
                    "reconstructed": str(reconstructed),
                    "absolute_error": str(error),
                }
            )
        checked.append((m, q, k, branch, kind))

    digest_payload = "\n".join(
        f"{m},{q},{k},{branch},{kind}" for m, q, k, branch, kind in checked
    ).encode("utf-8")
    result = {
        "input": str(input_path),
        "input_sha256": hashlib.sha256(_ws.read_bytes(input_path)).hexdigest(),
        "residue_four_rows": len(checked),
        "q_range": [min(q for _, q, *_ in checked), max(q for _, q, *_ in checked)],
        "branch_counts": branch_counts,
        "stored_construction_kind_counts": construction_counts,
        "maximum_exact_absolute_error": str(maximum_error),
        "maximum_rounded_csv_absolute_error": str(maximum_stored_error),
        "identity_failures": failures,
        "all_rows_match_closed_form_at_145_digits": not failures,
        "identity_digest_sha256": hashlib.sha256(digest_payload).hexdigest(),
        "closed_form": {
            "n": "floor(sqrt(q))",
            "branch_1_domain": "q>=1 and n^2 <= q < n(n+1), k=n",
            "branch_1": "[4(q+1)^2+2k(q+1)-k^2]/[(q+1)sqrt(q+k+1)]",
            "branch_2_domain": "n(n+1) <= q < (n+1)^2, k=n+1; also q=0",
            "branch_2": "(4q+2k+3)/sqrt(q+k+1)",
        },
        "status": "exact candidate identity audit; not a global lower-bound proof",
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
