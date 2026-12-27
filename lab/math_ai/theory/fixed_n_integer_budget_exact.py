#!/usr/bin/env python3
"""Integer-arithmetic audit for the balanced integer-budget theorem."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import json

OUT = _ws.data_dir("results") / "fixed_n_integer_budget_exact.json"


def balanced_pair_score(n: int, k: int) -> int:
    q, r = divmod(k, n)
    squares = (n - r) * q * q + r * (q + 1) * (q + 1)
    return (k * k - squares) // 2


def main() -> None:
    failures = []
    tested = 0
    residue_table = {}
    for n in range(2, 101):
        good_residues = [r for r in range(n) if r * (n - r) <= 2 * n]
        residue_table[str(n)] = good_residues
        if n <= 8 and good_residues != list(range(n)):
            failures.append({"n": n, "kind": "all_residues_expected", "got": good_residues})
        if n == 9 and good_residues == list(range(n)):
            failures.append({"n": n, "kind": "expected_first_unresolved_residues"})
        for k in range(0, 5001):
            q, r = divmod(k, n)
            p = balanced_pair_score(n, k)
            # 2n*(continuous upper - P) = r(n-r).
            lhs = (n - 1) * k * k - 2 * n * p
            if lhs != r * (n - r):
                failures.append({"n": n, "k": k, "kind": "variance_identity"})
            if r * (n - r) < 2 * n:
                floor_upper = ((n - 1) * k * k) // (2 * n)
                if p != floor_upper:
                    failures.append(
                        {
                            "n": n,
                            "k": k,
                            "kind": "floor_identity",
                            "P": p,
                            "floor_upper": floor_upper,
                        }
                    )
            elif r * (n - r) == 2 * n:
                upper_num = (n - 1) * k * k
                if upper_num % (2 * n) != 0:
                    failures.append({"n": n, "k": k, "kind": "boundary_upper_not_integer"})
                elif p != upper_num // (2 * n) - 1:
                    failures.append({"n": n, "k": k, "kind": "boundary_minus_one", "P": p})
            tested += 1

    payload = {
        "theorem_condition": "r(n-r)<=2n for k=nq+r",
        "conclusion": (
            "the balanced vector is optimal; for strict inequality F=floor(U), "
            "while at equality F=U-1"
        ),
        "all_integer_budgets_dimensions": [2, 3, 4, 5, 6, 7, 8],
        "first_equality_boundary": {"n": 8, "r": 4, "variance_gap": "1 exactly", "F": "U-1"},
        "first_unresolved_by_this_theorem": {"n": 9, "residues": [4, 5]},
        "audit_n": [2, 100],
        "audit_k": [0, 5000],
        "tested_pairs": tested,
        "good_residue_table_n2_16": {k: residue_table[k] for k in map(str, range(2, 17))},
        "failures": failures,
        "passed": not failures,
    }
    write_json(OUT, payload, ensure_ascii=False, indent=2, trailing_newline=True)
    print(
        json.dumps(
            {
                "output": str(_ws.output_path(OUT)),
                "tested": tested,
                "passed": not failures,
                "failures": len(failures),
            }
        )
    )


if __name__ == "__main__":
    main()
