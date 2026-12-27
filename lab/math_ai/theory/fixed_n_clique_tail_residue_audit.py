from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import json
import math


def main() -> None:
    rows = []
    failures = []
    for n in range(3, 101):
        c = n * (n - 1) // 2
        d = math.gcd(c, n - 1)
        valid = [q for q in range(1, n + 1) if q * q - n * q + 2 * n > 0]
        if n <= 7:
            expected = list(range(1, n + 1))
        elif n == 8:
            expected = [q for q in range(1, 9) if q != 4]
        else:
            expected = [1, 2, n - 2, n - 1, n]
        if valid != expected:
            failures.append(
                {"n": n, "type": "q_classification", "valid": valid, "expected": expected}
            )
        residues = sorted({math.comb(q, 2) % d for q in valid})
        expected_residues = [0, 1, 3] if n in (6, 8) else list(range(d)) if d == 1 else [0, 1]
        if residues != expected_residues:
            failures.append(
                {
                    "n": n,
                    "type": "residue_classification",
                    "residues": residues,
                    "expected": expected_residues,
                }
            )
        # Exact square-scale construction: a=r^2, b_i=r, all tail floors are one.
        r = 37
        a = r * r
        for q in valid:
            k = math.comb(q, 2)
            s = q * r
            score = c * a + (n - 1) * s + k
            cost_numerator = n * a + s
            lhs = (n - 1) * cost_numerator * cost_numerator
            rhs = 2 * n * (score + 1) * a
            if not lhs < rhs:
                failures.append({"n": n, "q": q, "type": "strict_step_inequality"})
        rows.append({"n": n, "d_n": d, "valid_q": valid, "eventual_residues_mod_d": residues})
    result = {
        "n_range": [3, 100],
        "rows": rows,
        "failures": failures,
        "all_pass": not failures,
        "small_template_probe": {
            "D_max": 30,
            "sum_q_max": 30,
            "states": 747942,
            "extra_residue_dimensions": [6, 8],
        },
        "proof_role": "exact algebraic regression; eventual interval coverage is proved in FIXED_N_CLIQUE_TAIL_RESIDUES.md",
    }
    write_json(
        _ws.data_dir("results") / "fixed_n_clique_tail_residue_audit.json",
        result,
        indent=2,
        ensure_ascii=False,
        trailing_newline=True,
    )
    print(
        json.dumps(
            {
                "n_range": result["n_range"],
                "failures": failures,
                "all_pass": not failures,
                "special": [rows[3], rows[5]],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
