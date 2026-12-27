#!/usr/bin/env python3
"""Exact audit for equal-weight complete tail floor cells.

The cell has q tail variables with w < y_i y_j < w+1 on every pair,
where w is a positive integer.  Its score is K=w*C(q,2).  The open-tail
energy criterion is equivalent to

    w*q*(n-q) < 2*n.

For n>=4 and w>=2, this forces q in {n-1,n}; those cells produce only
residue zero modulo d_n.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from pathlib import Path

OUT = Path("research/patterns/fixed_n_equal_weight_clique_tail_cells.json")


def c2(k: int) -> int:
    return k * (k - 1) // 2


def main() -> None:
    failures: list[dict] = []
    rows: list[dict] = []
    for n in range(3, 102):
        d = math.gcd(c2(n), n - 1)
        accepted = []
        # w<=40 is more than enough to audit every bounded branch; q=n is
        # recorded symbolically as all positive weights.
        for q in range(2, n + 1):
            if q == n:
                accepted.append({"q": q, "weights": "all", "residues": [0]})
                continue
            weights = [w for w in range(1, 41) if w * q * (n - q) < 2 * n]
            # Direct energy inequality, checked independently.
            for w in range(1, 41):
                k = w * c2(q)
                direct = (n - 1) * w * q * q < 2 * n * (k + 1)
                reduced = w * q * (n - q) < 2 * n
                if direct != reduced:
                    failures.append({"n": n, "q": q, "w": w, "kind": "criterion"})
            if weights:
                accepted.append(
                    {
                        "q": q,
                        "weights": weights,
                        "residues": sorted({(w * c2(q)) % d for w in weights}),
                    }
                )

        if n >= 4:
            high_weight = []
            for item in accepted:
                if item["weights"] == "all":
                    high_weight.append((item["q"], "all"))
                else:
                    for w in item["weights"]:
                        if w >= 2:
                            high_weight.append((item["q"], w))
                            if item["q"] not in (n - 1, n):
                                failures.append(
                                    {"n": n, "q": item["q"], "w": w, "kind": "unexpected_w_ge_2"}
                                )
                            if (w * c2(item["q"])) % d != 0:
                                failures.append(
                                    {"n": n, "q": item["q"], "w": w, "kind": "nonzero_residue"}
                                )
            # q=n-1 has exactly w=1,2; q=n accepts every w.
            q_nm1 = next(item for item in accepted if item["q"] == n - 1)
            if q_nm1["weights"] != [1, 2]:
                failures.append({"n": n, "kind": "q_n_minus_1_weights", "got": q_nm1["weights"]})

        rows.append({"n": n, "d_n": d, "accepted": accepted})

    payload = {
        "criterion": "w*q*(n-q)<2n",
        "classification": (
            "for n>=4, every accepted cell with w>=2 has q=n-1 (only w=2) "
            "or q=n (all w), and contributes residue 0"
        ),
        "audit_range_n": [3, 101],
        "audit_range_w_for_finite_branches": [1, 40],
        "small_rows": rows[:10],
        "failures": failures,
        "passed": not failures,
    }
    _ws.output_path(OUT).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"output": str(OUT), "passed": not failures, "failures": len(failures)}))


if __name__ == "__main__":
    main()
