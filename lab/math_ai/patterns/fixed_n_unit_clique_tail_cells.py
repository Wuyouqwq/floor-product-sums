#!/usr/bin/env python3
"""Exact audit for unit-clique open tail cells in fixed dimension n.

For q tail offsets in the open cell y_i y_j in (1, 2), the tail score is
K = C(q, 2).  The open-tail theorem applies exactly when

    q^2 < (2n/(n-1)) * (K+1),

equivalently q^2 - n q + 2n > 0.

This script performs only integer arithmetic and records the induced residue
classes modulo d_n = gcd(C(n,2), n-1).
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from pathlib import Path

OUT = Path("research/patterns/fixed_n_unit_clique_tail_cells.json")


def choose2(k: int) -> int:
    return k * (k - 1) // 2


def dimension_row(n: int) -> dict:
    modulus = math.gcd(choose2(n), n - 1)
    cells = []
    for q in range(2, n + 1):
        k = choose2(q)
        margin = q * q - n * q + 2 * n
        direct_margin = 2 * n * (k + 1) - (n - 1) * q * q
        assert margin == direct_margin
        if margin > 0:
            cells.append(
                {
                    "q": q,
                    "K": k,
                    "residue": k % modulus,
                    "integer_margin": margin,
                }
            )
    return {
        "n": n,
        "d_n": modulus,
        "open_q": [c["q"] for c in cells],
        "residues": sorted({c["residue"] for c in cells}),
        "cells": cells,
    }


def main() -> None:
    rows = [dimension_row(n) for n in range(3, 102)]
    failures = []
    expected_q = None
    for row in rows:
        n = row["n"]
        if n >= 9:
            expected_q = [2, n - 2, n - 1, n]
            if row["open_q"] != expected_q:
                failures.append(
                    {
                        "n": n,
                        "kind": "open_q",
                        "got": row["open_q"],
                        "expected": expected_q,
                    }
                )
            if row["residues"] != [0, 1]:
                failures.append(
                    {
                        "n": n,
                        "kind": "residues",
                        "got": row["residues"],
                        "expected": [0, 1],
                    }
                )

        expected_modulus = (n - 1) // 2 if n % 2 else n - 1
        if row["d_n"] != expected_modulus:
            failures.append(
                {
                    "n": n,
                    "kind": "modulus",
                    "got": row["d_n"],
                    "expected": expected_modulus,
                }
            )

    payload = {
        "statement": {
            "cell": "q equal tail coordinates in the open floor cell 1<y_i*y_j<2",
            "K": "q(q-1)/2",
            "criterion": "q^2-nq+2n>0",
            "modulus": "gcd(C(n,2),n-1)",
            "n_ge_9_open_q": ["2", "n-2", "n-1", "n"],
            "n_ge_9_residues": [0, 1],
        },
        "special_dimensions": {str(n): rows[n - 3] for n in range(3, 13)},
        "audit_range": [3, 101],
        "failures": failures,
        "passed": not failures,
    }
    _ws.output_path(OUT).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"output": str(OUT), "passed": not failures, "failures": len(failures)}))


if __name__ == "__main__":
    main()
