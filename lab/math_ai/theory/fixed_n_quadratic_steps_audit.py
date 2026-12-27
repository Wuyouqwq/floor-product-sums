"""Exact-integer regression for FIXED_N_QUADRATIC_STEPS.md."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

from fractions import Fraction
import hashlib
import json

OUTPUT = _ws.data_dir("results") / "fixed_n_quadratic_steps_audit.json"


def main() -> None:
    failures = []
    diagonal_rows = 0
    general_rows = 0
    digest = []
    for n in range(2, 101):
        cn = n * (n - 1) // 2
        cn1 = (n - 1) * (n - 2) // 2
        increment = Fraction(2 * n, n - 1)
        for k in range(1, 10001):
            for sign in (-1, 1):
                m = cn * k * k + 2 * sign * (n - 1) * k + 1
                if m <= 0:
                    continue
                diagonal_rows += 1
                cost = n * k + 2 * sign
                score = cn * k * k + 2 * sign * (n - 1) * k + 1
                errors = []
                if score != m:
                    errors.append("diagonal score identity")
                if cost * cost >= increment * (m + 1):
                    errors.append("diagonal strict lower-bound comparison")
                if errors:
                    failures.append({"n": n, "k": k, "sign": sign, "errors": errors})
            if k in (1, 10000):
                digest.append(f"D|{n}|{k}|{cn*k*k-2*(n-1)*k+1}|{cn*k*k+2*(n-1)*k+1}")

        # A deterministic finite grid for the two-parameter identity and factorization.
        for u in range(1, 101):
            for v in range(u, 101):
                if Fraction(u, v) + Fraction(v, u) >= Fraction(2 * (n + 1), n - 1):
                    continue
                a = u * v
                for sign in (-1, 1):
                    m = cn * a + sign * (n - 1) * (u + v) + 1
                    if m <= 0:
                        continue
                    general_rows += 1
                    cost_square = Fraction((n * a + sign * (u + v)) ** 2, a)
                    factor_left = cn * m + cn1
                    factor_right = (cn * u + sign * (n - 1)) * (cn * v + sign * (n - 1))
                    errors = []
                    if factor_left != factor_right:
                        errors.append("factor identity")
                    if cost_square >= increment * (m + 1):
                        errors.append("general strict lower-bound comparison")
                    if errors:
                        failures.append({"n": n, "u": u, "v": v, "sign": sign, "errors": errors})

    result = {
        "dimensions": [2, 100],
        "diagonal_k_range": [1, 10000],
        "diagonal_rows_checked": diagonal_rows,
        "general_uv_box": [1, 100],
        "general_admissible_signed_rows_checked": general_rows,
        "failures": failures,
        "all_rows_pass": not failures,
        "proof_role": "exact rational/integer regression; the markdown contains the analytic proof",
        "digest_sha256": hashlib.sha256("\n".join(digest).encode()).hexdigest(),
    }
    write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
