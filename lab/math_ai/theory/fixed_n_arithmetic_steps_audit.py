"""Exact rational regression for the general fixed-n arithmetic-step theorem."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

from fractions import Fraction
import hashlib
import json
import math

OUTPUT = _ws.data_dir("results") / "fixed_n_arithmetic_steps_audit.json"


def nearest_congruence(
    target_numerator: int, target_denominator: int, residue: int, modulus: int
) -> int:
    center = target_numerator // target_denominator
    choices = [a for a in range(max(1, center - 5), center + 7) if a % modulus == residue]
    return min(choices, key=lambda a: (abs(target_denominator * a - target_numerator), a))


def main() -> None:
    failures = []
    digest = []
    rows = 0
    for n in range(2, 101):
        r = n - 1
        d = math.gcd(r, math.comb(r, 2))
        A = math.comb(r, 2) // d
        B = r // d
        assert B in (1, 2) and math.gcd(A, B) == 1
        bound_error = Fraction(B * B * n, 4) + Fraction(B**3 * n * n * (n - 1), 64)
        bound_tail = Fraction(B * B * n * (n - 2), 8)
        start = (
            max(
                bound_error.numerator // bound_error.denominator,
                bound_tail.numerator // bound_tail.denominator,
            )
            + 2
        )
        inverse = pow(A, -1, B) if B > 1 else 0
        for N in range(start, start + 5000):
            rows += 1
            residue = (inverse * N) % B if B > 1 else 0
            a = nearest_congruence(2 * N, B * n, residue, B)
            c_numerator = N - A * a
            score = d * (A * a + B * (c_numerator // B))
            residual = 2 * N - B * n * a
            excess = Fraction(residual * residual, 4 * B * B * a)
            increment = Fraction(2 * n, n - 1)
            errors = []
            if a <= 0 or c_numerator < 0 or c_numerator % B:
                errors.append("infeasible a,c")
            if score != d * N:
                errors.append("score identity failed")
            if excess >= increment:
                errors.append(f"rounding excess {excess} >= next-layer increment {increment}")
            if errors:
                failures.append({"n": n, "N": N, "a": a, "errors": errors})
            if N in (start, start + 4999):
                digest.append(f"{n}|{d}|{A}|{B}|{N}|{a}|{c_numerator//B}|{residual}|{excess}")

    result = {
        "dimensions": [2, 100],
        "N_values_per_dimension": 5000,
        "rows_checked": rows,
        "failures": failures,
        "all_rows_pass": not failures,
        "proof_role": "exact-integer regression; the analytic proof is in FIXED_N_ARITHMETIC_STEPS.md",
        "digest_sha256": hashlib.sha256("\n".join(digest).encode()).hexdigest(),
    }
    write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
