"""Exact-integer regression for FIXED_ODD_N_ARITHMETIC_STEPS.md."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

from fractions import Fraction
import hashlib
import json

OUTPUT = _ws.data_dir("results") / "fixed_odd_n_arithmetic_steps_audit.json"


def nearest_same_parity(numerator: int, denominator: int) -> int:
    """Nearest positive integer a to numerator/denominator with a == numerator mod 2."""
    parity = numerator & 1
    center = numerator // denominator
    candidates = [a for a in range(max(1, center - 4), center + 6) if (a & 1) == parity]
    return min(candidates, key=lambda a: (abs(denominator * a - numerator), a))


def main() -> None:
    failures = []
    checked = 0
    digest = []
    for n in range(3, 102, 2):
        m = (n - 1) // 2
        start = m**3 + n + 1
        for N in range(start, start + 10000):
            checked += 1
            a = nearest_same_parity(N, n)
            c_numerator = N - (n - 2) * a
            residual = N - n * a
            M = m * N
            score = m * (n - 2) * a + 2 * m * (c_numerator // 2)
            excess = Fraction(residual * residual, 4 * a)
            increment = Fraction(n, m)
            errors = []
            if a <= 0 or c_numerator < 0 or c_numerator % 2:
                errors.append("construction infeasible")
            if score != M:
                errors.append(f"score {score} != M {M}")
            if abs(residual) > n - 1:
                errors.append(f"residual {residual} exceeds n-1")
            if not excess < increment:
                errors.append(f"excess {excess} is not below increment {increment}")
            if errors:
                failures.append({"n": n, "m": m, "N": N, "a": a, "errors": errors})
            if N in (start, start + 9999):
                digest.append(f"{n}|{N}|{a}|{c_numerator//2}|{residual}|{excess}")

    # Sharper n=5 finite cases outside the uniform N>13 range.
    finite_n5 = [6, 10, 12, 14, 16, 20, 22, 24, 26]
    finite_checks = []
    for M in finite_n5:
        N = M // 2
        feasible = []
        for a in range(1, N // 3 + 1):
            if (N - 3 * a) % 2 == 0:
                c = (N - 3 * a) // 2
                excess = Fraction((N - 5 * a) ** 2, 4 * a)
                feasible.append((excess, a, c))
        excess, a, c = min(feasible)
        ok = excess < Fraction(5, 2) and 6 * a + 4 * c == M
        finite_checks.append({"M": M, "a": a, "c": c, "excess": str(excess), "strict": ok})
        if not ok:
            failures.append({"n": 5, "M": M, "errors": ["finite strict comparison failed"]})

    result = {
        "odd_dimensions": [3, 101],
        "N_values_per_dimension": 10000,
        "general_rows_checked": checked,
        "failures": failures,
        "all_general_rows_pass": not failures,
        "n5_additional_even_steps": finite_checks,
        "proof_role": "integer regression for algebraic identities and threshold inequalities; the markdown contains the proof",
        "digest_sha256": hashlib.sha256("\n".join(digest).encode()).hexdigest(),
    }
    write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
