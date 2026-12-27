"""Exact certificate for the fixed-n=5 four-plus-one squareclass family.

The family consists of four copies of sqrt(a) and one c/sqrt(a).  This script
derives and audits the optimal integer parameter for every even exact score,
checks the mod-20 branch table, proves strict family threshold steps, and only
then cross-checks the existing M<=1000 candidate envelope.

The algebra proves optimality inside this restricted family, not among all
five-variable vectors or all integer demand graphs.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
from decimal import Decimal, getcontext
import hashlib
import json
from pathlib import Path

HERE = _ws.data_dir("results")

from math_ai.theory.fixed_n5_candidate_audit import reconstruct  # noqa: E402
from math_ai.theory.fixed_n5_report_io import write_json_report  # noqa: E402

INPUT = HERE / "fixed_n5_candidates_m1000_d4000_k28.csv"
OUT = HERE / "fixed_n5_four_plus_one_certificate.json"
getcontext().prec = 160

J_BY_N_MOD_10 = (0, 1, 0, 1, 0, 1, 2, 1, 2, 1)

# If H_s(q)^2 is compared with H_{s+1}(q)^2 after clearing positive
# denominators, these are [constant, q, q^2] of next-minus-current.
STEP_CROSS_POLYNOMIALS = (
    (0, 72, 80),
    (4, 16, 80),
    (-4, 40, 80),
    (16, 64, 80),
    (-16, 8, 80),
    (56, 152, 80),
    (32, 96, 80),
    (36, 120, 80),
    (68, 144, 80),
    (8, 88, 80),
)


def optimal_parameters(N: int) -> tuple[int, int, str]:
    """Return a,c,label for exact family score M=2N."""
    if N <= 0:
        raise ValueError("N must be positive")
    if N in (1, 2, 4):
        raise ValueError("no positive-a, nonnegative-c exact family member")
    if N == 3:
        return 1, 0, "small_M6"
    if N == 9:
        return 3, 0, "small_M18_exception"
    q, s = divmod(N, 10)
    j = J_BY_N_MOD_10[s]
    a = 2 * q + j
    c_numerator = N - 3 * a
    if a <= 0 or c_numerator < 0 or c_numerator % 2:
        raise AssertionError((N, a, c_numerator))
    return a, c_numerator // 2, f"r{2*s:02d}"


def score(a: int, c: int) -> int:
    return 6 * a + 4 * c


def cost(N: int, a: int) -> Decimal:
    return Decimal(N + 5 * a) / (2 * Decimal(a).sqrt())


def rational_cost_square(N: int, a: int) -> tuple[int, int]:
    return (N + 5 * a) ** 2, 4 * a


def compare_rationals(left: tuple[int, int], right: tuple[int, int]) -> int:
    cross = left[0] * right[1] - right[0] * left[1]
    return (cross > 0) - (cross < 0)


def main() -> None:
    # Direct exact all-parameter regression well beyond the stored table.
    parameter_failures = []
    bracket_failures = []
    digest_lines = []
    N_MAX = 10_000_000
    for N in range(5, N_MAX + 1):
        a, c, label = optimal_parameters(N)
        if score(a, c) != 2 * N:
            parameter_failures.append({"N": N, "a": a, "c": c, "kind": "score"})
            break
        # Adjacent-lattice comparison is exact:
        # H_N(a)<=H_N(a+2) iff N^2<=25a(a+2).
        if a >= 3 and not (N * N > 25 * (a - 2) * a):
            bracket_failures.append({"N": N, "a": a, "side": "left"})
            break
        if N * N >= 25 * a * (a + 2):
            bracket_failures.append({"N": N, "a": a, "side": "right"})
            break
        digest_lines.append(f"{N},{a},{c},{label}")

    # Exact finite full-lattice check, including feasibility c>=0.
    exhaustive_failures = []
    for N in range(5, 5001):
        a, c, _ = optimal_parameters(N)
        expected = rational_cost_square(N, a)
        for candidate_a in range(1, N // 3 + 1):
            if candidate_a % 2 != N % 2:
                continue
            candidate_c = (N - 3 * candidate_a) // 2
            if compare_rationals(rational_cost_square(N, candidate_a), expected) < 0:
                exhaustive_failures.append(
                    {
                        "N": N,
                        "expected_a": a,
                        "candidate_a": candidate_a,
                        "candidate_c": candidate_c,
                    }
                )
                break
        if exhaustive_failures:
            break

    # Strict family steps H(N+1)>H(N).  q>=1 follows from the ten positive
    # cross polynomials; N=5..10 and the N=9 exception are checked directly.
    step_polynomial_failures = []
    for s, coefficients in enumerate(STEP_CROSS_POLYNOMIALS):
        c0, c1, c2 = coefficients
        q_min = 1
        for q in (q_min, q_min + 1, 10, 1000, 1_000_000):
            value = c0 + c1 * q + c2 * q * q
            if value <= 0:
                step_polynomial_failures.append({"s": s, "q": q, "value": value})
    small_step_failures = []
    for N in range(5, 10):
        a, _, _ = optimal_parameters(N)
        next_a, _, _ = optimal_parameters(N + 1)
        if compare_rationals(rational_cost_square(N + 1, next_a), rational_cost_square(N, a)) <= 0:
            small_step_failures.append({"N": N})

    # Cross-check the current candidate table at high precision.  This does
    # not enter the restricted-family proof.
    rows = list(csv.DictReader(_ws.open_input(INPUT, encoding="utf-8", newline="")))
    reconstructed = {}
    for row in rows:
        m = int(row["M"])
        exact_score, exact_cost, kind = reconstruct(
            row["construction"], int(row["construction_score"]), precision=140
        )
        reconstructed[m] = (exact_score, exact_cost, kind, row["construction"])

    table_identity_failures = []
    family_identity_even_M = []
    for m in range(2, 1001, 2):
        N = m // 2
        try:
            a, c, label = optimal_parameters(N)
        except ValueError:
            continue
        family_cost = cost(N, a)
        table_cost = reconstructed[m][1]
        error = abs(family_cost - table_cost)
        if error > Decimal("1e-125"):
            table_identity_failures.append({"M": m, "a": a, "c": c, "error": str(error)})
        else:
            family_identity_even_M.append(m)

    even_endpoint_failures = []
    even_endpoints = []
    for m in range(2, 1000, 2):
        if reconstructed[m][1] < reconstructed[m + 1][1]:
            even_endpoints.append(m)
        else:
            even_endpoint_failures.append(
                {"M": m, "cost": str(reconstructed[m][1]), "next": str(reconstructed[m + 1][1])}
            )

    branches = []
    for s, j in enumerate(J_BY_N_MOD_10):
        # N=10q+s, M mod 20=2s.
        branches.append(
            {
                "M_mod_20": 2 * s,
                "a": f"2q+{j}",
                "c": f"2q+{(s - 3 * j) // 2}",
                "gap_residual_d=N-5a": s - 5 * j,
            }
        )

    result = {
        "scope": {
            "family": "(sqrt(a))^4 plus c/sqrt(a), a>=1, c>=0 integer",
            "exact_score": "M=6a+4c=2N",
            "cost": "H_N(a)=(N+5a)/(2sqrt(a))",
            "proof_boundary": "restricted family only",
        },
        "adjacent_parameter_identity": (
            "H_N(a)<=H_N(a+2) iff N^2<=25a(a+2), for a congruent to N mod 2"
        ),
        "mod_20_branches_for_N_ge_5": branches,
        "small_cases": {
            "M=2,4,8": "no exact member with a>=1,c>=0",
            "M=6": "a=1,c=0",
            "M=18": "exception a=3,c=0 (instead of the eventual residue-18 branch a=2q+1)",
        },
        "gap_identity": "H_N(a)^2-5N=(N-5a)^2/(4a)",
        "gap_asymptotic": (
            "H_N-sqrt(5N)=d_r^2*sqrt(5)/(8N^(3/2))+O(N^(-5/2)); "
            "d_r is the branch-table residual N-5a"
        ),
        "family_threshold_rule": (
            "H_N is strictly increasing for N>=5; since exact family scores are even, "
            "its threshold envelope has cost H_N on M=2N-1 and M=2N, so every even M>=10 is a step endpoint"
        ),
        "step_cross_polynomials_next_minus_current": [
            {"N_mod_10": s, "coefficients_constant_q_q2": list(coefficients)}
            for s, coefficients in enumerate(STEP_CROSS_POLYNOMIALS)
        ],
        "regression": {
            "parameter_formula_N_max": N_MAX,
            "parameter_failures": parameter_failures,
            "bracket_failures": bracket_failures,
            "full_feasible_lattice_N_max": 5000,
            "exhaustive_failures": exhaustive_failures,
            "step_polynomial_failures": step_polynomial_failures,
            "small_step_failures": small_step_failures,
            "digest_sha256": hashlib.sha256("\n".join(digest_lines).encode()).hexdigest(),
        },
        "candidate_table_cross_check": {
            "input": str(INPUT),
            "family_cost_identity_even_M_count": len(family_identity_even_M),
            "family_cost_identity_even_M_range": [
                min(family_identity_even_M),
                max(family_identity_even_M),
            ],
            "family_identity_failures": table_identity_failures,
            "even_endpoints_before_M1000": len(even_endpoints),
            "even_endpoint_failures": even_endpoint_failures,
            "note": "The stored rows are mostly common-grid descriptions; this check proves cost identity, not witness uniqueness.",
        },
        "status": (
            "Exact optimality and step theorem inside the 4+1 family. The M<=1000 candidate-table "
            "identity and endpoint census are empirical cross-checks, not global fixed-n=5 optimality."
        ),
    }
    write_json_report(OUT, result)
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
