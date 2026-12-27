"""Exact integer certificate for the M=6q+4 exchange-symmetric graph class.

No candidate table is read.  The proof reduces every exchange-symmetric
integer demand graph to the one-parameter family

    (a,b,e,c) = (Q+k,Q,Q-1,Q-k),  Q=q+1,

then compares the two signs of k and the two active-set branches by rational
cost squares.  A bounded exhaustive pass is included as a regression check;
the symbolic identities recorded in the output are valid for all q.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import hashlib
import json
import math
from pathlib import Path

ROOT = _ws.project_root()
OUT = _ws.data_dir("results") / "fixed_n4_r4_symmetric_global_certificate.json"
EXHAUSTIVE_Q_MAX = 2000
RULE_Q_MAX = 10_000_000


def positive_cost_square(Q: int, h: int) -> tuple[int, int, str]:
    """Exact cost square for k=+h, returned as numerator/denominator."""
    if h * h <= Q - 1:
        numerator = 4 * Q * Q + 2 * Q * h - h * h
        return numerator * numerator, Q * Q * (Q + h), "tight_cd"
    numerator = 4 * Q + 2 * h - 1
    return numerator * numerator, Q + h, "slack_cd"


def negative_cost_square(Q: int, h: int) -> tuple[int, int, str]:
    """Exact cost square for k=-h; Q>=2 and 1<=h<=Q."""
    if h * h <= Q - 1:
        numerator = 4 * Q * Q - 2 * Q * h - h * h
        return numerator * numerator, Q * Q * (Q - h), "tight_cd"
    numerator = 4 * Q * Q - 3 * Q + (2 * Q - 1) * h
    return numerator * numerator, Q * (Q - 1) * (Q + h), "all_bec_tight"


def compare_rationals(left: tuple[int, int], right: tuple[int, int]) -> int:
    value = left[0] * right[1] - right[0] * left[1]
    return (value > 0) - (value < 0)


def winner(q: int) -> tuple[int, tuple[int, int], str]:
    if q == 0:
        return 1, (25, 2), "slack_cd_q0"
    Q = q + 1
    n = math.isqrt(q)
    if q < n * (n + 1):
        num, den, branch = positive_cost_square(Q, n)
        return n, (num, den), branch
    num, den, branch = positive_cost_square(Q, n + 1)
    return n + 1, (num, den), branch


def boundary_polynomial(n: int, t: int) -> int:
    """Common numerator of tight(n)^2 - slack(n+1)^2, q=n^2+t."""
    return (
        8 * t**4
        + (24 * n**2 + 4 * n + 31) * t**3
        + (24 * n**4 + 61 * n**2 + 11 * n + 45) * t**2
        + (8 * n**6 - 12 * n**5 + 26 * n**4 - 6 * n**3 + 50 * n**2 + 10 * n + 29) * t
        - 8 * n**7
        - 4 * n**6
        - 16 * n**5
        + 3 * n**4
        - 6 * n**3
        + 13 * n**2
        + 3 * n
        + 7
    )


def main() -> None:
    # Exact exhaustive comparison of every k in the reduced family.
    exhaustive_failures: list[dict[str, object]] = []
    digest_lines: list[str] = []
    minimum_cross_difference: int | None = None
    for q in range(1, EXHAUSTIVE_Q_MAX + 1):
        Q = q + 1
        expected_k, expected_square, branch = winner(q)
        for k in range(-Q, Q + 1):
            if k == 0:
                candidate = (16 * Q, 1)
            elif k > 0:
                raw = positive_cost_square(Q, k)
                candidate = raw[:2]
            else:
                raw = negative_cost_square(Q, -k)
                candidate = raw[:2]
            comparison = compare_rationals(candidate, expected_square)
            if comparison < 0 or (comparison == 0 and k != expected_k):
                exhaustive_failures.append(
                    {"q": q, "k": k, "expected_k": expected_k, "comparison": comparison}
                )
        digest_lines.append(f"{q},{expected_k},{branch},{expected_square[0]},{expected_square[1]}")

    # All-q algebraic sign identities, checked over a large integer range.
    identity_failures: list[dict[str, int | str]] = []
    branch_rule_counts = {"tight_cd": 0, "slack_cd": 0}
    for q in range(1, RULE_Q_MAX + 1):
        Q = q + 1
        n = math.isqrt(q)
        t = q - n * n
        D = boundary_polynomial(n, t)
        predicted_tight = t < n
        if (D < 0) != predicted_tight:
            identity_failures.append({"kind": "boundary_sign", "q": q, "n": n, "t": t})
            break
        branch_rule_counts["tight_cd" if predicted_tight else "slack_cd"] += 1

        # k=1 tight candidate is strictly below 4*sqrt(Q):
        # 16 Q^3(Q+1) - (4Q^2+2Q-1)^2 = 4Q^2+4Q-1 > 0.
        lhs = 16 * Q**3 * (Q + 1) - (4 * Q * Q + 2 * Q - 1) ** 2
        if lhs != 4 * Q * Q + 4 * Q - 1 or lhs <= 0:
            identity_failures.append({"kind": "below_successor", "q": q})
            break

    # Spot-check the closed sign comparisons for both active branches.  The
    # recorded identities themselves give the general proof.
    sign_identity_failures: list[dict[str, int | str]] = []
    for Q in range(2, 5000):
        for h in {1, math.isqrt(Q - 1), math.isqrt(Q - 1) + 1, Q}:
            if not 1 <= h <= Q:
                continue
            positive = positive_cost_square(Q, h)[:2]
            negative = negative_cost_square(Q, h)[:2]
            if compare_rationals(negative, positive) <= 0:
                sign_identity_failures.append({"kind": "negative_not_larger", "Q": Q, "h": h})
                break

            if h * h <= Q - 1:
                # After putting F_-^2-F_+^2 over its common denominator,
                # the numerator is exactly 2h^5.
                Nm = 4 * Q * Q - 2 * Q * h - h * h
                Np = 4 * Q * Q + 2 * Q * h - h * h
                cross = Nm * Nm * (Q + h) - Np * Np * (Q - h)
                expected = 2 * h**5
            else:
                # For the slack side, after cancelling the common (Q+h),
                # the remaining numerator is h^2+2Qh+Q.
                Nn = 4 * Q * Q - 3 * Q + (2 * Q - 1) * h
                Np = 4 * Q + 2 * h - 1
                cross = Nn * Nn - Q * (Q - 1) * Np * Np
                expected = h * h + 2 * Q * h + Q
            if cross != expected:
                sign_identity_failures.append({"kind": "identity_mismatch", "Q": Q, "h": h})
                break
            minimum_cross_difference = (
                cross if minimum_cross_difference is None else min(minimum_cross_difference, cross)
            )
        if sign_identity_failures:
            break

    endpoint_failures = []
    for n in range(1, math.isqrt(RULE_Q_MAX) + 2):
        if boundary_polynomial(n, n - 1) != -2 * n**3 * (n + 1) ** 2:
            endpoint_failures.append({"n": n, "endpoint": "n-1"})
            break
        expected_at_n = 8 * n**6 + 34 * n**5 + 70 * n**4 + 86 * n**3 + 68 * n**2 + 32 * n + 7
        if boundary_polynomial(n, n) != expected_at_n:
            endpoint_failures.append({"n": n, "endpoint": "n"})
            break

    output = {
        "scope": {
            "demand_family": "all exchange-symmetric integer graphs a+2b+2e+c=6q+4",
            "candidate_tables_read": 0,
            "exact_exhaustive_reduced_family_q_max": EXHAUSTIVE_Q_MAX,
            "all_q_identity_regression_q_max": RULE_Q_MAX,
        },
        "proof_reduction": [
            "For s=b+e, every feasible vector has T>=2*sqrt(max(M-s,2s)).",
            "The k=1 candidate is strictly below 4*sqrt(q+1), hence only s=2q+1 can win.",
            "At fixed a,c,s, balancing b,e does not increase the minimum, hence use (b,e)=(q+1,q).",
            "Then a+c=2(q+1), so write (a,c)=(Q+k,Q-k).",
            "For equal |k|>0, k>0 strictly beats k<0 by the recorded square identities.",
            "The positive tight branch decreases in k and the slack branch increases in k.",
            "Their boundary comparison changes sign between t=n-1 and t=n, giving the closed rule.",
        ],
        "exact_identities": {
            "candidate_below_4sqrtQ": "16Q^3(Q+1)-(4Q^2+2Q-1)^2=4Q^2+4Q-1>0",
            "negative_minus_positive_tight_square_numerator": "2h^5>0",
            "negative_minus_positive_slack_square_numerator": "h^2+2Qh+Q>0",
            "tight_derivative_sign_numerator": "-h(3h+2Q)<0",
            "slack_derivative_sign_numerator": "2h+1>0",
            "boundary_D_at_t_n_minus_1": "-2n^3(n+1)^2<0",
            "boundary_D_at_t_n": "8n^6+34n^5+70n^4+86n^3+68n^2+32n+7>0",
            "boundary_D_monotonicity": "D is strictly increasing in t>=0; every nonconstant t coefficient is positive for n>=1",
        },
        "branch_rule_counts_through_regression_range": branch_rule_counts,
        "minimum_sampled_positive_sign_identity_numerator": minimum_cross_difference,
        "exhaustive_reduced_family_failures": exhaustive_failures,
        "identity_regression_failures": identity_failures,
        "sign_identity_failures": sign_identity_failures,
        "boundary_endpoint_failures": endpoint_failures,
        "digest_sha256": hashlib.sha256("\n".join(digest_lines).encode()).hexdigest(),
        "q0": "checked separately: k=1 has cost 5/sqrt(2), below k=0 cost 4 and k=-1 cost 5",
        "status": (
            "global proof inside the exchange-symmetric integer-demand-graph class; "
            "not a proof over non-symmetric graphs or arbitrary non-graph constructions"
        ),
    }
    _ws.output_path(OUT).write_text(
        json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(output, ensure_ascii=False))


if __name__ == "__main__":
    main()
