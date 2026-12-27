"""Numerically audit the quadratic gap of the fixed-n=4 closed-form candidate.

The rigorous argument is written in ``FIXED_N4_QUADRATIC_GAP.md``.  This
script independently scans a large prefix and records the exact location of
the largest observed value of

    E(M) = T_candidate(M)^2 - 8M/3.

It uses ordinary binary floats only as a regression scan; the theorem's
inequalities are integer/rational algebra and do not depend on this scan.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from pathlib import Path

ROOT = _ws.project_root()
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n4_quadratic_gap_audit.json"


def six_errors(q: int):
    # r=0
    yield 6 * q, 0.0, "r0"

    # r=1
    n = math.isqrt(q)
    if q <= n * (n + 1):
        e1 = 4.0 * (n + 1) ** 2 / (q + n + 1) - 8.0 / 3.0
        label1 = "r1_same"
    else:
        j = q - n * (n + 1)
        e1 = 8.0 * (math.sqrt(q * q + j) - q) + 4.0 / 3.0
        label1 = "r1_mixed"
    yield 6 * q + 1, e1, label1

    yield 6 * q + 2, 8.0 / 3.0, "r2"
    yield 6 * q + 3, 1.0 / (q + 1), "r3"

    # r=4
    n = math.isqrt(q)
    if q >= 1 and q < n * (n + 1):
        k = n
        Q = q + 1
        numerator = 4 * Q * Q + 2 * k * Q - k * k
        t2 = numerator * numerator / (Q * Q * (Q + k))
        e4 = t2 - (16.0 * q + 32.0 / 3.0)
        label4 = "r4_tight"
    else:
        k = n + 1
        e4 = (2 * k + 1) ** 2 / (q + k + 1) - 8.0 / 3.0
        label4 = "r4_slack"
    yield 6 * q + 4, e4, label4

    yield 6 * q + 5, 8.0 / 3.0, "r5"


def main(maximum_m: int, output_path: Path) -> None:
    maximum = (-math.inf, -1, "")
    minimum = (math.inf, -1, "")
    violations = []
    per_branch = {}
    last_q = maximum_m // 6 + 1
    rows = 0
    for q in range(last_q + 1):
        for m, error, branch in six_errors(q):
            if m < 1 or m > maximum_m:
                continue
            rows += 1
            item = (error, m, branch)
            maximum = max(maximum, item)
            minimum = min(minimum, item)
            old = per_branch.get(branch)
            if old is None or error > old[0]:
                per_branch[branch] = item
            if error < -2e-8 or error > 41.0 / 12.0 + 2e-8:
                violations.append({"M": m, "error": error, "branch": branch})

    # Integer-only regression of the nontrivial r4-tight identity used in the
    # written proof.  Here q=k^2+s-1 with 1<=s<=k.
    exact_identity_failures = []
    exact_identity_rows = 0
    minimum_certificate = None
    maximum_q = maximum_m // 6
    for k in range(1, math.isqrt(maximum_q) + 2):
        for s in range(1, k + 1):
            q = k * k + s - 1
            if 6 * q + 4 > maximum_m:
                continue
            Q = q + 1
            denominator = Q * Q * (Q + k)
            numerator = 4 * Q * Q + 2 * k * Q - k * k
            # 3*denominator*E, since 3*(16q+32/3)=48Q-16.
            three_e_numerator = 3 * numerator * numerator - (48 * Q - 16) * denominator
            direct = 41 * denominator - 4 * three_e_numerator
            certificate = (
                k**4 * (25 * k * k + 25 * k - 12)
                + k**3 * (27 * k + 2) * s
                - (21 * k * k + 23 * k) * s * s
                - 23 * s**3
            )
            exact_identity_rows += 1
            minimum_certificate = (
                certificate
                if minimum_certificate is None
                else min(minimum_certificate, certificate)
            )
            if direct != certificate or certificate < 0:
                exact_identity_failures.append(
                    {"k": k, "s": s, "direct": direct, "certificate": certificate}
                )
    result = {
        "maximum_M": maximum_m,
        "rows": rows,
        "maximum_error": {"value": maximum[0], "M": maximum[1], "branch": maximum[2]},
        "minimum_error": {"value": minimum[0], "M": minimum[1], "branch": minimum[2]},
        "per_branch_maximum": {
            key: {"value": item[0], "M": item[1]} for key, item in sorted(per_branch.items())
        },
        "bound": "0 <= E(M) <= 41/12",
        "violations_with_float_tolerance": violations[:100],
        "all_scanned_rows_pass": not violations,
        "r4_tight_integer_identity_rows": exact_identity_rows,
        "r4_tight_minimum_integer_certificate": minimum_certificate,
        "r4_tight_integer_identity_failures": exact_identity_failures[:100],
        "all_integer_identity_checks_pass": not exact_identity_failures,
        "status": "floating-point regression scan; rigorous algebra is in FIXED_N4_QUADRATIC_GAP.md",
    }
    _ws.output_path(output_path).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--maximum-m", type=int, default=10_000_000)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    main(args.maximum_m, args.output)
