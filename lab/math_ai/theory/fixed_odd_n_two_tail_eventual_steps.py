"""Exact threshold audit for the general odd-n two-tail step window."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import hashlib
import json
import math

OUTPUT = _ws.data_dir("results") / "fixed_odd_n_two_tail_eventual_steps.json"


def ceil_sqrt(value: int) -> int:
    root = math.isqrt(value)
    return root if root * root == value else root + 1


def overlap_condition(n: int, a: int) -> bool:
    """Exact test of 2sqrt(n/(n-1))*sqrt(a)-2sqrt(a+2) >= n."""
    # Isolate the only remaining radical after one squaring.
    remainder = 4 * n * a - (n - 1) * (n * n + 4 * (a + 2))
    return remainder >= 0 and remainder * remainder >= 16 * n * n * (n - 1) ** 2 * (a + 2)


def first_overlap_a(n: int) -> int:
    lo, hi = 1, 1
    while not overlap_condition(n, hi):
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if overlap_condition(n, mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


def s_bounds(n: int, a: int) -> tuple[int, int]:
    # 4a <= s^2 < 4n*a/(n-1), using integer arithmetic only.
    s_min = ceil_sqrt(4 * a)
    # Largest s with (n-1)s^2 < 4na.
    s_max = math.isqrt((4 * n * a - 1) // (n - 1))
    return s_min, s_max


def make_tail_pair(a: int, s: int) -> tuple[int, int]:
    """First nonnegative u<=s/2 with a<=u(s-u)<2a."""
    lo, hi = 0, s // 2
    while lo < hi:
        mid = (lo + hi) // 2
        if mid * (s - mid) >= a:
            hi = mid
        else:
            lo = mid + 1
    u, v = lo, s - lo
    assert a <= u * v < 2 * a
    return u, v


def finite_signed_cutoff(n: int, analytic_n_cutoff: int) -> dict[str, object]:
    """Exact finite +/-s bridge below the uniform positive-s theorem."""
    covered: set[int] = set()
    witness_lines: list[str] = []
    a = 1
    while True:
        s_min, s_max = s_bounds(n, a)
        # The lowest N obtainable at this a is n*a-2*s_max.  It is strictly
        # increasing for n>=3; once it passes the analytic bridge endpoint,
        # no later a can contribute below that endpoint.
        if n * a - 2 * s_max > analytic_n_cutoff:
            break
        for magnitude in range(s_min, s_max + 1):
            try:
                x, y = make_tail_pair(a, magnitude)
            except AssertionError:
                continue
            n_plus = n * a + 2 * magnitude
            if 0 < n_plus <= analytic_n_cutoff:
                covered.add(n_plus)
                witness_lines.append(f"{n_plus}|{a}|{magnitude}|{x}|{y}")
            n_minus = n * a - 2 * magnitude
            if 0 < n_minus <= analytic_n_cutoff and y <= a:
                covered.add(n_minus)
                witness_lines.append(f"{n_minus}|{a}|{-magnitude}|{-x}|{-y}")
        a += 1
    missing = [value for value in range(1, analytic_n_cutoff) if value not in covered]
    hybrid = max(missing) + 1 if missing else 1
    assert all(value in covered for value in range(hybrid, analytic_n_cutoff))
    return {
        "last_uncovered_N": max(missing) if missing else None,
        "all_N_from": hybrid,
        "last_30_uncovered_N": missing[-30:],
        "covered_witness_digest_sha256": hashlib.sha256(
            "\n".join(sorted(witness_lines)).encode()
        ).hexdigest(),
        "maximum_a_tested": a - 1,
    }


def audit_dimension(n: int) -> dict[str, object]:
    assert n >= 3 and n % 2 == 1
    m = (n - 1) // 2
    a0 = first_overlap_a(n)
    assert overlap_condition(n, a0)
    assert a0 == 1 or not overlap_condition(n, a0 - 1)

    starts = []
    for parity in (0, 1):
        a = a0 if a0 % 2 == parity else a0 + 1
        s_min, s_max = s_bounds(n, a)
        assert s_min <= s_max
        u, v = make_tail_pair(a, s_min)
        score = n * (n - 1) // 2 * a + (n - 1) * s_min + 1
        cost_numerator = n * a + s_min
        # Exact global-step inequality T^2 < [2n/(n-1)](M+1).
        assert (n - 1) * cost_numerator * cost_numerator < 2 * n * a * (score + 1)
        starts.append(
            {
                "N_parity": parity,
                "a": a,
                "s_range": [s_min, s_max],
                "tail_pair_at_s_min": [u, v],
                "N_min": n * a + 2 * s_min,
                "M_min": score,
            }
        )

    uniform_n_parameter = max(item["N_min"] for item in starts)
    new_residue_cutoff = m * uniform_n_parameter + 1
    old_zero_residue_N_min = m**3 + n + 1
    old_zero_residue_cutoff = m * old_zero_residue_N_min
    result = {
        "n": n,
        "d": m,
        "new_step_residue": f"M == 1 (mod {m})",
        "old_step_residue": f"M == 0 (mod {m})",
        "overlap_a0": a0,
        "starts_by_N_parity": starts,
        "uniform_N_cutoff": uniform_n_parameter,
        "new_residue_M_cutoff": new_residue_cutoff,
        "old_zero_residue_sufficient_cutoff": old_zero_residue_cutoff,
        "combined_sufficient_cutoff": max(new_residue_cutoff, old_zero_residue_cutoff),
        "eventual_step_lower_density": min(1.0, 2 / m),
        "eventual_max_gap_between_certified_residues": max(1, m - 1),
    }
    if n <= 21:
        finite = finite_signed_cutoff(n, uniform_n_parameter)
        finite["new_residue_hybrid_M_cutoff"] = m * finite["all_N_from"] + 1
        result["finite_signed_bridge"] = finite
    return result


def direct_formula_audit() -> list[dict[str, int]]:
    failures = []
    for n in range(3, 22, 2):
        core_count = n - 2
        c_n = n * (n - 1) // 2
        for a in (1, 2, 7, 31):
            for u, v in ((0, a), (1, a), (-1, a + 1), (2, 3)):
                if a + u < 0 or a + v < 0:
                    continue
                parts = [a] * core_count + [a + u, a + v]
                # Products are represented after multiplying by 1/sqrt(a).
                score = sum(parts[i] * parts[j] // a for i in range(n) for j in range(i + 1, n))
                s = u + v
                k = (u * v) // a
                formula = c_n * a + (n - 1) * s + k
                if score != formula:
                    failures.append(
                        {"n": n, "a": a, "u": u, "v": v, "score": score, "formula": formula}
                    )
    return failures


def main() -> None:
    dimensions = [audit_dimension(n) for n in range(3, 102, 2)]
    failures = direct_formula_audit()
    result = {
        "scope": "odd n=3..101 exact threshold audit; theorem formulas hold for every odd n>=3",
        "family": "(sqrt(a))^(n-2), (a+u)/sqrt(a), (a+v)/sqrt(a)",
        "score_formula": "M=n(n-1)a/2+(n-1)s+k",
        "cost_excess_formula": "T^2-[2n/(n-1)]M=s^2/a-[2n/(n-1)]k",
        "k1_step_window": "4a<=s^2<[4n/(n-1)]a",
        "formula_audit_failures": failures,
        "dimensions": dimensions,
        "evidence_boundary": (
            "The interval argument proves the new residue class for every sufficiently large value. "
            "The M==0 mod d residue uses the separate odd-n arithmetic-step theorem. "
            "Thresholds are explicit sufficient bounds, not claimed minimal."
        ),
    }
    payload = write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {
                "formula_audit_failures": failures,
                "selected_dimensions": [
                    item for item in dimensions if item["n"] in (3, 5, 7, 9, 11, 21, 51, 101)
                ],
                "output_sha256": hashlib.sha256(payload.encode()).hexdigest(),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
