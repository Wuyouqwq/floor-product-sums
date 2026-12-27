"""Exact audits and an eventual-step theorem for the n=5 triple-core family.

The finite scan is restricted to the product4+1 and triple-core alphabets.
The step certificates themselves are global: they compare an explicit exact-M
witness with the universal five-variable lower bound at M+1.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re

HERE = _ws.data_dir("results")
INPUT = HERE / "fixed_n5_product_triple_m100000.csv"
OUTPUT = HERE / "fixed_n5_triple_step_certificate.json"


def parse_candidate(
    row: dict[str, str],
) -> tuple[tuple[int, int], tuple[int, int, int, int, int] | None]:
    description = row["construction"]
    match = re.fullmatch(
        r"triple_core:a=(\d+):s=(-?\d+):k=(-?\d+):u=(-?\d+):v=(-?\d+)", description
    )
    if match:
        parameters = tuple(map(int, match.groups()))
        a, s, k, u, v = parameters
        assert a + u >= 0 and a + v >= 0 and s == u + v and k == (u * v) // a
        assert int(row["exact_score"]) == 10 * a + 4 * s + k
        return ((5 * a + s) ** 2, a), parameters
    match = re.fullmatch(r"product4\+1:a=(\d+):c=(\d+)", description)
    if match:
        a, c = map(int, match.groups())
        return ((4 * a + c) ** 2, a), None
    raise ValueError(description)


def compare(left: tuple[int, int], right: tuple[int, int]) -> int:
    cross = left[0] * right[1] - right[0] * left[1]
    return (cross > 0) - (cross < 0)


def product_theorem_witnesses(limit: int) -> dict[int, list[tuple[int, int]]]:
    """Squared costs for the proven a=uv, s=+-(u+v), k=1 family."""
    values: dict[int, list[tuple[int, int]]] = defaultdict(list)
    u = 1
    while 10 * u * u - 8 * u + 1 <= limit:
        vmax = (limit + 4 * u - 1) // (10 * u - 4)
        for v in range(u, vmax + 1):
            if u * u + v * v >= 3 * u * v:
                continue
            a = u * v
            for sign in (-1, 1):
                s = sign * (u + v)
                m = 10 * a + 4 * s + 1
                if 0 < m <= limit:
                    values[m].append(((5 * a + s) ** 2, a))
        u += 1
    return values


def first_balanced_pair(a: int, magnitude: int) -> tuple[int, int] | None:
    """Return x<=y, x+y=magnitude and a<=xy<2a, if it exists."""
    lo, hi = 0, magnitude // 2
    if hi * (magnitude - hi) < a:
        return None
    while lo < hi:
        mid = (lo + hi) // 2
        if mid * (magnitude - mid) >= a:
            hi = mid
        else:
            lo = mid + 1
    x, y = lo, magnitude - lo
    return (x, y) if a <= x * y < 2 * a else None


def enumerate_step_window(
    limit: int,
) -> tuple[dict[int, tuple[int, int, int, int]], dict[int, tuple[int, int, int, int]]]:
    """Enumerate positive- and negative-s k=1 strict certificates exactly."""
    positive: dict[int, tuple[int, int, int, int]] = {}
    negative: dict[int, tuple[int, int, int, int]] = {}
    a = 1
    while True:
        s_max = math.isqrt(5 * a - 1)
        if 10 * a - 4 * s_max + 1 > limit:
            break
        s_min = math.isqrt(4 * a)
        if s_min * s_min < 4 * a:
            s_min += 1
        for magnitude in range(s_min, s_max + 1):
            pair = first_balanced_pair(a, magnitude)
            if pair is None:
                continue
            x, y = pair
            m_plus = 10 * a + 4 * magnitude + 1
            if m_plus <= limit:
                positive.setdefault(m_plus, (a, magnitude, x, y))
            m_minus = 10 * a - 4 * magnitude + 1
            if 0 < m_minus <= limit and y <= a:
                negative.setdefault(m_minus, (a, -magnitude, -x, -y))
        a += 1
    return positive, negative


def main() -> None:
    rows = list(csv.DictReader(_ws.open_input(INPUT, encoding="utf-8", newline="")))
    by_m = {int(row["M"]): row for row in rows}
    parsed = {m: parse_candidate(row) for m, row in by_m.items()}

    certified = []
    uncertified_odds = []
    parameter_signs: Counter[str] = Counter()
    for m in range(1, len(rows) + 1, 2):
        _, parameters = parsed[m]
        exact_score = int(by_m[m]["exact_score"])
        if parameters is None:
            uncertified_odds.append(m)
            continue
        a, s, k, u, v = parameters
        # This is exactly T^2 < (5/2)(M+1), with exact score M and k=1.
        if exact_score == m and k == 1 and s * s < 5 * a:
            assert 2 * (5 * a + s) ** 2 < 5 * a * (m + 1)
            certified.append(m)
            parameter_signs["s_negative" if s < 0 else "s_nonnegative"] += 1
        else:
            uncertified_odds.append(m)

    # Every certified M is an actual global step, independently of whether the
    # restricted threshold row is globally optimal at M.
    endpoint_failures = [
        m for m in certified if m == len(rows) or compare(parsed[m][0], parsed[m + 1][0]) >= 0
    ]

    product = product_theorem_witnesses(len(rows))
    product_relations: Counter[str] = Counter()
    product_endpoint_failures = []
    for m, witnesses in product.items():
        restricted = parsed[m][0]
        relation = min(compare(restricted, witness) for witness in witnesses)
        if relation > 0:
            product_relations["restricted_worse"] += 1
        elif any(compare(restricted, witness) == 0 for witness in witnesses):
            product_relations["equal_to_a_product_witness"] += 1
        else:
            product_relations["restricted_strictly_better"] += 1
        if m < len(rows) and compare(restricted, parsed[m + 1][0]) >= 0:
            product_endpoint_failures.append(m)

    # Analytic eventual coverage.  Put n=(M-1)/2.  For fixed a, all
    # n=5a+2s with ceil(2sqrt(a)) <= s <= ceil(sqrt(5a))-1 are certified.
    # For a and a+2 these same-parity intervals overlap once
    # sqrt(5a)-2sqrt(a+2)>=5.  Squaring reduces this to
    # (a-33)^2 >= 400(a+2), whose difference polynomial is
    # P(a)=a^2-466a+289.  P(466)>0 and P(a+1)-P(a)>0 for a>=466.
    a0 = 466
    polynomial_at_a0 = a0 * a0 - 466 * a0 + 289
    polynomial_forward_difference_at_a0 = 2 * a0 - 465
    initial_intervals = []
    for a in (466, 467):
        s_min = math.isqrt(4 * a)
        if s_min * s_min < 4 * a:
            s_min += 1
        s_max = math.isqrt(5 * a - 1)
        n_min = 5 * a + 2 * s_min
        n_max = 5 * a + 2 * s_max
        initial_intervals.append(
            {
                "a": a,
                "s_min": s_min,
                "s_max": s_max,
                "n_min": n_min,
                "n_max": n_max,
                "M_min": 2 * n_min + 1,
            }
        )
    analytic_all_odd_from = 4847
    finite_bridge = [m for m in range(4049, analytic_all_odd_from, 2) if m not in certified]
    positive_window, negative_window = enumerate_step_window(len(rows))
    signed_window = set(positive_window) | set(negative_window)
    assert signed_window == set(certified)
    positive_missing = [m for m in range(1, len(rows) + 1, 2) if m not in positive_window]
    signed_missing = [m for m in range(1, len(rows) + 1, 2) if m not in signed_window]
    bridge_lines = []
    bridge_margins = []
    for m in range(4049, analytic_all_odd_from, 2):
        _, parameters = parsed[m]
        assert parameters is not None
        a, s, k, u, v = parameters
        margin = 5 * a * (m + 1) - 2 * (5 * a + s) ** 2
        assert k == 1 and margin > 0
        bridge_margins.append(margin)
        bridge_lines.append(f"{m}|{a}|{s}|{u}|{v}|{margin}")
    near_miss_m = 4047
    near_miss_cost, near_miss_parameters = parsed[near_miss_m]
    assert near_miss_parameters == (423, -46, 1, -33, -13)
    # Twice the squared-cost excess over the M+1 lower bound, after
    # multiplying through by a.  The value 2 means an excess of 1/423.
    near_miss_numerator = 2 * near_miss_cost[0] - 5 * (near_miss_m + 1) * near_miss_cost[1]

    result = {
        "input": str(INPUT),
        "input_sha256": hashlib.sha256(_ws.read_bytes(INPUT)).hexdigest(),
        "finite_exact_global_step_certificates": {
            "range": [1, len(rows)],
            "certified_odd_count": len(certified),
            "all_positive_odd_count": (len(rows) + 1) // 2,
            "density_among_odds": len(certified) / ((len(rows) + 1) // 2),
            "first_certified": min(certified),
            "last_uncertified": max(uncertified_odds),
            "last_40_uncertified": uncertified_odds[-40:],
            "all_odds_from_4049_certified": not any(m >= 4049 for m in uncertified_odds),
            "positive_s_only_last_missing": max(positive_missing),
            "positive_s_only_all_odds_from_4601": not any(m >= 4601 for m in positive_missing),
            "signed_window_last_missing": max(signed_missing),
            "parameter_sign_histogram": dict(sorted(parameter_signs.items())),
            "restricted_endpoint_failures": endpoint_failures,
        },
        "proven_product_family_regression": {
            "distinct_values": len(product),
            "relation_to_restricted_envelope": dict(sorted(product_relations.items())),
            "restricted_endpoint_failures": product_endpoint_failures,
            "all_present_at_no_greater_cost_and_are_endpoints": (
                product_relations.get("restricted_worse", 0) == 0 and not product_endpoint_failures
            ),
        },
        "analytic_eventual_theorem": {
            "claim": "Every odd M>=4847 is an actual fixed-n=5 step.",
            "witness_window": "4a <= s^2 < 5a, M=10a+4s+1, k=floor(uv/a)=1",
            "overlap_start_a": a0,
            "polynomial_at_466": polynomial_at_a0,
            "polynomial_forward_difference_at_466": polynomial_forward_difference_at_a0,
            "initial_same_parity_intervals": initial_intervals,
            "finite_bridge_4049_4845_failures": finite_bridge,
            "finite_bridge_count": len(bridge_lines),
            "finite_bridge_minimum_integer_margin": min(bridge_margins),
            "finite_bridge_witness_digest_sha256": hashlib.sha256(
                "\n".join(bridge_lines).encode()
            ).hexdigest(),
            "hybrid_exact_result": "Finite exact scan plus the interval proof certifies every odd M>=4049.",
            "M4047_near_miss": {
                "parameters_a_s_k_u_v": list(near_miss_parameters),
                "twice_excess_times_a": near_miss_numerator,
                "squared_cost_excess_over_next_lower_bound": "1/423",
                "certified_by_this_method": False,
            },
        },
        "evidence_boundary": (
            "The explicit-witness/lower-bound inequality proves actual-step status globally. "
            "The restricted envelope is not asserted to equal g5, and the extension from 4049 down to the analytic cutoff is a finite machine certificate."
        ),
    }
    write_json_report(OUTPUT, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
