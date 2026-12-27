"""Fast candidate generator for the fixed-n=5 triple-core/two-tail family.

Vectors are

    (sqrt(a))^3, (a+u)/sqrt(a), (a+v)/sqrt(a)

with nonnegative tails.  Writing s=u+v and k=floor(uv/a),

    score = 10a+4s+k,   cost = (5a+s)/sqrt(a).

The generator enumerates (a,s,k), not all (u,v) or common denominators.  A
rigorous dominance bound from the proven 4+1 product family gives s^2<36a
for any candidate that can reach the restricted envelope.  Feasibility of k
is decided by an integer interval/binary search in the monotone half of
u(s-u).  All scores and floors are exact integers.

The resulting envelope is restricted to the product and triple-core families;
it is not the global fixed-n=5 frontier.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

HERE = _ws.data_dir("results")

from math_ai.theory.fixed_n5_candidate_audit import reconstruct  # noqa: E402
from math_ai.theory.fixed_n5_report_io import write_json_report  # noqa: E402

J = (0, 1, 0, 1, 0, 1, 2, 1, 2, 1)


@dataclass(frozen=True, slots=True)
class Candidate:
    score: int
    numerator: int
    denominator: int
    radicand: int
    kind: str
    parameters: tuple[int, ...]

    def square_fraction(self) -> tuple[int, int]:
        return self.numerator * self.numerator, self.denominator * self.denominator * self.radicand

    def float_cost(self) -> float:
        return self.numerator / (self.denominator * math.sqrt(self.radicand))

    def decimal_cost(self, precision: int = 120) -> Decimal:
        with localcontext() as context:
            context.prec = precision + 20
            value = Decimal(self.numerator) / (
                Decimal(self.denominator) * Decimal(self.radicand).sqrt()
            )
            context.prec = precision
            return +value

    def description(self) -> str:
        if self.kind == "product4+1":
            a, c = self.parameters
            return f"product4+1:a={a}:c={c}"
        a, s, k, u, v = self.parameters
        return f"triple_core:a={a}:s={s}:k={k}:u={u}:v={v}"


def compare_cost(left: Candidate, right: Candidate) -> int:
    ln, ld = left.square_fraction()
    rn, rd = right.square_fraction()
    cross = ln * rd - rn * ld
    return (cross > 0) - (cross < 0)


def product_parameters(N: int) -> tuple[int, int]:
    if N == 3:
        return 1, 0
    if N == 9:
        return 3, 0
    q, s = divmod(N, 10)
    a = 2 * q + J[s]
    c = (N - 3 * a) // 2
    if a <= 0 or c < 0:
        raise ValueError(N)
    return a, c


def product_exact(score: int) -> Candidate:
    if score == 6:
        N = 3
    elif score >= 10 and score % 2 == 0:
        N = score // 2
    else:
        raise ValueError(score)
    a, c = product_parameters(N)
    return Candidate(score, N + 5 * a, 2, a, "product4+1", (a, c))


def product_threshold_score(m: int) -> int:
    if m <= 6:
        return 6
    if m <= 10:
        return 10
    return m if m % 2 == 0 else m + 1


def product_upper(m: int) -> Candidate:
    return product_exact(product_threshold_score(m))


def ceil_div(numerator: int, denominator: int) -> int:
    return -((-numerator) // denominator)


def product_value(u: int, s: int) -> int:
    return u * (s - u)


def feasible_u(a: int, s: int, k: int) -> int | None:
    """Return u<=v with floor(uv/a)=k, or None, by interval inversion."""
    lower_u = -a
    upper_u = min(s // 2, s + a)
    if lower_u > upper_u:
        return None
    lower_product = k * a
    upper_product = (k + 1) * a - 1
    if product_value(upper_u, s) < lower_product:
        return None
    if product_value(lower_u, s) > upper_product:
        return None
    lo, hi = lower_u, upper_u
    while lo < hi:
        mid = (lo + hi) // 2
        if product_value(mid, s) >= lower_product:
            hi = mid
        else:
            lo = mid + 1
    return lo if product_value(lo, s) <= upper_product else None


def maximum_product_excess(m_max: int) -> Fraction:
    maximum = Fraction(0)
    for m in range(1, m_max + 1):
        candidate = product_upper(m)
        numerator, denominator = candidate.square_fraction()
        excess = Fraction(numerator, denominator) - Fraction(5 * m, 2)
        maximum = max(maximum, excess)
    return maximum


def generate(m_max: int) -> tuple[list[Candidate | None], dict[str, object]]:
    generation_max = m_max + 2
    best_exact: list[Candidate | None] = [None] * (generation_max + 1)
    for exact_score in (6, *range(10, generation_max + 1, 2)):
        candidate = product_exact(exact_score)
        best_exact[exact_score] = candidate

    excess_max = maximum_product_excess(generation_max)
    if excess_max != Fraction(27, 2):
        raise AssertionError(excess_max)

    tested_as = 0
    tested_as_pairs = 0
    tested_k = 0
    feasible_k = 0
    product_dominated = 0
    retained = 0
    maximum_a = 0
    # Competitive candidates have s^2<36a and their exact competitiveness
    # inequality gives k>=ceil(-27/5)=-5.  Hence their score is at least
    # 10a-4*floor(sqrt(36a-1))-5.  Stop only when this exact integer lower
    # bound has crossed the generation range.
    for a in range(1, 12001):
        if 10 * a - 4 * math.isqrt(36 * a - 1) - 5 > generation_max:
            break
        tested_as += 1
        maximum_a = a
        s_bound = math.isqrt(36 * a - 1)
        for s in range(max(-2 * a, -s_bound), s_bound + 1):
            if s * s >= 36 * a:
                continue
            tested_as_pairs += 1
            lower_u = -a
            upper_u = min(s // 2, s + a)
            if lower_u > upper_u:
                continue
            feasible_min = product_value(lower_u, s) // a
            feasible_max = product_value(upper_u, s) // a
            # Exact competitiveness E=s^2/a-(5/2)k <= 27/2.
            k_min_excess = ceil_div(2 * s * s - 27 * a, 5 * a)
            # The continuous five-variable bound gives k<=2s^2/(5a).
            k_max_continuous = (2 * s * s) // (5 * a)
            base_score = 10 * a + 4 * s
            k_min = max(feasible_min, k_min_excess, 1 - base_score)
            k_max = min(feasible_max, k_max_continuous, generation_max - base_score)
            for k in range(k_min, k_max + 1):
                tested_k += 1
                u = feasible_u(a, s, k)
                if u is None:
                    continue
                feasible_k += 1
                v = s - u
                if a + u < 0 or a + v < 0 or (u * v) // a != k:
                    raise AssertionError((a, s, k, u, v))
                score = base_score + k
                candidate = Candidate(score, 5 * a + s, 1, a, "triple_core", (a, s, k, u, v))
                # Exact comparison against the proven product-family threshold.
                if compare_cost(candidate, product_upper(score)) > 0:
                    product_dominated += 1
                    continue
                retained += 1
                old = best_exact[score]
                if old is None or compare_cost(candidate, old) < 0:
                    best_exact[score] = candidate

    return best_exact, {
        "maximum_product_squared_excess": str(excess_max),
        "competitive_bound": "s^2<36a",
        "maximum_a_tested": maximum_a,
        "a_values_tested": tested_as,
        "a_s_pairs_tested": tested_as_pairs,
        "k_values_tested": tested_k,
        "feasible_a_s_k": feasible_k,
        "product_dominated_feasible": product_dominated,
        "retained_feasible": retained,
    }


def merge_threshold(best_exact: list[Candidate | None], m_max: int) -> list[Candidate | None]:
    threshold: list[Candidate | None] = [None] * (m_max + 2)
    running: Candidate | None = None
    for score in range(len(best_exact) - 1, 0, -1):
        candidate = best_exact[score]
        if candidate is not None and (running is None or compare_cost(candidate, running) < 0):
            running = candidate
        if score <= m_max + 1:
            threshold[score] = running
    return threshold


def table_regression(threshold: list[Candidate | None]) -> dict[str, object]:
    path = HERE / "fixed_n5_candidates_m1000_d4000_k28.csv"
    rows = list(csv.DictReader(_ws.open_input(path, encoding="utf-8", newline="")))
    matches = []
    mismatches = []
    for row in rows:
        m = int(row["M"])
        candidate = threshold[m]
        if candidate is None:
            mismatches.append({"M": m, "reason": "no restricted candidate"})
            continue
        _, stored, kind = reconstruct(
            row["construction"], int(row["construction_score"]), precision=120
        )
        error = abs(candidate.decimal_cost(120) - stored)
        item = {
            "M": m,
            "restricted_kind": candidate.kind,
            "restricted_exact_score": candidate.score,
            "stored_kind": kind,
            "error": str(error),
        }
        if error <= Decimal("1e-110"):
            matches.append(item)
        else:
            mismatches.append(item)
    return {
        "input": str(path),
        "matches": len(matches),
        "matches_by_restricted_kind": {
            kind: sum(item["restricted_kind"] == kind for item in matches)
            for kind in ("product4+1", "triple_core")
        },
        "mismatches": len(mismatches),
        "first_mismatches": mismatches[:40],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m-max", type=int, default=100000)
    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=HERE / "fixed_n5_product_triple_m100000",
    )
    args = parser.parse_args()
    best_exact, enumeration = generate(args.m_max)
    threshold = merge_threshold(best_exact, args.m_max)
    if any(threshold[m] is None for m in range(1, args.m_max + 1)):
        raise AssertionError("threshold coverage gap")

    csv_path = args.output_prefix.with_suffix(".csv")
    with _ws.output_path(csv_path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=("M", "cost", "kind", "exact_score", "construction"),
        )
        writer.writeheader()
        for m in range(1, args.m_max + 1):
            candidate = threshold[m]
            assert candidate is not None
            writer.writerow(
                {
                    "M": m,
                    "cost": format(candidate.float_cost(), ".17g"),
                    "kind": candidate.kind,
                    "exact_score": candidate.score,
                    "construction": candidate.description(),
                }
            )

    endpoints = []
    swallowed = []
    for m in range(1, args.m_max):
        current = threshold[m]
        following = threshold[m + 1]
        assert current is not None and following is not None
        comparison = compare_cost(current, following)
        if comparison < 0:
            endpoints.append(m)
        elif comparison == 0:
            swallowed.append(m)
        else:
            raise AssertionError((m, current, following))

    blocks = []
    block_size = 10000
    for start in range(1, args.m_max + 1, block_size):
        end = min(args.m_max - 1, start + block_size - 1)
        block_endpoints = [m for m in endpoints if start <= m <= end]
        odd_total = sum(m % 2 == 1 for m in range(start, end + 1))
        odd_steps = sum(m % 2 == 1 for m in block_endpoints)
        blocks.append(
            {
                "range": [start, end],
                "endpoint_count": len(block_endpoints),
                "odd_endpoint_count": odd_steps,
                "odd_endpoint_density": odd_steps / odd_total if odd_total else None,
            }
        )

    triple_rows = [
        m
        for m in range(1, args.m_max + 1)
        if threshold[m] is not None and threshold[m].kind == "triple_core"
    ]
    exact_triple_scores = [
        score
        for score, candidate in enumerate(best_exact)
        if candidate is not None and candidate.kind == "triple_core"
    ]
    regression = table_regression(threshold)
    digest = hashlib.sha256(_ws.read_bytes(csv_path)).hexdigest()
    result = {
        "scope": {
            "M_max": args.m_max,
            "families": ["proven-optimal-parameter product4+1", "triple-core double-tail"],
            "global_fixed_n5_claim": False,
            "all_floor_scores": "exact integer arithmetic",
        },
        "enumeration": enumeration,
        "best_exact_triple_score_count": len(exact_triple_scores),
        "best_exact_triple_score_range": (
            [min(exact_triple_scores), max(exact_triple_scores)] if exact_triple_scores else None
        ),
        "threshold": {
            "endpoint_count_before_boundary": len(endpoints),
            "endpoint_density": len(endpoints) / (args.m_max - 1),
            "odd_endpoint_count": sum(m % 2 == 1 for m in endpoints),
            "odd_endpoint_density_among_odds": (
                sum(m % 2 == 1 for m in endpoints) / (args.m_max // 2)
            ),
            "swallowed_count": len(swallowed),
            "swallowed_odd_count": sum(m % 2 == 1 for m in swallowed),
            "triple_core_threshold_row_count": len(triple_rows),
            "triple_core_threshold_row_range": [min(triple_rows), max(triple_rows)],
            "blocks": blocks,
        },
        "M_le_1000_regression": regression,
        "csv": str(csv_path),
        "csv_sha256": digest,
        "status": (
            "Restricted product+triple candidate envelope. Exact score/floor generation and exact "
            "algebraic cost ordering; not a complete common-denominator or fixed-graph frontier."
        ),
    }
    json_path = args.output_prefix.with_suffix(".json")
    write_json_report(json_path, result)
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
