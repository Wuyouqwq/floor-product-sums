"""Exact census for the fixed-n=5 odd product-step theorem."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path

DEFAULT_TABLE = _ws.data_dir("results") / "fixed_n5_candidates_m1000_d4000_k28.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n5_odd_product_steps_audit.json"


def enumerate_values(limit: int) -> tuple[set[int], set[int], int]:
    plus: set[int] = set()
    minus: set[int] = set()
    pairs = 0
    u = 1
    while 10 * u * u - 8 * u + 1 <= limit:
        # Minus is the less expensive/lower-score sign and therefore gives a
        # safe upper bound on v for both signs.
        vmax_score = (limit + 4 * u - 1) // (10 * u - 4)
        for v in range(u, vmax_score + 1):
            if u * u + v * v >= 3 * u * v:
                continue
            pairs += 1
            m_plus = 10 * u * v + 4 * (u + v) + 1
            m_minus = 10 * u * v - 4 * (u + v) + 1
            if m_plus <= limit:
                plus.add(m_plus)
            if 0 < m_minus <= limit:
                minus.add(m_minus)
        u += 1
    return plus, minus, pairs


def construction_cost(u: int, v: int, sign: int, precision: int = 80) -> Decimal:
    a = u * v
    with localcontext() as context:
        context.prec = precision + 20
        value = Decimal(5 * a + sign * (u + v)) / Decimal(a).sqrt()
        context.prec = precision
        return +value


def main(table_path: Path, output_path: Path) -> None:
    census = []
    final_plus: set[int] = set()
    final_minus: set[int] = set()
    final_pairs = 0
    for limit in (1000, 10_000, 100_000, 1_000_000, 10_000_000):
        plus, minus, pairs = enumerate_values(limit)
        census.append(
            {
                "limit": limit,
                "plus_distinct": len(plus),
                "minus_distinct": len(minus),
                "overlap": len(plus & minus),
                "union_distinct": len(plus | minus),
                "fraction_of_positive_odds": len(plus | minus) / ((limit + 1) // 2),
                "admissible_parameter_pairs": pairs,
            }
        )
        final_plus, final_minus, final_pairs = plus, minus, pairs

    rows = list(csv.DictReader(_ws.open_input(table_path, encoding="utf-8", newline="")))
    costs = {int(row["M"]): Decimal(row["cost"]) for row in rows}
    small_plus, small_minus, _ = enumerate_values(max(costs))
    theorem_small = small_plus | small_minus
    endpoint_failures = []
    for m in sorted(value for value in theorem_small if value < max(costs)):
        if not costs[m] < costs[m + 1]:
            endpoint_failures.append({"M": m, "cost": str(costs[m]), "next": str(costs[m + 1])})

    # Check the exact algebraic inequality on every enumerated parameter pair,
    # without relying on floating point or the candidate table.
    inequality_failures = []
    u = 1
    limit = 10_000_000
    while 10 * u * u - 8 * u + 1 <= limit:
        vmax = (limit + 4 * u - 1) // (10 * u - 4)
        for v in range(u, vmax + 1):
            if u * u + v * v >= 3 * u * v:
                continue
            # T^2 - 5M/2 < 5/2 is equivalent to u^2+v^2<3uv.
            for sign in (-1, 1):
                m = 10 * u * v + 4 * sign * (u + v) + 1
                if 0 < m <= limit:
                    score = 10 * u * v + 4 * sign * (u + v) + 1
                    if score != m or not u * u + v * v < 3 * u * v:
                        inequality_failures.append({"u": u, "v": v, "sign": sign, "M": m})
        u += 1

    digest_lines = [
        f"{item['limit']}|{item['plus_distinct']}|{item['minus_distinct']}|{item['overlap']}|{item['union_distinct']}"
        for item in census
    ]
    result = {
        "table": str(table_path),
        "table_sha256": hashlib.sha256(_ws.read_bytes(table_path)).hexdigest(),
        "census": census,
        "largest_limit": 10_000_000,
        "largest_limit_admissible_pairs": final_pairs,
        "largest_limit_union": len(final_plus | final_minus),
        "small_limit_distinct_steps": len(theorem_small),
        "candidate_endpoint_failures_through_999": endpoint_failures,
        "exact_inequality_failures": inequality_failures,
        "all_checks_pass": not endpoint_failures and not inequality_failures,
        "evidence_role": "The integer identity proves actual-step status; the table comparison is only a regression check.",
        "digest_sha256": hashlib.sha256("\n".join(digest_lines).encode()).hexdigest(),
    }
    write_json_report(output_path, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    main(args.table, args.output)
