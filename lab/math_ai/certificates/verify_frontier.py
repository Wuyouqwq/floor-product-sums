#!/usr/bin/env python3
"""Exact-grid audit for the candidate frontier through M=100.

This deliberately proves only statements inside a fixed common-denominator grid:
for x_i = q_i/sqrt(d), q is an integer partition of L.  All floor scores and
cost comparisons are exact integer/rational arithmetic.  The output separates
these finite-grid facts from any claim about the unrestricted real problem.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Iterator, Sequence

from math_ai.certificates.exact import pairwise_floor_score, partitions_desc, score_count_report


@dataclass(frozen=True)
class Plateau:
    lo: int
    hi: int
    L: int
    d: int
    label: str
    representative: tuple[int, ...]


PLATEAUS: tuple[Plateau, ...] = (
    Plateau(1, 1, 2, 1, "2", (1, 1)),
    Plateau(2, 2, 4, 2, "2sqrt(2)", (2, 2)),
    Plateau(3, 3, 3, 1, "3", (1, 1, 1)),
    Plateau(4, 4, 5, 2, "5/sqrt(2)", (2, 2, 1)),
    Plateau(5, 6, 4, 1, "4", (1, 1, 1, 1)),
    Plateau(7, 7, 8, 3, "8/sqrt(3)", (3, 3, 2)),
    Plateau(8, 8, 12, 6, "2sqrt(6)", (4, 3, 3, 2)),
    Plateau(9, 9, 7, 2, "7/sqrt(2)", (2, 2, 2, 1)),
    Plateau(10, 10, 5, 1, "5", (1, 1, 1, 1, 1)),
    Plateau(11, 12, 8, 2, "4sqrt(2)", (2, 2, 2, 2)),
    Plateau(13, 15, 6, 1, "6", (1, 1, 1, 1, 1, 1)),
    Plateau(16, 16, 9, 2, "9/sqrt(2)", (2, 2, 2, 2, 1)),
    Plateau(17, 18, 12, 3, "4sqrt(3)", (3, 3, 3, 3)),
    Plateau(19, 21, 7, 1, "7", (1, 1, 1, 1, 1, 1, 1)),
    Plateau(22, 22, 13, 3, "13/sqrt(3)", (3, 3, 3, 3, 1)),
    Plateau(23, 25, 11, 2, "11/sqrt(2)", (2, 2, 2, 2, 2, 1)),
    Plateau(26, 28, 8, 1, "8", (1,) * 8),
    Plateau(29, 30, 12, 2, "6sqrt(2)", (2,) * 6),
    Plateau(31, 31, 20, 5, "4sqrt(5)", (5, 5, 5, 3, 2)),
    Plateau(32, 36, 9, 1, "9", (1,) * 9),
    Plateau(37, 37, 58, 36, "29/3", (12, 12, 12, 9, 9, 4)),
    Plateau(38, 38, 24, 6, "4sqrt(6)", (6, 6, 4, 3, 3, 2)),
    Plateau(39, 40, 17, 3, "17/sqrt(3)", (3, 3, 3, 3, 3, 2)),
    Plateau(41, 42, 14, 2, "7sqrt(2)", (2,) * 7),
    Plateau(43, 45, 10, 1, "10", (1,) * 10),
    Plateau(46, 49, 15, 2, "15/sqrt(2)", (2,) * 7 + (1,)),
    Plateau(50, 51, 19, 3, "19/sqrt(3)", (3,) * 6 + (1,)),
    Plateau(52, 55, 11, 1, "11", (1,) * 11),
    Plateau(56, 56, 16, 2, "8sqrt(2)", (2,) * 8),
    Plateau(57, 57, 20, 3, "20/sqrt(3)", (3,) * 6 + (2,)),
    Plateau(58, 58, 41, 12, "41/sqrt(12)", (6,) * 5 + (4, 4, 3)),
    Plateau(59, 66, 12, 1, "12", (1,) * 12),
    Plateau(67, 67, 76, 36, "38/3", (12, 12, 12, 9, 9, 9, 9, 4)),
    Plateau(68, 70, 22, 3, "22/sqrt(3)", (3,) * 7 + (1,)),
    Plateau(71, 72, 18, 2, "9sqrt(2)", (2,) * 9),
    Plateau(73, 78, 13, 1, "13", (1,) * 13),
    Plateau(79, 81, 19, 2, "19/sqrt(2)", (2,) * 9 + (1,)),
    Plateau(82, 84, 24, 3, "8sqrt(3)", (3,) * 8),
    Plateau(85, 91, 14, 1, "14", (1,) * 14),
    Plateau(92, 92, 25, 3, "25/sqrt(3)", (3,) * 8 + (1,)),
    Plateau(93, 93, 51, 12, "51/sqrt(12)", (6,) * 6 + (4,) * 3 + (3,)),
    Plateau(94, 100, 21, 2, "21/sqrt(2)", (2,) * 10 + (1,)),
)


def floor_score(q: Sequence[int], d: int) -> int:
    return pairwise_floor_score(q, d)


def squarefree_decomposition(d: int) -> tuple[int, int]:
    """Return squarefree s and a with d=s*a^2."""
    s = 1
    a = 1
    n = d
    p = 2
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        a *= p ** (exponent // 2)
        if exponent % 2:
            s *= p
        p += 1
    if n > 1:
        s *= n
    return s, a


def cost_key(L: int, d: int) -> tuple[int, Fraction]:
    """Canonical positive cost (c/sqrt(s)) as (squarefree s, rational c)."""
    s, a = squarefree_decomposition(d)
    return s, Fraction(L, a)


def vector_key(q: Sequence[int], d: int) -> tuple[int, tuple[Fraction, ...]]:
    """Canonical vector up to equivalent denominator scaling and permutation."""
    s, a = squarefree_decomposition(d)
    coeffs = tuple(sorted((Fraction(v, a) for v in q), reverse=True))
    return s, coeffs


def vector_key_json(q: Sequence[int], d: int) -> dict[str, object]:
    s, coeffs = vector_key(q, d)
    return {
        "squarefree_denominator": s,
        "coefficients_over_sqrt_s": [str(v) for v in coeffs],
    }


def decimal_cost(L: int, d: int, precision: int = 80) -> str:
    getcontext().prec = precision
    return str(Decimal(L) / Decimal(d).sqrt())


def partition_number(n: int) -> int:
    ways = [0] * (n + 1)
    ways[0] = 1
    for part in range(1, n + 1):
        for total in range(part, n + 1):
            ways[total] += ways[total - part]
    return ways[n]


def audit_plateau(p: Plateau, keep_all: bool) -> dict[str, object]:
    by_score: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    counts: dict[int, int] = defaultdict(int)
    rep_score = floor_score(p.representative, p.d)
    maximum_score = rep_score
    explored_leaves = 0

    # Incremental recursion is materially faster than recomputing O(r^2) at
    # every partition.  A safe continuous upper bound prunes branches unable
    # to reach the left edge of this candidate plateau.
    prefix: list[int] = []

    def visit(remaining: int, maximum: int, score: int, prefix_sum: int) -> None:
        nonlocal maximum_score, explored_leaves
        if remaining == 0:
            explored_leaves += 1
            q = tuple(prefix)
            counts[score] += 1
            if score > maximum_score:
                maximum_score = score
            if keep_all or score >= p.lo:
                by_score[score].append(q)
            return

        cross_upper = sum((old * remaining) // p.d for old in prefix)
        internal_upper = (remaining * (remaining - 1)) // (2 * p.d)
        upper = score + cross_upper + internal_upper
        if not keep_all and upper < p.lo:
            return

        for head in range(min(maximum, remaining), 0, -1):
            extra = sum((head * old) // p.d for old in prefix)
            prefix.append(head)
            visit(remaining - head, head, score + extra, prefix_sum + head)
            prefix.pop()

    visit(p.L, p.L, 0, 0)
    partition_count = partition_number(p.L)
    exact_types: dict[str, list[list[int]]] = {}
    for score in range(p.lo, p.hi + 1):
        exact_types[str(score)] = [list(q) for q in by_score.get(score, ())]

    maximizing = by_score.get(maximum_score, [])
    s, coeff = cost_key(p.L, p.d)
    return {
        "range": [p.lo, p.hi],
        "L": p.L,
        "d": p.d,
        "cost_label": p.label,
        "cost_decimal_80": decimal_cost(p.L, p.d),
        "canonical_cost": {"squarefree": s, "coefficient_over_sqrt_s": str(coeff)},
        "integer_partition_count": partition_count,
        "explored_partition_leaves_after_safe_upper_bound_pruning": explored_leaves,
        "maximum_score_in_grid": maximum_score,
        "maximizer_count_in_grid": counts[maximum_score],
        "maximizers": [list(q) for q in maximizing],
        "representative": list(p.representative),
        "representative_score": rep_score,
        "representative_valid": sum(p.representative) == p.L and rep_score == p.hi,
        "exact_score_counts": {str(score): counts.get(score, 0) for score in range(p.lo, p.hi + 1)},
        "exact_score_types": exact_types,
    }


def build_summary(results: list[dict[str, object]]) -> dict[str, object]:
    errors: list[str] = []
    cost_squares: list[Fraction] = []
    for p, r in zip(PLATEAUS, results):
        if not r["representative_valid"]:
            errors.append(f"representative invalid at M={p.hi}")
        if r["maximum_score_in_grid"] != p.hi:
            errors.append(
                f"grid maximum mismatch at cost {p.label}: expected {p.hi}, got {r['maximum_score_in_grid']}"
            )
        cost_squares.append(Fraction(p.L * p.L, p.d))
    for prev, cur, p in zip(cost_squares, cost_squares[1:], PLATEAUS[1:]):
        if cur <= prev:
            errors.append(f"candidate costs not strictly increasing before M={p.lo}")

    multiplicity = {}
    plateau_witnesses = {}
    for p, r in zip(PLATEAUS, results):
        hi = str(p.hi)
        score_report = score_count_report(
            {int(score): int(count) for score, count in r["exact_score_counts"].items()},
            p.hi,
        )
        multiplicity[hi] = {
            "cost": p.label,
            "minimal_grid": {"L": p.L, "d": p.d},
            "count": score_report["exact_count"],
            "types": r["exact_score_types"][hi],
            "scope": "all integer partitions q of L in x=q/sqrt(d), modulo permutation only",
        }
        for score in range(p.lo, p.hi + 1):
            types = r["exact_score_types"][str(score)]
            plateau_witnesses[str(score)] = {
                "cost": p.label,
                "L": p.L,
                "d": p.d,
                "count_in_minimal_grid": len(types),
                "first_witness": types[0] if types else None,
                "all_types": types,
            }

    return {
        "scope_warning": (
            "Finite common-denominator grid audit only. Counts are not unrestricted-real multiplicities, "
            "and candidate costs are not proved globally minimal by this computation."
        ),
        "errors": errors,
        "all_representatives_exact": not any("representative invalid" in e for e in errors),
        "all_grid_maxima_match_claimed_plateau_end": not any(
            "grid maximum mismatch" in e for e in errors
        ),
        "candidate_costs_strictly_increasing_exactly": not any(
            "not strictly increasing" in e for e in errors
        ),
        "step_multiplicity_lower_bounds_in_minimal_grid": multiplicity,
        "plateau_exact_score_witnesses_in_minimal_grid": plateau_witnesses,
    }


def render_markdown(summary: dict[str, object], results: list[dict[str, object]]) -> str:
    lines = [
        "# M≤100 候选前沿：精确网格复核与多重构造",
        "",
        "> 范围声明：这里只穷举每个平台所列的最小公共分母网格 "
        "`x=q/sqrt(d), sum(q)=L`。得分与成本比较完全精确；但这不是全实域最优性或全实域重数证明。",
        "",
        "## 总体检查",
        "",
        f"- 全部代表构造精确得分正确：`{summary['all_representatives_exact']}`",
        f"- 每个最小网格的最高得分等于声称的平台右端：`{summary['all_grid_maxima_match_claimed_plateau_end']}`",
        f"- 候选成本严格递增（比较成本平方的有理数）：`{summary['candidate_costs_strictly_increasing_exactly']}`",
        f"- 错误：`{summary['errors']}`",
        "",
        "## 实际台阶的最小网格多重数",
        "",
        "| M | 成本 | 网格 `(L,d)` | 同成本同分构造数 | 规范整数分拆 |",
        "|---:|---:|---:|---:|---|",
    ]
    mult = summary["step_multiplicity_lower_bounds_in_minimal_grid"]
    for p in PLATEAUS:
        item = mult[str(p.hi)]
        types = "; ".join(str(tuple(v)) for v in item["types"])
        lines.append(f"| {p.hi} | {p.label} | ({p.L},{p.d}) | {item['count']} | {types} |")

    lines.extend(
        [
            "",
            "## 平台内部恰好得分见证",
            "",
            "| M | 成本 | 网格内构造数 | 首个见证 `q`（向量为 `q/sqrt(d)`） |",
            "|---:|---:|---:|---|",
        ]
    )
    witnesses = summary["plateau_exact_score_witnesses_in_minimal_grid"]
    for m in range(1, 101):
        item = witnesses[str(m)]
        lines.append(
            f"| {m} | {item['cost']} | {item['count_in_minimal_grid']} | "
            f"`{tuple(item['first_witness']) if item['first_witness'] else None}`; d={item['d']} |"
        )

    lines.extend(
        [
            "",
            "## 解释",
            "",
            "- 若某台阶的网格计数大于 1，它立即给出全问题重数的下界（条件是该候选成本确为全局最优）。",
            "- 网格计数等于 1 不能推出全局唯一；其他分母、无理比例或不同完全核心仍可能给出同成本构造。",
            "- 平台内部每个 `M` 都在其最小网格中找到了恰好得分见证，因而候选表在 `M≤100` 上支持“预算得分无洞”猜想。",
            "- 机器可读的全类型清单见 `results.json`。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=Path("research/verify"))
    parser.add_argument("--keep-all-scores", action="store_true")
    args = parser.parse_args()

    results = [audit_plateau(p, args.keep_all_scores) for p in PLATEAUS]
    summary = build_summary(results)
    payload = {
        "metadata": {
            "arithmetic": "exact integer floors; exact Fraction comparisons; Decimal only for display",
            "equivalence": "coordinate permutations ignored because q is enumerated as a descending partition",
            "scope": "minimal listed common-denominator grid for each candidate plateau through M=100",
        },
        "summary": summary,
        "plateaus": results,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "RESULTS.md").write_text(
        render_markdown(summary, results), encoding="utf-8"
    )

    jsonl_rows: list[str] = []
    witnesses = summary["plateau_exact_score_witnesses_in_minimal_grid"]
    multiplicities = summary["step_multiplicity_lower_bounds_in_minimal_grid"]
    for p in PLATEAUS:
        cost_sq = Fraction(p.L * p.L, p.d)
        for score in range(p.lo, p.hi + 1):
            witness = witnesses[str(score)]
            row = {
                "score": score,
                "is_candidate_step": score == p.hi,
                "cost_label": p.label,
                "cost_key": {
                    "squared_numerator": cost_sq.numerator,
                    "squared_denominator": cost_sq.denominator,
                },
                "denominator": p.d,
                "total_numerator": p.L,
                "canonical_constructions": [vector_key_json(q, p.d) for q in witness["all_types"]],
                "integer_partitions": witness["all_types"],
                "multiplicity_grid": witness["count_in_minimal_grid"],
                "scope": "complete minimal listed q/sqrt(d) grid; permutations removed; not all real vectors",
            }
            if score == p.hi:
                row["step_multiplicity_grid"] = multiplicities[str(score)]["count"]
            jsonl_rows.append(json.dumps(row, ensure_ascii=False))
    _ws.output_path(args.out_dir / "results.jsonl").write_text(
        "\n".join(jsonl_rows) + "\n", encoding="utf-8"
    )

    if summary["errors"]:
        raise SystemExit("; ".join(summary["errors"]))
    print(f"audited {len(results)} plateaus; wrote {args.out_dir / 'results.json'}")


if __name__ == "__main__":
    main()
