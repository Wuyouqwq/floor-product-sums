#!/usr/bin/env python3
"""Search equivalent finer rational grids at each candidate cost through M=100.

For a base grid (L,d), scale k uses (kL,k^2 d), hence exactly the same cost.
Vectors are canonicalized as rational coefficients over one squarefree radical, so
the same vector found at several scales is counted once.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.verify_frontier import (
    PLATEAUS,
    Plateau,
    cost_key,
    floor_score,
    vector_key,
)


def fraction_text(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def canonical_json(key: tuple[int, tuple[Fraction, ...]]) -> dict[str, object]:
    s, coeffs = key
    return {
        "squarefree_denominator": s,
        "coefficients_over_sqrt_s": [fraction_text(v) for v in coeffs],
    }


def enumerate_grid(
    p: Plateau, scale: int
) -> tuple[dict[int, list[tuple[int, ...]]], int, int, int]:
    """Return relevant types, maximum score, leaves visited, branches pruned."""
    L = p.L * scale
    d = p.d * scale * scale
    types: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    maximum_score = floor_score(tuple(v * scale for v in p.representative), d)
    prefix: list[int] = []
    leaves = 0
    pruned = 0

    def visit(remaining: int, maximum: int, score: int, prefix_sum: int) -> None:
        nonlocal maximum_score, leaves, pruned
        if remaining == 0:
            leaves += 1
            if score > maximum_score:
                maximum_score = score
            if score >= p.lo:
                types[score].append(tuple(prefix))
            return

        # Safe upper bound: discard all floors, then bound cross and internal
        # products using only the remaining total mass.
        cross_upper = sum((old * remaining) // d for old in prefix)
        internal_upper = (remaining * (remaining - 1)) // (2 * d)
        upper = score + cross_upper + internal_upper
        if upper < p.lo:
            pruned += 1
            return

        for head in range(min(maximum, remaining), 0, -1):
            extra = sum((head * old) // d for old in prefix)
            prefix.append(head)
            visit(remaining - head, head, score + extra, prefix_sum + head)
            prefix.pop()

    visit(L, L, 0, 0)
    return types, maximum_score, leaves, pruned


def audit_scaled(p: Plateau, max_total: int) -> dict[str, object]:
    max_scale = max(1, max_total // p.L)
    union: dict[int, dict[tuple[int, tuple[Fraction, ...]], dict[str, object]]] = defaultdict(dict)
    grids: list[dict[str, object]] = []
    overall_max = -1
    for scale in range(1, max_scale + 1):
        L = p.L * scale
        d = p.d * scale * scale
        types, grid_max, leaves, pruned = enumerate_grid(p, scale)
        overall_max = max(overall_max, grid_max)
        grids.append(
            {
                "scale": scale,
                "L": L,
                "d": d,
                "maximum_score": grid_max,
                "visited_relevant_leaves": leaves,
                "pruned_branches": pruned,
                "relevant_type_count_before_cross_scale_dedup": sum(len(v) for v in types.values()),
            }
        )
        for score, partitions in types.items():
            for q in partitions:
                key = vector_key(q, d)
                if key not in union[score]:
                    union[score][key] = {
                        "canonical": canonical_json(key),
                        "source": {"scale": scale, "L": L, "d": d, "q": list(q)},
                    }

    exact = {str(score): list(union.get(score, {}).values()) for score in range(p.lo, p.hi + 1)}
    return {
        "range": [p.lo, p.hi],
        "cost_label": p.label,
        "cost_square": {
            "numerator": Fraction(p.L * p.L, p.d).numerator,
            "denominator": Fraction(p.L * p.L, p.d).denominator,
        },
        "base_grid": {"L": p.L, "d": p.d},
        "max_total": max_total,
        "scales": list(range(1, max_scale + 1)),
        "grids": grids,
        "maximum_score_across_scanned_grids": overall_max,
        "exact_score_unique_types": exact,
        "exact_score_unique_counts": {score: len(types) for score, types in exact.items()},
        "candidate_step_multiplicity_grid_union": len(exact[str(p.hi)]),
    }


def render_markdown(results: list[dict[str, object]], max_total: int) -> str:
    lines = [
        "# 等成本细分母网格扫描",
        "",
        f"> 对每个基础 `(L,d)` 扫描所有 `k`，使 `kL≤{max_total}`；若基础 `L` 已超过限制，仍扫描 `k=1`。",
        "> 不同尺度所得向量按平方自由根号与有理系数规范化去重。计数仍只是已扫描网格的下界。",
        "",
        "| M | 成本 | 尺度 | 扫描网格并集重数 | 新类型（相对 k=1） | 网格最高分 |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        hi = str(r["range"][1])
        all_types = r["exact_score_unique_types"][hi]
        base_count = sum(1 for item in all_types if item["source"]["scale"] == 1)
        lines.append(
            f"| {hi} | {r['cost_label']} | {','.join(map(str, r['scales']))} | "
            f"{len(all_types)} | {len(all_types)-base_count} | {r['maximum_score_across_scanned_grids']} |"
        )
    lines.extend(
        [
            "",
            "特别说明：`M=31` 的第二个已知核心只在 `k=2` 网格出现，因此这种跨尺度扫描是必要的。",
            "完整构造见 `scaled_results.json` 与 `scaled_results.jsonl`。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-total", type=int, default=64)
    parser.add_argument("--out-dir", type=Path, default=Path("research/verify"))
    args = parser.parse_args()

    results = [audit_scaled(p, args.max_total) for p in PLATEAUS]
    errors = [
        f"M={r['range'][1]} scanned max {r['maximum_score_across_scanned_grids']}"
        for r in results
        if r["maximum_score_across_scanned_grids"] != r["range"][1]
    ]
    payload = {
        "metadata": {
            "scope": "finite union of equivalent-cost common-denominator grids",
            "max_total": args.max_total,
            "warning": "not an unrestricted-real multiplicity or optimality proof",
            "canonicalization": "permutation removed; equivalent denominator scalings deduplicated",
        },
        "errors": errors,
        "plateaus": results,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "scaled_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    rows = []
    all_score_rows = []
    for r in results:
        hi = str(r["range"][1])
        rows.append(
            json.dumps(
                {
                    "score": int(hi),
                    "cost_label": r["cost_label"],
                    "cost_key": r["cost_square"],
                    "denominator": r["base_grid"]["d"],
                    "multiplicity_grid": r["candidate_step_multiplicity_grid_union"],
                    "canonical_constructions": r["exact_score_unique_types"][hi],
                    "scales": r["scales"],
                    "scope": f"all equivalent grids with scaled total <= {args.max_total}, plus base grid",
                },
                ensure_ascii=False,
            )
        )
        for score in range(int(r["range"][0]), int(r["range"][1]) + 1):
            score_text = str(score)
            all_score_rows.append(
                json.dumps(
                    {
                        "score": score,
                        "is_candidate_step": score_text == hi,
                        "cost_label": r["cost_label"],
                        "cost_key": r["cost_square"],
                        "denominator": r["base_grid"]["d"],
                        "multiplicity_grid": r["exact_score_unique_counts"][score_text],
                        "canonical_constructions": r["exact_score_unique_types"][score_text],
                        "scales": r["scales"],
                        "scope": f"union of equivalent grids with scaled total <= {args.max_total}, plus base grid",
                    },
                    ensure_ascii=False,
                )
            )
    _ws.output_path(args.out_dir / "scaled_results.jsonl").write_text(
        "\n".join(rows) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "scaled_all_scores.jsonl").write_text(
        "\n".join(all_score_rows) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "SCALED_RESULTS.md").write_text(
        render_markdown(results, args.max_total), encoding="utf-8"
    )
    if errors:
        raise SystemExit("; ".join(errors))
    print(f"scanned {len(results)} costs through scaled total {args.max_total}")


if __name__ == "__main__":
    main()
