#!/usr/bin/env python3
"""Search zero-loss rational splits of candidate-step constructions.

Coordinates are represented as c_i/sqrt(s) with squarefree s and rational c_i.
The search is complete only for same-radical split pieces whose reduced
denominators do not exceed the requested bound.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from collections import deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def parse_fraction(text: str) -> Fraction:
    return Fraction(text)


def canonical(coeffs: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(sorted((v for v in coeffs if v > 0), reverse=True))


def floor_fraction(v: Fraction) -> int:
    return v.numerator // v.denominator


def score(coeffs: tuple[Fraction, ...], s: int) -> int:
    return sum(
        floor_fraction(coeffs[i] * coeffs[j] / s)
        for i in range(len(coeffs))
        for j in range(i + 1, len(coeffs))
    )


@lru_cache(maxsize=None)
def fraction_candidates(upper: Fraction, max_denominator: int) -> tuple[Fraction, ...]:
    values: set[Fraction] = set()
    for den in range(1, max_denominator + 1):
        max_num = (upper.numerator * den) // upper.denominator
        for num in range(1, max_num + 1):
            value = Fraction(num, den)
            if value <= upper and value.denominator <= max_denominator:
                values.add(value)
    return tuple(sorted(values))


def one_splits(
    coeffs: tuple[Fraction, ...], s: int, max_denominator: int
) -> set[tuple[Fraction, ...]]:
    output: set[tuple[Fraction, ...]] = set()
    # Splitting two equal coordinates produces the same canonical child.  Large
    # frontier constructions often contain dozens of repeated coordinates, so
    # scan each distinct coordinate value only once.
    processed_values: set[Fraction] = set()
    for index, c in enumerate(coeffs):
        if c in processed_values:
            continue
        processed_values.add(c)
        external = coeffs[:index] + coeffs[index + 1 :]
        for a in fraction_candidates(c / 2, max_denominator):
            b = c - a
            if b.denominator > max_denominator:
                continue
            if a * b >= s:  # actual product (a/sqrt(s))*(b/sqrt(s)) must be < 1
                continue
            target_floors = [floor_fraction(c * z / s) for z in external]
            split_floors = [floor_fraction(a * z / s) + floor_fraction(b * z / s) for z in external]
            if split_floors != target_floors:
                continue
            child = canonical(external + (a, b))
            # The external floor sums agree coordinatewise and a*b/s<1, so
            # the new internal edge contributes zero.  These two checks are
            # already an exact proof that the total floor score is preserved;
            # recomputing all O(n^2) pairs is redundant (and costly for the
            # 100+ coordinate final_v2 constructions).
            output.add(child)
    return output


def closure(
    seeds: set[tuple[Fraction, ...]],
    s: int,
    max_denominator: int,
    max_support: int,
    max_states: int,
) -> tuple[set[tuple[Fraction, ...]], bool]:
    seen = set(seeds)
    queue = deque(seeds)
    truncated = False
    while queue:
        current = queue.popleft()
        if len(current) >= max_support:
            continue
        for child in one_splits(current, s, max_denominator):
            if child in seen:
                continue
            seen.add(child)
            if len(seen) >= max_states:
                truncated = True
                return seen, truncated
            queue.append(child)
    return seen, truncated


def vector_json(s: int, coeffs: tuple[Fraction, ...]) -> dict[str, object]:
    return {
        "squarefree_denominator": s,
        "coefficients_over_sqrt_s": [str(v) for v in coeffs],
        "support": len(coeffs),
        "score": score(coeffs, s),
    }


def render_markdown(
    records: list[dict[str, object]], max_denominator: int, all_scores: bool
) -> str:
    lines = [
        "# 同根号有理无损拆分闭包" + ("（全部 M≤100）" if all_scores else "（候选台阶）"),
        "",
        f"> 枚举拆分片段的约分后分母不超过 `{max_denominator}`。这是有限范围完整搜索，不覆盖跨根号或一般无理拆分。",
        "",
        "| M | 根号类 s | 初始类型 | 闭包类型 | 新类型 | 截断 |",
        "|---:|---:|---:|---:|---:|---|",
    ]
    for r in records:
        lines.append(
            f"| {r['score']} | {r['squarefree_denominator']} | {r['seed_count']} | "
            f"{r['closure_count']} | {r['new_count']} | {r['truncated']} |"
        )
    lines.extend(
        [
            "",
            "只有闭包计数增加的项目才代表发现了已扫描细网格之外的同根号有理拆分类型。",
            "全部向量见 `split_results.json`/`split_results.jsonl`。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument("--scaled-results", type=Path, default=here / "scaled_results.json")
    parser.add_argument("--max-denominator", type=int, default=64)
    parser.add_argument("--max-support", type=int, default=30)
    parser.add_argument("--max-states", type=int, default=10_000)
    parser.add_argument(
        "--all-scores",
        action="store_true",
        help="scan every exact plateau score instead of candidate step endpoints only",
    )
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    data = json.loads(_ws.read_text(args.scaled_results, encoding="utf-8"))
    records = []
    for p in data["plateaus"]:
        endpoint = int(p["range"][1])
        score_items = (
            p["exact_score_unique_types"].items()
            if args.all_scores
            else [(str(endpoint), p["exact_score_unique_types"][str(endpoint)])]
        )
        for score_text, items in score_items:
            M = int(score_text)
            grouped: dict[int, set[tuple[Fraction, ...]]] = {}
            for item in items:
                canonical_data = item["canonical"]
                s = int(canonical_data["squarefree_denominator"])
                coeffs = canonical(
                    tuple(parse_fraction(v) for v in canonical_data["coefficients_over_sqrt_s"])
                )
                grouped.setdefault(s, set()).add(coeffs)
            for s, seeds in grouped.items():
                found, truncated = closure(
                    seeds, s, args.max_denominator, args.max_support, args.max_states
                )
                records.append(
                    {
                        "score": M,
                        "is_candidate_step": M == endpoint,
                        "cost_label": p["cost_label"],
                        "cost_key": p["cost_square"],
                        "squarefree_denominator": s,
                        "seed_count": len(seeds),
                        "closure_count": len(found),
                        "new_count": len(found - seeds),
                        "truncated": truncated,
                        "max_piece_denominator": args.max_denominator,
                        "max_support": args.max_support,
                        "constructions": [vector_json(s, v) for v in sorted(found, reverse=True)],
                        "new_constructions": [
                            vector_json(s, v) for v in sorted(found - seeds, reverse=True)
                        ],
                        "scope": "same-squarefree-radical rational zero-loss split closure within denominator/support bounds",
                    }
                )

    payload = {
        "metadata": {
            "max_piece_denominator": args.max_denominator,
            "max_support": args.max_support,
            "max_states_per_score_and_radical": args.max_states,
            "all_scores": args.all_scores,
            "warning": "does not include cross-radical or irrational splits",
        },
        "summary": {
            "record_count": len(records),
            "new_type_count": sum(r["new_count"] for r in records),
            "truncated_record_count": sum(bool(r["truncated"]) for r in records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    stem = "split_all_results" if args.all_scores else "split_results"
    md_name = "SPLIT_ALL_RESULTS.md" if args.all_scores else "SPLIT_RESULTS.md"
    _ws.output_path(args.out_dir / f"{stem}.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / f"{stem}.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / md_name).write_text(
        render_markdown(records, args.max_denominator, args.all_scores), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
