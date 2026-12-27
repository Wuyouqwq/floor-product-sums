#!/usr/bin/env python3
"""Candidate-alphabet multiplicity audit for final_v2 common-radical points.

This deliberately is not an unrestricted partition enumeration.  For each
square denominator ``d`` it builds the finite alphabet consisting of every
integer numerator used by a final_v2 construction with that same ``d``.  It
then enumerates every count vector over that alphabet with the prescribed
total numerator.  Thus the result is exhaustive *inside the stated alphabet*
and only a lower bound on unrestricted multiplicity.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import itertools
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Sequence

from math_ai.certificates.exact import compressed_pairwise_floor_score, score_count_report
from math_ai.certificates.scan_scaled_grids import canonical_json
from math_ai.certificates.verify_frontier import floor_score, squarefree_decomposition, vector_key

VERSION = 1


def parse_common(row: dict[str, str]) -> tuple[int, tuple[int, ...]]:
    data = json.loads(row["construction_json"])
    if data["kind"] != "common_denominator":
        raise ValueError("not a common-denominator construction")
    return int(data["denominator"]), tuple(int(v) for v in data["parts"])


def score_counts(values: Sequence[int], counts: Sequence[int], d: int) -> int:
    return compressed_pairwise_floor_score(values, counts, d)


def expand_counts(values: Sequence[int], counts: Sequence[int]) -> tuple[int, ...]:
    return tuple(v for v, n in zip(values, counts) for _ in range(n))


def enumerate_count_vectors(
    total_numerator: int,
    d: int,
    alphabet: tuple[int, ...],
    target_score: int,
) -> tuple[list[tuple[int, ...]], int, list[tuple[int, ...]], int, dict[int, int]]:
    """Return exact-target vectors, maximum, maximizers, leaves, and histogram."""
    values = tuple(sorted(alphabet, reverse=True))
    counts = [0] * len(values)
    exact: list[tuple[int, ...]] = []
    maximizers: list[tuple[int, ...]] = []
    maximum = -1
    leaves = 0
    score_histogram: Counter[int] = Counter()

    def visit(index: int, remaining: int, partial_score: int) -> None:
        nonlocal maximum, maximizers, leaves
        v = values[index]
        if index == len(values) - 1:
            if remaining % v:
                return
            c = remaining // v
            counts[index] = c
            cross_per_copy = sum(counts[j] * ((values[j] * v) // d) for j in range(index))
            score = partial_score + c * cross_per_copy + c * (c - 1) // 2 * ((v * v) // d)
            leaves += 1
            score_histogram[score] += 1
            item = tuple(counts)
            if score == target_score:
                exact.append(item)
            if score > maximum:
                maximum = score
                maximizers = [item]
            elif score == maximum:
                maximizers.append(item)
            return

        cross_per_copy = sum(counts[j] * ((values[j] * v) // d) for j in range(index))
        self_weight = (v * v) // d
        for c in range(remaining // v + 1):
            counts[index] = c
            delta = c * cross_per_copy + c * (c - 1) // 2 * self_weight
            visit(index + 1, remaining - c * v, partial_score + delta)
        counts[index] = 0

    visit(0, total_numerator, 0)
    return exact, maximum, maximizers, leaves, dict(score_histogram)


def solve_columns_exact(
    columns: Sequence[Sequence[int]], target: Sequence[int]
) -> list[Fraction] | None:
    """Solve A*x=b exactly when columns are independent; reject otherwise."""
    rows = len(target)
    cols = len(columns)
    matrix = [
        [Fraction(columns[j][i]) for j in range(cols)] + [Fraction(target[i])] for i in range(rows)
    ]
    pivot_rows: list[int] = []
    row = 0
    for col in range(cols):
        pivot = next((r for r in range(row, rows) if matrix[r][col]), None)
        if pivot is None:
            return None
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        scale = matrix[row][col]
        matrix[row] = [v / scale for v in matrix[row]]
        for r in range(rows):
            if r == row or not matrix[r][col]:
                continue
            factor = matrix[r][col]
            matrix[r] = [a - factor * b for a, b in zip(matrix[r], matrix[row])]
        pivot_rows.append(row)
        row += 1
    for r in range(rows):
        if all(matrix[r][c] == 0 for c in range(cols)) and matrix[r][-1] != 0:
            return None
    solution = [matrix[pivot_rows[c]][-1] for c in range(cols)]
    if any(v < 0 for v in solution):
        return None
    if any(
        sum(Fraction(columns[j][i]) * solution[j] for j in range(cols)) != target[i]
        for i in range(rows)
    ):
        return None
    return solution


def compressed_kkt(values: Sequence[int], counts: Sequence[int], d: int) -> dict[str, object]:
    """Exact fixed-graph KKT using symmetry between equal coordinates.

    Any certificate can be averaged over permutations inside value classes, so
    the compressed nonnegative cone system is equivalent to the full one.
    A conic Caratheodory argument guarantees a certificate on at most k
    independent columns, which makes exhaustive support search tiny (k<=4 in
    final_v2).
    """
    active = [(v, n) for v, n in zip(values, counts) if n]
    vals = [v for v, _ in active]
    nums = [n for _, n in active]
    k = len(active)
    edge_classes: list[tuple[int, int]] = []
    columns: list[list[int]] = []
    for i in range(k):
        if nums[i] >= 2 and vals[i] * vals[i] >= d and (vals[i] * vals[i]) % d == 0:
            col = [0] * k
            col[i] = nums[i] - 1
            edge_classes.append((i, i))
            columns.append(col)
        for j in range(i + 1, k):
            product = vals[i] * vals[j]
            if product < d or product % d:
                continue
            col = [0] * k
            col[i] = nums[j]
            col[j] = nums[i]
            edge_classes.append((i, j))
            columns.append(col)

    certificate = None
    for size in range(1, min(k, len(columns)) + 1):
        for chosen in itertools.combinations(range(len(columns)), size):
            solution = solve_columns_exact([columns[j] for j in chosen], vals)
            if solution is not None:
                certificate = [
                    {
                        "value_pair": [vals[edge_classes[j][0]], vals[edge_classes[j][1]]],
                        "uniform_multiplier": str(mu),
                    }
                    for j, mu in zip(chosen, solution)
                    if mu
                ]
                break
        if certificate is not None:
            break
    return {
        "exact_symmetric_kkt_certificate": certificate is not None,
        "distinct_value_count": k,
        "tight_edge_class_count": len(columns),
        "positive_class_multipliers": certificate or [],
        "scope": "exact fixed-floor-graph KKT; symmetry compression is lossless for repeated coordinate classes",
    }


def construction_record(
    values: tuple[int, ...], counts: tuple[int, ...], d: int
) -> dict[str, object]:
    expanded = expand_counts(values, counts)
    return {
        "counts_by_numerator": {str(v): n for v, n in zip(values, counts) if n},
        "integer_partition": list(expanded),
        "denominator": d,
        "canonical": canonical_json(vector_key(expanded, d)),
        "support": len(expanded),
        "kkt": compressed_kkt(values, counts, d),
    }


def audit_row(row: dict[str, str], alphabets: dict[int, tuple[int, ...]]) -> dict[str, object]:
    started = time.perf_counter()
    M = int(row["candidate_score"])
    d, representative = parse_common(row)
    L = sum(representative)
    alphabet = tuple(sorted(alphabets[d], reverse=True))
    if floor_score(representative, d) != M:
        raise ValueError(f"bad representative M={M}")
    exact_counts, maximum, maximizer_counts, leaves, score_histogram = enumerate_count_vectors(
        L, d, alphabet, M
    )
    score_report = score_count_report(score_histogram, M)
    exact_records = [construction_record(alphabet, c, d) for c in exact_counts]
    maximizers = [construction_record(alphabet, c, d) for c in maximizer_counts[:20]]
    cost_sq = Fraction(L * L, d)
    return {
        "version": VERSION,
        "score": M,
        "range_start": int(row["range_start"]),
        "cost_decimal": row["cost_decimal"],
        "cost_expression": row["cost_expression"],
        "cost_key": {
            "squared_numerator": cost_sq.numerator,
            "squared_denominator": cost_sq.denominator,
        },
        "denominator": d,
        "total_numerator": L,
        "candidate_alphabet": list(alphabet),
        "enumerated_count_vectors": leaves,
        "multiplicity_lower_bound": score_report["exact_count"],
        "above_target_count": score_report["above_target_count"],
        "canonical_constructions": exact_records,
        "same_cost_alphabet_max_score": maximum,
        "maximizers": maximizers,
        "overrun": score_report["overrun"],
        "all_exact_types_fixed_graph_kkt": all(
            c["kkt"]["exact_symmetric_kkt_certificate"] for c in exact_records
        ),
        "runtime_seconds": time.perf_counter() - started,
        "evidence_scope": (
            "complete count-vector enumeration over the global final_v2 numerator alphabet "
            f"for denominator d={d}; not unrestricted integer partitions or all-real constructions"
        ),
    }


def render(records: list[dict[str, object]], cost_floor: float) -> str:
    multi = [r for r in records if r["multiplicity_lower_bound"] >= 2]
    overrun = [r for r in records if r["overrun"]]
    failed = [r for r in records if not r["all_exact_types_fixed_graph_kkt"]]
    lines = [
        f"# final_v2 公共分母候选字母表扫描（成本>{cost_floor:g}）",
        "",
        f"- 已审计平台：**{len(records)}**",
        f"- 字母表内重数至少 2：**{len(multi)}**",
        f"- 字母表内 overrun：**{len(overrun)}**",
        f"- 有精确类型未通过固定图 KKT：**{len(failed)}**",
        "",
        "> 每个 d 的字母表取 final_v2 中该 d 出现过的全部整数分子；结果在该字母表内完备，但不是全分拆/全实域结论。",
        "",
        "| M | cost | d | alphabet | mult LB | max score | overrun | KKT |",
        "|---:|---:|---:|---|---:|---:|---|---|",
    ]
    for r in records:
        if (
            r["multiplicity_lower_bound"] >= 2
            or r["overrun"]
            or not r["all_exact_types_fixed_graph_kkt"]
        ):
            lines.append(
                f"| {r['score']} | {r['cost_expression']} | {r['denominator']} | "
                f"`{r['candidate_alphabet']}` | {r['multiplicity_lower_bound']} | "
                f"{r['same_cost_alphabet_max_score']} | {r['overrun']} | "
                f"{r['all_exact_types_fixed_graph_kkt']} |"
            )
    lines.extend(["", "全量构造、计数向量和证书见 JSON/JSONL。", ""])
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument(
        "--csv",
        type=Path,
        default=here.parent
        / "frontier"
        / "merged_m10000"
        / "final_v2"
        / "final_frontier_steps.csv",
    )
    parser.add_argument("--cost-floor", type=float, default=50.0)
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    with _ws.open_input(args.csv, "r", encoding="utf-8", newline="") as handle:
        all_rows = list(csv.DictReader(handle))
    common_rows = [row for row in all_rows if row["kind"] == "common_denominator"]
    alphabets_raw: dict[int, set[int]] = defaultdict(set)
    for row in common_rows:
        d, parts = parse_common(row)
        alphabets_raw[d].update(parts)
    alphabets = {d: tuple(sorted(values, reverse=True)) for d, values in alphabets_raw.items()}
    rows = [row for row in common_rows if float(row["cost_decimal"]) > args.cost_floor]

    records = []
    for index, row in enumerate(rows, 1):
        record = audit_row(row, alphabets)
        records.append(record)
        if record["multiplicity_lower_bound"] >= 2 or record["overrun"]:
            print(
                f"[{index}/{len(rows)}] M={record['score']} mult={record['multiplicity_lower_bound']} "
                f"max={record['same_cost_alphabet_max_score']}",
                flush=True,
            )
    records.sort(key=lambda item: item["score"])
    payload = {
        "metadata": {
            "input_csv": str(args.csv),
            "cost_floor": args.cost_floor,
            "platform_count": len(records),
            "alphabets_by_denominator": {str(d): list(v) for d, v in sorted(alphabets.items())},
            "warning": "multiplicity and maximum are restricted to the explicitly recorded alphabet",
        },
        "summary": {
            "record_count": len(records),
            "multi_count": sum(r["multiplicity_lower_bound"] >= 2 for r in records),
            "overrun_count": sum(bool(r["overrun"]) for r in records),
            "kkt_failure_count": sum(not r["all_exact_types_fixed_graph_kkt"] for r in records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "frontier10000_alphabet_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "frontier10000_alphabet_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "FRONTIER10000_ALPHABET.md").write_text(
        render(records, args.cost_floor), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))
    if payload["summary"]["overrun_count"] or payload["summary"]["kkt_failure_count"]:
        raise SystemExit("alphabet audit found an overrun or KKT failure")


if __name__ == "__main__":
    main()
