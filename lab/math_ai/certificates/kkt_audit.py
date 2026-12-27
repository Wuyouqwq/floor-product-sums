#!/usr/bin/env python3
"""KKT stationarity audit for all exact-score minimal-grid witnesses.

For x=q/sqrt(d), the floor-demand graph has a_ij=floor(q_i q_j/d).
At x, an edge is tight exactly when q_i q_j is divisible by d and a_ij>0.
KKT feasibility reduces to an integer-incidence cone problem B*mu=q, mu>=0.
We solve NNLS numerically, rationalize the multipliers, and then verify the
certificate again using exact Fraction arithmetic.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from math_ai.certificates.verify_frontier import PLATEAUS, floor_score, vector_key, vector_key_json


def nnls_active_set(A: np.ndarray, b: np.ndarray, tol: float = 1e-11) -> tuple[np.ndarray, float]:
    """Small Lawson-Hanson style nonnegative least-squares solver."""
    _, m = A.shape
    x = np.zeros(m, dtype=float)
    passive = np.zeros(m, dtype=bool)
    for _outer in range(10 * max(1, m)):
        residual = b - A @ x
        w = A.T @ residual
        candidates = np.where(~passive & (w > tol))[0]
        if not len(candidates):
            return x, float(np.linalg.norm(residual, ord=np.inf))
        entering = candidates[np.argmax(w[candidates])]
        passive[entering] = True

        for _inner in range(10 * max(1, m)):
            z = np.zeros(m, dtype=float)
            AP = A[:, passive]
            z[passive], *_ = np.linalg.lstsq(AP, b, rcond=None)
            if np.all(z[passive] > tol):
                x = z
                break
            bad = passive & (z <= tol)
            denom = x[bad] - z[bad]
            valid = denom > tol
            alpha = np.min(x[bad][valid] / denom[valid]) if np.any(valid) else 0.0
            x = x + alpha * (z - x)
            leaving = passive & (x <= tol)
            passive[leaving] = False
            x[leaving] = 0.0
        else:
            break
    return x, float(np.linalg.norm(b - A @ x, ord=np.inf))


def exact_incidence_check(
    n: int, edges: list[tuple[int, int]], q: tuple[int, ...], multipliers: list[Fraction]
) -> bool:
    sums = [Fraction(0) for _ in range(n)]
    for (i, j), value in zip(edges, multipliers):
        if value < 0:
            return False
        sums[i] += value
        sums[j] += value
    return sums == [Fraction(v) for v in q]


def audit_vector(score: int, q: tuple[int, ...], d: int, source: str) -> dict[str, object]:
    n = len(q)
    actual_score = floor_score(q, d)
    positive_edges = []
    tight_edges = []
    slack_edges = []
    for i in range(n):
        for j in range(i + 1, n):
            product = q[i] * q[j]
            demand = product // d
            if demand > 0:
                positive_edges.append((i, j, demand))
                if product == demand * d:
                    tight_edges.append((i, j))
                else:
                    slack_edges.append((i, j, demand, product - demand * d))

    B = np.zeros((n, len(tight_edges)), dtype=float)
    for col, (i, j) in enumerate(tight_edges):
        B[i, col] = 1.0
        B[j, col] = 1.0
    b = np.array(q, dtype=float)
    if tight_edges:
        mu_float, residual = nnls_active_set(B, b)
    else:
        mu_float, residual = np.zeros(0), float(np.linalg.norm(b, ord=np.inf))
    mu_fraction = [Fraction(float(v)).limit_denominator(1_000_000) for v in mu_float]
    exact_ok = exact_incidence_check(n, tight_edges, q, mu_fraction)
    positive_certificate = [
        {"edge": [i, j], "mu": str(value)}
        for (i, j), value in zip(tight_edges, mu_fraction)
        if value > 0
    ]

    cost_sq = Fraction(sum(q) ** 2, d)
    return {
        "score": score,
        "actual_score": actual_score,
        "cost_key": {
            "squared_numerator": cost_sq.numerator,
            "squared_denominator": cost_sq.denominator,
        },
        "denominator": d,
        "total_numerator": sum(q),
        "integer_partition": list(q),
        "canonical_construction": vector_key_json(q, d),
        "source": source,
        "positive_edge_count": len(positive_edges),
        "tight_edge_count": len(tight_edges),
        "slack_positive_edge_count": len(slack_edges),
        "nnls_inf_residual": residual,
        "exact_rational_kkt_certificate": exact_ok,
        "positive_multipliers": positive_certificate,
        "scope": "certifies global optimality only for this fixed integer demand graph",
    }


def collect_vectors(
    base_results: Path, scaled_results: Path
) -> list[tuple[int, tuple[int, ...], int, str]]:
    base = json.loads(_ws.read_text(base_results, encoding="utf-8"))
    collected: dict[
        tuple[int, tuple[int, tuple[Fraction, ...]]], tuple[int, tuple[int, ...], int, str]
    ] = {}

    for pdef, presult in zip(PLATEAUS, base["plateaus"]):
        for score_text, types in presult["exact_score_types"].items():
            score = int(score_text)
            for q_list in types:
                q = tuple(q_list)
                key = (score, vector_key(q, pdef.d))
                collected[key] = (score, q, pdef.d, "minimal_grid_exact_score")

    if _ws.data_is_file(scaled_results):
        scaled = json.loads(_ws.read_text(scaled_results, encoding="utf-8"))
        for p in scaled["plateaus"]:
            step_score = int(p["range"][1])
            for score_text, items in p["exact_score_unique_types"].items():
                score = int(score_text)
                for item in items:
                    src = item["source"]
                    q = tuple(src["q"])
                    d = int(src["d"])
                    key = (score, vector_key(q, d))
                    if key not in collected:
                        source = (
                            "scaled_grid_candidate_step"
                            if score == step_score
                            else "scaled_grid_exact_score"
                        )
                        collected[key] = (score, q, d, source)
    return sorted(collected.values(), key=lambda item: (item[0], item[2], item[1]))


def render_markdown(records: list[dict[str, object]]) -> str:
    failed = [r for r in records if not r["exact_rational_kkt_certificate"]]
    step_records = [r for r in records if any(p.hi == r["score"] for p in PLATEAUS)]
    lines = [
        "# 固定 floor 图 KKT 精确复核",
        "",
        "> 对最小网格中 M≤100 的全部恰好得分构造，以及细网格新增的台阶构造，验证固定需求图的 KKT 条件。",
        "",
        f"- 审计构造数：**{len(records)}**",
        f"- 候选台阶构造记录数：**{len(step_records)}**",
        f"- 找到精确有理 KKT 证书：**{len(records)-len(failed)}**",
        f"- 未通过：**{len(failed)}**",
        "",
    ]
    if failed:
        lines.extend(
            [
                "## 未通过项目",
                "",
                "| M | q | d | NNLS 无穷范数残差 |",
                "|---:|---|---:|---:|",
            ]
        )
        for r in failed:
            lines.append(
                f"| {r['score']} | `{tuple(r['integer_partition'])}` | {r['denominator']} | {r['nnls_inf_residual']:.3e} |"
            )
    else:
        lines.append(
            "全部记录均通过；也就是说每个列出的恰好得分见证都已经是其自身固定整数图的全局最小点。"
        )
    lines.extend(
        [
            "",
            "这不证明它们在所有整数图/所有实向量中全局最优，但排除了“沿同一个 floor 图继续抛光还能降成本”的遗漏。",
            "逐边非负乘子见 `kkt_results.json`/`kkt_results.jsonl`。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument("--base-results", type=Path, default=here / "results.json")
    parser.add_argument("--scaled-results", type=Path, default=here / "scaled_results.json")
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    vectors = collect_vectors(args.base_results, args.scaled_results)
    records = [audit_vector(score, q, d, source) for score, q, d, source in vectors]
    payload = {
        "metadata": {
            "method": "NNLS active set -> rational reconstruction -> exact incidence equality",
            "condition": "B*mu=q, mu>=0 on product-tight positive demand edges",
            "warning": "fixed-demand-graph certificates, not exhaustive global certificates",
        },
        "summary": {
            "record_count": len(records),
            "exact_certificate_count": sum(
                bool(r["exact_rational_kkt_certificate"]) for r in records
            ),
            "failure_count": sum(not r["exact_rational_kkt_certificate"] for r in records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "kkt_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "kkt_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "KKT_RESULTS.md").write_text(
        render_markdown(records), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
