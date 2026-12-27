#!/usr/bin/env python3
"""Multiplicity census for the exact fixed-n=4 M=6q+4 symmetric family.

The exact enumeration is over the observed root-A active face of the symmetric
reduction.  Existing common/tight4/local-graph artifacts are then mapped to
canonical floor graphs, so duplicate descriptions do not inflate multiplicity.
This is a candidate-domain result, not uniqueness among all six-edge graphs.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import permutations
import json
import math
from pathlib import Path
import re

HERE = _ws.data_dir("verify")
RESULTS = HERE.parent / "results"
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
COMMON = re.compile(r"^common:d=(\d+):q=(\d+),(\d+),(\d+),(\d+)$")
TIGHT = re.compile(r"^tight4:w=([0-9,]+):h=([0-9]+)$")
SYMMETRIC = re.compile(r"^symmetric:a=(\d+):b=(\d+):e=(\d+):c=(\d+)$")


def square_decomposition(value: int) -> tuple[int, int]:
    """Return squarefree s and f with value=s*f^2."""
    x = value
    square = 1
    p = 2
    while p * p <= x:
        exponent = 0
        while x % p == 0:
            x //= p
            exponent += 1
        square *= p ** (exponent // 2)
        p += 1
    return value // (square * square), square


def target_data(q: int) -> dict[str, int]:
    n = math.isqrt(q)
    r = q + 1
    if q < n * (n + 1):
        d = q + n + 1
        numerator = 4 * r * r + 2 * n * r - n * n
        denominator_extra = r
        branch = 1
    else:
        d = q + n + 2
        numerator = 4 * q + 2 * n + 5
        denominator_extra = 1
        branch = 2
    return {
        "q": q,
        "n": n,
        "r": r,
        "M": 6 * q + 4,
        "branch": branch,
        "d": d,
        "N": numerator,
        "den_extra": denominator_extra,
    }


def exact_root_a_parameters(q: int) -> tuple[set[tuple[int, int, int, int]], Counter[str]]:
    """Enumerate every equal-cost tuple whose minimizer has A=sqrt(a)."""
    data = target_data(q)
    M, d, N, den_extra = data["M"], data["d"], data["N"], data["den_extra"]
    squarefree, square = square_decomposition(d)
    result: set[tuple[int, int, int, int]] = set()
    mechanisms: Counter[str] = Counter()
    t = 1
    while (a := squarefree * t * t) < M:
        # K=T*sqrt(a) is rational exactly when a*d is a square.
        K = Fraction(N * t, den_extra * square)

        # Product-sufficient face: C=b/A,D=e/A and
        # T=(2a+b+e)/sqrt(a).
        if K.denominator == 1:
            pair_sum = K.numerator - 2 * a
            c = M - a - 2 * pair_sum
            if pair_sum >= 2 and c >= 1 and 2 * a >= pair_sum:
                discriminant = pair_sum * pair_sum - 4 * a * c
                if discriminant >= 0:
                    lower_e = max(1, (pair_sum - math.isqrt(discriminant) + 1) // 2)
                    for e in range(lower_e, pair_sum // 2 + 1):
                        b = pair_sum - e
                        if b * e >= a * c:
                            item = (a, b, e, c)
                            if item not in result:
                                mechanisms["root_A_product_sufficient"] += 1
                            result.add(item)

        # Product-deficient face: C=b/A,D=cA/b and
        # T=(2ab+b^2+ac)/(b*sqrt(a)).
        max_b = min((M - a - 3) // 2, math.floor(K - 2 * a - Fraction(1, 10**12)))
        for b in range(1, max_b + 1):
            residual = b * K - 2 * a * b - b * b
            if residual.denominator != 1 or residual <= 0 or residual.numerator % a:
                continue
            c = residual.numerator // a
            remaining = M - a - 2 * b - c
            if remaining < 2 or remaining % 2:
                continue
            e = remaining // 2
            if e > b:
                continue
            if b * b > a * c >= b * e and a * (2 * b + c) >= b * b:
                item = (a, b, e, c)
                if item not in result:
                    mechanisms["root_A_product_deficient"] += 1
                result.add(item)
        t += 1
    return result, mechanisms


def predicted_parameters(q: int) -> list[tuple[int, int, int, int]]:
    data = target_data(q)
    n, r = data["n"], data["r"]
    if data["branch"] == 1:
        return [(r + n, r, r - 1, r - n)]
    d = r + n + 1
    c = r - n - 1
    H = (n + 1) * (n + 1) - r
    J = (1 + math.isqrt(1 + 4 * H)) // 2
    while (J + 1) * J <= H:
        J += 1
    while J * (J - 1) > H:
        J -= 1
    return [(d, r + j - 1, r - j, c) for j in range(1, J + 1)]


def exact_realized_floor_score(item: tuple[int, int, int, int]) -> int:
    """Score of the minimizing vector on either root-A face, using floors."""
    a, b, e, c = item
    if b * e >= a * c:
        # (A,A,C,D)=(sqrt(a),sqrt(a),b/sqrt(a),e/sqrt(a)).
        assert b * e // a == c
        return a + 2 * b + 2 * e + b * e // a
    # (A,A,C,D)=(sqrt(a),sqrt(a),b/sqrt(a),c*sqrt(a)/b).
    assert a * c // b == e
    return a + 2 * b + 2 * (a * c // b) + c


def weights_from_demands(item: tuple[int, int, int, int]) -> tuple[int, ...]:
    a, b, e, c = item
    return (a, b, e, b, e, c)


def matrix_from_weights(weights: tuple[int, ...]) -> list[list[int]]:
    matrix = [[0] * 4 for _ in range(4)]
    for weight, (i, j) in zip(weights, EDGES):
        matrix[i][j] = matrix[j][i] = weight
    return matrix


def canonical_graph(weights: tuple[int, ...]) -> tuple[int, ...]:
    matrix = matrix_from_weights(weights)
    return min(tuple(matrix[p[i]][p[j]] for i, j in EDGES) for p in permutations(range(4)))


def symmetric_parameters(weights: tuple[int, ...]) -> set[tuple[int, int, int, int]]:
    matrix = matrix_from_weights(weights)
    result = set()
    for u, v in EDGES:
        other = [x for x in range(4) if x not in (u, v)]
        k, ell = other
        if matrix[u][k] != matrix[v][k] or matrix[u][ell] != matrix[v][ell]:
            continue
        a, b, e, c = matrix[u][v], matrix[u][k], matrix[u][ell], matrix[k][ell]
        if b < e:
            b, e = e, b
        if min(a, b, e, c) > 0:
            result.add((a, b, e, c))
    return result


def common_weights(description: str) -> tuple[int, ...] | None:
    match = COMMON.match(description)
    if not match:
        return None
    d, *parts = map(int, match.groups())
    return tuple(parts[i] * parts[j] // d for i, j in EDGES)


def description_weights(description: str) -> tuple[int, ...] | None:
    if match := COMMON.match(description):
        d, *parts = map(int, match.groups())
        return tuple(parts[i] * parts[j] // d for i, j in EDGES)
    if match := TIGHT.match(description):
        values = tuple(map(int, match.group(1).split(",")))
        return values if len(values) == 6 else None
    if match := SYMMETRIC.match(description):
        return weights_from_demands(tuple(map(int, match.groups())))
    return None


def scan_existing(
    exact: dict[int, set[tuple[int, int, int, int]]],
) -> tuple[dict[int, dict[tuple[int, ...], set[str]]], Counter[str]]:
    observed: dict[int, dict[tuple[int, ...], set[str]]] = defaultdict(lambda: defaultdict(set))
    source_records: Counter[str] = Counter()

    def add(M: int, weights: tuple[int, ...], source: str) -> None:
        if M < 10 or M > 10_000 or M % 6 != 4 or sum(weights) != M:
            return
        q = (M - 4) // 6
        if not (symmetric_parameters(weights) & exact[q]):
            return
        observed[q][canonical_graph(weights)].add(source)
        source_records[source] += 1

    csv_patterns = (
        "fixed_n4_fast_candidates_10000*.csv",
        "fixed_n4_common_parallel_10000*.csv",
        "fixed_n4_graph_seeds_r4_family.csv",
        "fixed_n4_symmetric_scan_10000_h12_j12.csv",
    )
    csv_paths = sorted(
        {path for pattern in csv_patterns for path in _ws.data_glob(RESULTS, pattern)}
    )
    for path in csv_paths:
        with _ws.open_input(path, encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                try:
                    M = int(row["M"])
                except (KeyError, ValueError):
                    continue
                if all(key in row for key in ("w01", "w02", "w03", "w12", "w13", "w23")):
                    weights = tuple(
                        int(row[key]) for key in ("w01", "w02", "w03", "w12", "w13", "w23")
                    )
                    add(M, weights, path.name + ":weights")
                if "a" in row and all(key in row for key in ("b", "e", "c")):
                    weights = weights_from_demands(
                        tuple(int(row[key]) for key in ("a", "b", "e", "c"))
                    )
                    add(M, weights, path.name + ":demands")
                description = row.get("construction", "")
                weights = description_weights(description)
                if weights is not None:
                    add(M, weights, path.name + ":" + description.split(":", 1)[0])

    json_paths = sorted(
        list(_ws.data_glob(RESULTS, "fixed_n4_graph_local*.jsonl"))
        + list(_ws.data_glob(RESULTS, "fixed_n4_graph_multistart*.jsonl"))
        + list(_ws.data_glob(RESULTS, "fixed_n4_symmetric_polished*.jsonl"))
        + [RESULTS / "fixed_n4_r4_symmetric_family.jsonl"]
    )
    for path in json_paths:
        if not _ws.data_exists(path):
            continue
        with _ws.open_input(path, encoding="utf-8") as stream:
            for line in stream:
                if not line.strip():
                    continue
                row = json.loads(line)
                M = int(row["M"])
                for key in ("final_weights", "start_weights"):
                    if key in row:
                        add(M, tuple(map(int, row[key])), path.name + ":" + key)
                if "demands" in row:
                    add(
                        M,
                        weights_from_demands(tuple(map(int, row["demands"]))),
                        path.name + ":demands",
                    )
                if isinstance(row.get("polished"), dict) and "demands" in row["polished"]:
                    add(
                        M,
                        weights_from_demands(tuple(map(int, row["polished"]["demands"]))),
                        path.name + ":polished",
                    )
                if isinstance(row.get("source"), str):
                    weights = description_weights(row["source"])
                    if weights is not None:
                        add(M, weights, path.name + ":source_common")
    return observed, source_records


def audit_multistart_exact_membership(
    exact: dict[int, set[tuple[int, int, int, int]]],
) -> dict[str, object]:
    exact_rows = 0
    other_rows = 0
    h_distribution: Counter[int] = Counter()
    for path in sorted(_ws.data_glob(RESULTS, "fixed_n4_graph_multistart_r[0-7].jsonl")):
        with _ws.open_input(path, encoding="utf-8") as stream:
            for line in stream:
                if not line.strip():
                    continue
                row = json.loads(line)
                q = (int(row["M"]) - 4) // 6
                matches = symmetric_parameters(tuple(map(int, row["final_weights"]))) & exact[q]
                if not matches:
                    other_rows += 1
                    continue
                exact_rows += 1
                # Every returned exact graph has a unique canonical h here.
                h_values = {b - (q + 1) for _, b, _, _ in matches}
                assert len(h_values) == 1
                h_distribution[next(iter(h_values))] += 1
    return {
        "rows_exactly_in_multiplicity_family": exact_rows,
        "rows_outside_exact_family": other_rows,
        "h_distribution": dict(sorted(h_distribution.items())),
        "interpretation": "h=0 is the formerly canonical description; h>=1 are the 712 nonisomorphic exact equals",
    }


def main() -> None:
    exact: dict[int, set[tuple[int, int, int, int]]] = {}
    rows = []
    mechanism_totals: Counter[str] = Counter()
    for q in range(1, 1667):
        found, mechanisms = exact_root_a_parameters(q)
        predicted = set(predicted_parameters(q))
        assert found == predicted
        assert all(exact_realized_floor_score(item) == 6 * q + 4 for item in found)
        exact[q] = found
        mechanism_totals.update(mechanisms)
        data = target_data(q)
        rows.append(
            {
                **data,
                "multiplicity": len(found),
                "parameters": [list(item) for item in sorted(found)],
            }
        )

    observed, source_records = scan_existing(exact)
    multistart_membership = audit_multistart_exact_membership(exact)
    assert multistart_membership["rows_exactly_in_multiplicity_family"] == 1531
    assert (
        sum(count for h, count in multistart_membership["h_distribution"].items() if int(h) >= 1)
        == 712
    )
    complete_observed = 0
    observed_distribution: Counter[int] = Counter()
    missing_total = 0
    for row in rows:
        q = int(row["q"])
        graphs = observed.get(q, {})
        observed_distribution[len(graphs)] += 1
        theoretical_graphs = {canonical_graph(weights_from_demands(item)) for item in exact[q]}
        assert len(theoretical_graphs) == len(exact[q])
        missing = theoretical_graphs - set(graphs)
        if not missing:
            complete_observed += 1
        missing_total += len(missing)
        row["essential_floor_graph_multiplicity"] = len(theoretical_graphs)
        row["observed_distinct_floor_graphs"] = len(graphs)
        row["all_theoretical_graphs_seen"] = not missing
        row["observed_source_labels"] = sorted(
            {label for labels in graphs.values() for label in labels}
        )

    branch_distribution = {
        str(branch): dict(
            sorted(
                Counter(
                    int(row["multiplicity"]) for row in rows if int(row["branch"]) == branch
                ).items()
            )
        )
        for branch in (1, 2)
    }
    payload = {
        "metadata": {
            "q_range": [1, 1666],
            "M_family": "M=6q+4",
            "scope": "exact symmetric root-A active-face census plus existing-artifact floor-graph census; not all-graph uniqueness",
        },
        "formula": {
            "branch_1": "q<n(n+1): unique (a,b,e,c)=(r+n,r,r-1,r-n), r=q+1",
            "branch_2": ("q>=n(n+1): (a,c)=(r+n+1,r-n-1), " "(b,e)=(r+j-1,r-j), 1<=j<=J"),
            "branch_2_h_form": (
                "k=n+1, (a,c)=(q+k+1,q-k+1), (b,e)=(q+1+h,q-h), " "0<=h and h(h+1)<=k^2-q-1; j=h+1"
            ),
            "branch_2_H": "H=(n+1)^2-r=n^2+2n-q",
            "branch_2_multiplicity": "J=floor((1+sqrt(1+4H))/2), equivalently max j with j(j-1)<=H",
        },
        "summary": {
            "q_count": len(rows),
            "branch_counts": dict(Counter(int(row["branch"]) for row in rows)),
            "multiplicity_distribution_all": dict(
                sorted(Counter(int(row["multiplicity"]) for row in rows).items())
            ),
            "multiplicity_distribution_by_branch": branch_distribution,
            "maximum_multiplicity": max(int(row["multiplicity"]) for row in rows),
            "maximum_multiplicity_q": [
                int(row["q"]) for row in rows if int(row["multiplicity"]) == 6
            ],
            "root_face_mechanism_totals": dict(mechanism_totals),
            "q_with_all_theoretical_graphs_seen_in_existing_artifacts": complete_observed,
            "total_theoretical_graphs_missing_from_existing_artifacts": missing_total,
            "observed_graph_count_distribution": dict(sorted(observed_distribution.items())),
        },
        "source_record_counts_before_graph_dedup": dict(source_records),
        "multistart_exact_membership": multistart_membership,
        "rows": rows,
    }
    _ws.output_path(HERE / "fixed_n4_r4_multiplicity_audit.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = [
        "# 固定 n=4、M=6q+4 对称族的多重实现审计",
        "",
        "范围为 `1<=q<=1666`。这是对称约化中 `A=sqrt(a)` 活跃面的精确枚举，",
        "并与现有 common/tight4/局部图文件做本质 floor 图去重；不主张全部六边图唯一性。",
        "",
        "第一分支 `q<n(n+1)`（`n=floor(sqrt(q)),r=q+1`）只有一个参数型：",
        "`(a,b,e,c)=(r+n,r,r-1,r-n)`，所以本质向量和 floor 图重数都是 1。",
        "此时 `A=sqrt(a),C=b/A,D=cA/b`，未活跃的 e 边余量小于1，floor 图仍恰为需求图。",
        "",
        "第二分支 `q>=n(n+1)` 的全部等成本参数恰为",
        "`(a,c)=(r+n+1,r-n-1)`、`(b,e)=(r+j-1,r-j)`。令",
        "`H=(n+1)^2-r=n^2+2n-q`，可行条件化为 `j(j-1)<=H`，故",
        "",
        "`multiplicity = J = floor((1+sqrt(1+4H))/2)`。",
        "等价地，取 `k=n+1,h=j-1`，就是 `(a,c)=(q+k+1,q-k+1)`、",
        "`(b,e)=(q+1+h,q-h)` 与 `h(h+1)<=k^2-q-1`。",
        "",
        "每个 j 的最优向量为 `(sqrt(a),sqrt(a),b/sqrt(a),e/sqrt(a))`；不同 j",
        "给出不同向量和不同规范化 floor 图。非活跃 c 边的乘积余量为",
        "`(H+j-j^2)/a`，位于 `[0,1)`，所以没有把目标分数抬高。common、tight4、",
        "symmetric、local graph 等多种存储描述若落到同一规范图，只计一次。",
        "",
        f"总重数分布：`{payload['summary']['multiplicity_distribution_all']}`；",
        f"最大重数为 `{payload['summary']['maximum_multiplicity']}`。第一分支分布为",
        f"`{branch_distribution['1']}`，第二分支为 `{branch_distribution['2']}`。",
        "",
        f"现有文件在 `{complete_observed}/1666` 个 q 上已经看齐全部理论图；",
        f"尚有 `{missing_total}` 个理论图未被现有构造文件显式存储。JSON逐 q 列出",
        "全部参数、理论本质重数、已观察图数和来源标签。",
        "",
        "八个旧 multistart shard 的1666个返回图中，1531个可用整数图本身精确归入",
        "上述参数族：h=0 有819个，h>=1 合计712个，恰解释旧审计所谓的712个",
        "“非同构但数值同成本”图；其余135个并非精确等成本族成员。",
    ]
    _ws.output_path(HERE / "FIXED_N4_R4_MULTIPLICITY_AUDIT.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
