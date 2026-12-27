#!/usr/bin/env python3
"""Exact tail-signature identities explaining the observed sixfold points."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from dataclasses import dataclass
from pathlib import Path

from math_ai.certificates.exact import pairwise_floor_score


@dataclass(frozen=True)
class TailType:
    core_shift: int
    tail: tuple[int, ...]


@dataclass(frozen=True)
class Family:
    name: str
    denominator: int
    base_tail_sum: int
    base_tail_score: int
    types: tuple[TailType, ...]
    visible_core_counts: tuple[int, ...]


FAMILIES = (
    Family(
        "d5_total_5n_plus_4",
        5,
        4,
        0,
        (
            TailType(0, (4,)),
            TailType(0, (3, 1)),
            TailType(0, (2, 2)),
            TailType(0, (2, 1, 1)),
            TailType(0, (1, 1, 1, 1)),
            TailType(1, (4, 3, 2)),
        ),
        (9, 26, 51),
    ),
    Family(
        "d5_total_5n_plus_1",
        5,
        1,
        0,
        (
            TailType(0, (1,)),
            TailType(1, (4, 2)),
            TailType(1, (3, 3)),
            TailType(1, (3, 2, 1)),
            TailType(2, (4, 4, 3)),
            TailType(3, (4, 4, 4, 4)),
        ),
        (14, 31, 39, 56, 57),
    ),
    Family(
        "d6_total_6n_plus_5",
        6,
        5,
        1,
        (
            TailType(0, (3, 2)),
            TailType(1, (4, 4, 3)),
            TailType(1, (4, 3, 2, 2)),
            TailType(1, (3, 3, 3, 2)),
            TailType(2, (4, 4, 3, 3, 3)),
            TailType(2, (4, 3, 3, 3, 2, 2)),
        ),
        (13,),
    ),
    Family(
        "d6_total_6n_plus_7",
        6,
        7,
        2,
        (
            TailType(0, (4, 3)),
            TailType(0, (3, 2, 2)),
            TailType(1, (4, 3, 3, 3)),
            TailType(1, (4, 4, 3, 2)),
            TailType(1, (3, 3, 3, 2, 2)),
            TailType(2, (4, 4, 3, 3, 3, 2)),
        ),
        (49,),
    ),
)


def tail_score(tail: tuple[int, ...], d: int) -> int:
    return pairwise_floor_score(tail, d)


def general_tail_signature(
    d: int, p: int, core_shift: int, tail: tuple[int, ...]
) -> dict[str, int]:
    """Return the score-polynomial signature for ``p^(n-k) + tail``.

    The cost is indexed by a base core count n and residue r, so the tail sum
    must be r+k*p.  If A=floor(p^2/d), B=sum floor(p*t/d), C=phi_d(tail), then

        score = A*C(n,2) + n*U + V,
        U = B-A*k,
        V = C-k*B+A*k*(k+1)/2.

    Thus equal (r,U,V) is the exact n-independent equivalence-class key.
    """
    k = core_shift
    A = (p * p) // d
    B = sum((p * t) // d for t in tail)
    C = tail_score(tail, d)
    return {
        "residue": sum(tail) - k * p,
        "A": A,
        "B": B,
        "C": C,
        "U": B - A * k,
        "V": C - k * B + A * k * (k + 1) // 2,
    }


def construction_score(d: int, core_count: int, tail: tuple[int, ...]) -> int:
    return d * core_count * (core_count - 1) // 2 + core_count * sum(tail) + tail_score(tail, d)


def family_score(family: Family, n: int) -> int:
    d = family.denominator
    return d * n * (n - 1) // 2 + n * family.base_tail_sum + family.base_tail_score


def audit_family(family: Family, master: dict[int, dict[str, object]]) -> dict[str, object]:
    d = family.denominator
    type_rules = []
    signature_keys = set()
    for item in family.types:
        k = item.core_shift
        expected_tail_sum = family.base_tail_sum + k * d
        expected_tail_score = (
            family.base_tail_score + k * family.base_tail_sum + d * k * (k - 1) // 2
        )
        actual_tail_score = tail_score(item.tail, d)
        if sum(item.tail) != expected_tail_sum or actual_tail_score != expected_tail_score:
            raise ValueError(f"bad tail signature {family.name}: {item}")
        signature = general_tail_signature(d, d, k, item.tail)
        signature_keys.add((signature["residue"], signature["U"], signature["V"]))
        type_rules.append(
            {
                "core_shift": k,
                "tail": list(item.tail),
                "tail_sum": sum(item.tail),
                "tail_score": actual_tail_score,
                "signature_condition_exact": True,
                "general_tail_signature": signature,
            }
        )
    if len(signature_keys) != 1:
        raise ValueError(f"types do not form one uniform signature class: {family.name}")

    visible = []
    for n in family.visible_core_counts:
        M = family_score(family, n)
        scores = [construction_score(d, n - item.core_shift, item.tail) for item in family.types]
        if scores != [M] * len(family.types):
            raise ValueError(f"score mismatch {family.name}, n={n}")
        record = master[M]
        if record["multiplicity_lower_bound"] < len(family.types):
            raise ValueError(f"master multiplicity too small M={M}")
        visible.append(
            {
                "core_count_n": n,
                "score": M,
                "cost_numerator": d * n + family.base_tail_sum,
                "cost_expression": f"{d*n+family.base_tail_sum}/sqrt({d})",
                "six_types_exact_score": True,
                "master_multiplicity_lower_bound": record["multiplicity_lower_bound"],
                "master_fixed_graph_kkt_exact": record["fixed_graph_kkt_exact"],
            }
        )
    return {
        "name": family.name,
        "denominator": d,
        "base_tail_sum": family.base_tail_sum,
        "base_tail_score": family.base_tail_score,
        "score_formula": f"{d}*C(n,2)+{family.base_tail_sum}*n+{family.base_tail_score}",
        "cost_formula": f"({d}*n+{family.base_tail_sum})/sqrt({d})",
        "type_count": len(family.types),
        "tail_types": type_rules,
        "uniform_signature_key": list(next(iter(signature_keys))),
        "visible_final_v2_points": visible,
        "scope": "exact score-and-cost identity for every n with nonnegative shifted core counts; frontier visibility and global optimality are separate",
    }


def main() -> None:
    here = Path("research/verify")
    master_data = json.loads(
        _ws.read_text(here / "frontier10000_master_results.json", encoding="utf-8")
    )
    master = {r["score"]: r for r in master_data["records"]}
    records = [audit_family(family, master) for family in FAMILIES]
    payload = {
        "metadata": {
            "identity": (
                "For d^n plus tail T, score=d*C(n,2)+n*sum(T)+phi_d(T). "
                "Replacing n by n-k preserves cost and score iff sum(T')=sum(T)+kd and "
                "phi_d(T')=phi_d(T)+k*sum(T)+d*k*(k-1)/2."
            ),
            "warning": "identity proves multiplicity when the cost is frontier-optimal; it does not prove that visibility",
            "general_signature": (
                "For core numerator p, A=floor(p^2/d), B(T)=sum floor(p*t/d), C(T)=phi_d(T). "
                "Write sum(T)=r+k*p. Then p^(n-k)+T has score A*C(n,2)+n*U+V, "
                "where U=B-A*k and V=C-k*B+A*k*(k+1)/2. "
                "Equal (r,U,V) is necessary and sufficient for equality for every n; "
                "at one fixed n it suffices and is necessary that n*U+V agree."
            ),
        },
        "summary": {
            "family_count": len(records),
            "visible_sixfold_point_count": sum(len(r["visible_final_v2_points"]) for r in records),
            "visible_scores": [v["score"] for r in records for v in r["visible_final_v2_points"]],
        },
        "families": records,
    }
    _ws.output_path(here / "tail_multiplicity_identities.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# 尾部签名恒等式与 10 个六重平台",
        "",
        "对 `d^n` 核心和尾部 `T`，记 `s=sum(T)`、`phi_d(T)=sum floor(t_i t_j/d)`，则",
        "",
        "`score = d*C(n,2) + n*s + phi_d(T)`。",
        "",
        "若把核心数降为 `n-k`，同成本尾部必须满足 `sum(T')=s+kd`；同分的充要等式是",
        "",
        "`phi_d(T') = phi_d(T) + k*s + d*k*(k-1)/2`。",
        "",
        "更一般地，核心分子可为任意 `p`。令 `A=floor(p^2/d)`、`B(T)=sum floor(pt/d)`、`C(T)=phi_d(T)`，并写 `sum(T)=r+kp`。定义",
        "",
        "`U=B-Ak,   V=C-kB+A*k(k+1)/2`。",
        "",
        "则 `p^(n-k)+T` 的得分恰为 `A*C(n,2)+nU+V`。所以 `(r,U,V)` 相同当且仅当两型对所有合法 `n` 同成本同分；固定某个 `n` 时只需比较 `nU+V`。这给出可哈希、可直接枚举的等价类键。",
        "",
        "这把多重类型搜索化成与大核心数 `n` 无关的有限尾部签名表。当前四张六型签名表精确解释 final_v2 的全部 10 个六重平台：",
        "",
        "| family | score formula | cost | visible (n:M) |",
        "|---|---|---|---|",
    ]
    for record in records:
        visible = ", ".join(
            f"{v['core_count_n']}:{v['score']}" for v in record["visible_final_v2_points"]
        )
        lines.append(
            f"| {record['name']} | `{record['score_formula']}` | `{record['cost_formula']}` | {visible} |"
        )
    lines.extend(
        [
            "",
            "每个 family 的六种尾部、核心位移及精确 `phi_d` 值见 JSON。恒等式对所有合法 n 成立；只有当该成本确实位于前沿时，才转化成 g(M) 的六重下界。",
            "",
        ]
    )
    _ws.output_path(here / "TAIL_MULTIPLICITY_IDENTITIES.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
