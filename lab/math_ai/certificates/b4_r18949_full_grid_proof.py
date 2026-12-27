#!/usr/bin/env python3
"""Complete fixed-two-integer-grid proof for B4(r=18949).

This closes every left extracted-core size K.  Large left parts are removed by
a strict split-off-5 improvement.  For the resulting alphabet 1..13, the score
difference is an exact linear-weight expression minus a residue quadratic,
which gives finite upper certificates for all 22 right partitions.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import itertools
import json

from math_ai.certificates.mixed_hole_full_integer_proof import floor_over_sqrt10, partitions_desc
from math_ai.certificates._mixed_exact import pairwise_floor_sum

R = 18_949
TOP = (5 * R * R + 19 * R + 24) // 2


def right_within(parts: tuple[int, ...]) -> int:
    return pairwise_floor_sum(parts, 2)


def residue_penalty(parts: tuple[int, ...]) -> int:
    return sum(
        (parts[i] * parts[j]) % 5 for i in range(len(parts)) for j in range(i + 1, len(parts))
    )


def effective_weight(part: int, right: tuple[int, ...], G: int) -> int:
    cross = sum(floor_over_sqrt10(part * q) for q in right)
    return 5 * part - part * part + 10 * cross - 2 * G * part


def integer_quadratic_max(linear: int) -> tuple[int, int]:
    """max over n>=0 of linear*n-n*(n-1), returning value,n."""
    candidates = range(max(0, (linear - 3) // 2), max(4, (linear + 5) // 2 + 1))
    values = [(linear * n - n * (n - 1), n) for n in candidates if n >= 0]
    return max(values)


def common_denominator_filler(r: int) -> dict[str, int]:
    """Return the exact score/cost numerators for the known d=80 filler."""
    if r < 2:
        raise ValueError("the filler construction requires r >= 2")
    core_count = r - 2
    top = (5 * r * r + 19 * r + 24) // 2
    score = (
        5 * core_count * (core_count - 1) // 2
        + 20 * core_count
        + 2 * core_count
        + 3 * 5 * 4 // 2
        + 2 * 5
    )
    return {
        "r": r,
        "top_score": top,
        "score": score,
        "denominator": 80,
        "numerator_sum": 20 * core_count + 5 * 16 + 10,
    }


def main() -> None:
    filler = common_denominator_filler(R)
    filler_n = R - 2
    filler_score = filler["score"]
    filler_numerator = filler["numerator_sum"]
    assert filler_score == TOP - 1 == filler["top_score"] - 1
    assert filler_numerator == 20 * R + 50 == 379_030
    # B4 cost in the same sqrt(80) denominator is
    # (20r+16sqrt(10))/sqrt(80).  The filler is cheaper because
    # 50<16sqrt(10), certified by 2500<2560.
    assert 50 * 50 < 16 * 16 * 10

    right_rows: list[dict[str, object]] = []
    g12_rows: list[dict[str, object]] = []
    lower_g_rows: list[dict[str, object]] = []
    standard_target_candidates: list[dict[str, object]] = []

    for right in partitions_desc(8):
        B = right_within(right)
        G = sum(floor_over_sqrt10(5 * q) for q in right)
        weights = {p: effective_weight(p, right, G) for p in range(1, 14)}
        nonzero_residue_weights = [value for p, value in weights.items() if p % 5]
        Lmax = max(nonzero_residue_weights)
        residue_bonus, best_n = integer_quadratic_max(Lmax)
        e10 = weights[10]

        # Exact identity, multiplied by ten:
        # 10*(score-TOP) = 10*r*(G-12) + sum_{p!=5} c_p L_p
        #                    -2*R5 + 10*(B-12),
        # where R5=sum_{i<j}(p_i p_j mod 5).  If n parts have nonzero
        # residue, R5>=C(n,2).
        if G < 12:
            positive_tens = max(0, e10) * (R // 2)
            upper10 = 10 * R * (G - 12) + positive_tens + residue_bonus + 10 * (B - 12)
            row = {
                "right_partition": list(right),
                "B": B,
                "G": G,
                "max_nonzero_residue_weight": Lmax,
                "best_residue_count_for_upper_bound": best_n,
                "weight_10": e10,
                "global_score_difference_times_10_upper_bound": upper10,
                "global_score_difference_upper_bound": upper10 / 10,
            }
            assert upper10 < -10
            lower_g_rows.append(row)
            right_rows.append(row)
            continue

        # Here G=12 and there is no r-scale loss.  The same quadratic bound
        # is already global over all counts of residue-nonzero parts.  The
        # part 10 has negative weight in every G=12 row, so omitting it is an
        # upper bound.
        assert e10 < 0
        upper10 = residue_bonus + 10 * (B - 12)
        row = {
            "right_partition": list(right),
            "B": B,
            "G": G,
            "weights_1_to_13": [weights[p] for p in range(1, 14)],
            "max_nonzero_residue_weight": Lmax,
            "best_residue_count_for_upper_bound": best_n,
            "weight_10": e10,
            "global_score_difference_times_10_upper_bound": upper10,
        }
        g12_rows.append(row)
        right_rows.append(row)

        if right == (2, 2, 2, 2):
            assert B == G == 12
            assert all(weights[p] < 0 for p in range(1, 14) if p != 5)
            # Any solution of E>=-10 has c10=0 and at most three
            # nonzero-residue parts, since R5>=C(n,2).  Enumerate this tiny
            # domain exactly, including the mass modulo 5 condition.
            residue_parts = tuple(p for p in range(1, 14) if p % 5)
            for n in range(4):
                for selected in itertools.combinations_with_replacement(residue_parts, n):
                    if sum(selected) % 5:
                        continue
                    E = sum(weights[p] for p in selected) - 2 * residue_penalty(selected)
                    if E >= -10:
                        standard_target_candidates.append(
                            {
                                "parts": list(selected),
                                "E_times_10": E,
                            }
                        )

    assert len(right_rows) == 22
    assert len(g12_rows) == 6
    assert len(lower_g_rows) == 16
    assert (
        min(int(row["global_score_difference_times_10_upper_bound"]) for row in lower_g_rows)
        < -400_000
    )

    # All nonstandard G=12 right partitions have upper E<=-20.  The standard
    # right partition has E<=0, with equality only for no nonstandard left
    # part.  Its complete E>=-10 enumeration contains only E=0, never E=-10.
    standard_right = next(row for row in g12_rows if row["right_partition"] == [2, 2, 2, 2])
    nonstandard_g12 = [row for row in g12_rows if row is not standard_right]
    assert (
        max(int(row["global_score_difference_times_10_upper_bound"]) for row in nonstandard_g12)
        <= -20
    )
    assert standard_target_candidates == [{"parts": [], "E_times_10": 0}]

    payload = {
        "metadata": {
            "r": R,
            "fixed_cost": "18949*sqrt(5)+4*sqrt(2)",
            "model": "all positive integer partitions P of 5r over sqrt(5), and Q of 8 over sqrt(2)",
            "scope_warning": "complete fixed two-integer-grid theorem; does not cover extra radicals or arbitrary real coordinates",
        },
        "top_score": TOP,
        "exact_difference_identity": {
            "formula": "10*(score-TOP)=10*r*(G(Q)-12)+sum_{p!=5} c_p*L_p(Q)-2*R5+10*(B(Q)-12)",
            "definitions": {
                "B": "sum_{i<j} floor(q_i*q_j/2)",
                "G": "sum_j floor(5*q_j/sqrt(10))",
                "L_p": "5p-p^2+10*sum_j floor(p*q_j/sqrt(10))-2G*p",
                "R5": "sum over pairs of nonzero-residue left parts of (p_i*p_j mod 5)",
            },
            "quadratic_bound": "if n left parts are nonzero modulo 5 then R5>=C(n,2)",
        },
        "large_part_reduction": {
            "operation": "replace p>=14 by 5 and p-5",
            "left_external_change": 0,
            "internal_gain": "p-5",
            "cross_loss_upper_bound": "len(Q)<=8",
            "strict_gain": "at least p-13>=1",
            "hole_closure_detail": "an S-1 construction would split to the unique bounded maximizer S. Hence Q=(2,2,2,2) and every original large part is a multiple of 5; its first split has gain at least p-9>=6 for p>=15, contradicting total gain 1",
        },
        "lower_cost_common_filler": {
            "denominator": 80,
            "parts_compressed": {"20": filler_n, "16": 5, "10": 1},
            "cost": "379030/sqrt(80)",
            "score_formula": "5*C(r-2,2)+20*(r-2)+2*(r-2)+3*C(5,2)+2*5",
            "score": filler_score,
            "fills": "S-1 exactly",
            "B4_cost_same_denominator": "(20r+16*sqrt(10))/sqrt(80)",
            "strict_cost_certificate": "20r+50 < 20r+16*sqrt(10), since 50^2=2500<2560=(16*sqrt(10))^2",
            "interpretation": "the fixed B4 two-grid spectrum has an internal S-1 hole, but the unrestricted candidate envelope fills it with this cheaper common-denominator construction",
        },
        "right_partition_certificates": right_rows,
        "standard_right_E_ge_minus10_enumeration": standard_target_candidates,
        "conclusion": {
            "unique_maximum": True,
            "maximum_score": TOP,
            "top_minus_one_reachable": False,
            "top_minus_two_reachable": True,
            "top_minus_two_witnesses": [
                {"left": f"5^{R}", "right": [4, 2, 2]},
                {"left": f"8,2,5^{R-2}", "right": [2, 2, 2, 2]},
                {"left": f"4^5,5^{R-4}", "right": [4, 4]},
            ],
        },
    }

    _ws.output_path("verify/b4_r18949_full_grid_proof.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    lines = [
        "# B4(r=18949) 固定双整数网格全 K 封口",
        "",
        "在全部 `P⊢5r`（坐标 `p/sqrt(5)`）与全部 `Q⊢8`（坐标 `q/sqrt(2)`）中，"
        "标准型 `(sqrt(5))^r ∪ (sqrt(2))^4` 唯一达到",
        "",
        f"`S=(5r^2+19r+24)/2={TOP:,}`。",
        "",
        "精确差分恒等式把任意左分拆压成各块线性权重与模5余数二次罚项。"
        "22个右分拆中，16个 `G<12` 的全局上界至少低约18,949分；"
        "6个 `G=12` 中，5个非标准右型的统一上界至多 `S-2`。"
        "标准右型下所有非5权重严格负；对可能达到 `S-1` 的剩余域，"
        "由 `R5>=C(n,2)` 压到至多3个非零余数块，精确枚举只剩空集 `E=0`，无 `E=-10`。",
        "",
        "对任意 `p>=14`，拆成 `5+(p-5)` 至少增1分，因此若原构造为 `S-1`，"
        "反复拆分必须落到唯一标准顶型。此时右型必为 `(2,2,2,2)`，原大块必为5的倍数；"
        "但第一个 `p>=15` 拆分至少增6分，不可能总共只增1分。故大块也全部排除。",
        "",
        "结论：在完整固定双整数网格中，顶分唯一、`S-1` 不可达、`S-2` 可达（至少三型）。",
        "",
        "但全候选包络中，公共分母80构造 `20^(r-2),16^5,10` 精确得到 `S-1`："
        "其得分为 `5*C(r-2,2)+22(r-2)+3*C(5,2)+10=S-1`，成本为"
        " `(20r+50)/sqrt(80)`。B4 成本写成同分母是 `(20r+16sqrt(10))/sqrt(80)`；"
        "由 `50^2=2500<2560=(16sqrt(10))^2`，该 common 构造严格更便宜。"
        "所以 B4 是“固定自身成本谱缺一、但全前沿被 common 精确补位”的对照。",
        "",
    ]
    _ws.output_path("verify/B4_R18949_FULL_GRID_PROOF.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["conclusion"], ensure_ascii=False))


if __name__ == "__main__":
    main()
