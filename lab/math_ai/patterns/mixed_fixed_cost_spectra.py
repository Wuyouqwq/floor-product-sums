"""Certify the top fixed-cost spectra of A5, A6, X3 and X4.

For a base partition P0 of Q on the 1/sqrt(5) grid and s copies of 2 on
the 1/sqrt(2) grid, every same-cost grid repartition is P partitioning Q and

    (2^(s-k)) union R,  R partitions 2k and has no part 2.

The gain over the base is

    A(P)-A0 + s(F(P)-F0)
      + B2(R)-k(k-1)+W_P(R)-kF(P).

The finite certificate plus a uniform h-bound proves that for all four
families and every s>=3 the base is the unique maximizer, score S0-1 is
missing, and score S0-2 is attained.  The result is exact only in the stated
two-grid repartition model, not over arbitrary real coordinates.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from math_ai.patterns.a6_fixed_cost_spectrum import (
    cross_weight,
    f_value,
    partitions,
    partitions_without_two,
    within,
)


@dataclass(frozen=True, slots=True)
class Family:
    name: str
    base: tuple[int, ...]

    @property
    def q(self) -> int:
        return sum(self.base)


FAMILIES = (
    Family("A5", (5, 5, 5, 5, 5)),
    Family("A6", (5, 5, 5, 5, 5, 5)),
    Family("X3", (5, 5, 5, 2)),
    Family("X4", (5, 5, 5, 5, 2)),
)


def gain(
    left: tuple[int, ...],
    replacement: tuple[int, ...],
    k: int,
    s: int,
    a0: int,
    f0: int,
) -> int:
    a = within(left, 5)
    f = f_value(left)
    return (
        a
        - a0
        + s * (f - f0)
        + within(replacement, 2)
        - k * (k - 1)
        + sum(cross_weight(left, part) for part in replacement)
        - k * f
    )


def h_value(left: tuple[int, ...], f: int, part: int) -> int:
    return 4 * cross_weight(left, part) - (2 * f - 2) * part - part * part


def exact_small(
    family: Family,
    left_rows: list[tuple[tuple[int, ...], int, int]],
    s_max: int,
) -> list[dict[str, object]]:
    a0 = within(family.base, 5)
    f0 = f_value(family.base)
    replacements = {k: tuple(partitions_without_two(2 * k)) for k in range(s_max + 1)}
    result: list[dict[str, object]] = []
    for s in range(1, s_max + 1):
        gains: set[int] = set()
        best_nonbase = -(10**9)
        best_witness: dict[str, object] | None = None
        minus_one_witness: dict[str, object] | None = None
        for left, _, _ in left_rows:
            for k in range(s + 1):
                for replacement in replacements[k]:
                    value = gain(left, replacement, k, s, a0, f0)
                    gains.add(value)
                    if left != family.base or k:
                        if value > best_nonbase:
                            best_nonbase = value
                            best_witness = {
                                "left": list(left),
                                "k": k,
                                "replacement": list(replacement),
                            }
                    if value == -1 and minus_one_witness is None:
                        minus_one_witness = {
                            "left": list(left),
                            "k": k,
                            "replacement": list(replacement),
                        }
        result.append(
            {
                "s": s,
                "max_gain": max(gains),
                "best_nonbase_gain": best_nonbase,
                "minus_one_reachable": -1 in gains,
                "near_top_gains": sorted(value for value in gains if -20 <= value <= 0),
                "best_nonbase_witness": best_witness,
                "minus_one_witness": minus_one_witness,
            }
        )
    return result


def family_certificate(family: Family, small_s_max: int) -> dict[str, object]:
    left_rows = [(left, within(left, 5), f_value(left)) for left in partitions(family.q)]
    a0 = within(family.base, 5)
    f0 = f_value(family.base)
    same_f = [(left, a) for left, a, f in left_rows if f == f0]
    max_f = max(f for _, _, f in left_rows)
    max_a_all = max(a for _, a, _ in left_rows)
    top_same_f = sorted(((a, left) for left, a in same_f), reverse=True)
    small = exact_small(family, left_rows, small_s_max)

    # These are exactly the finite inputs used by the uniform proof.
    assert max_f == f0
    assert top_same_f[0] == (a0, family.base)
    assert top_same_f[1][0] == a0 - 2
    assert max_a_all - a0 <= 1
    assert all(row["max_gain"] == 0 for row in small)
    assert all(
        row["best_nonbase_gain"] == -2 and not row["minus_one_reachable"]
        for row in small
        if int(row["s"]) >= 3
    )

    # For F=F0, floor subadditivity gives h(r)<=1 for r=1,3 and
    # h(r)<=-r for r>=4; parity then gives C<=0.  The base itself has a
    # stronger h bound, ensuring every nonempty replacement loses >=2.
    baseline_small_h = {str(r): h_value(family.base, f0, r) for r in (1, 3, 4, 5, 6, 7)}
    assert max(baseline_small_h.values()) <= -7

    score_linear = f0 - 1
    second_left = list(top_same_f[1][1])
    return {
        "family": family.name,
        "left_total_Q": family.q,
        "base_left": list(family.base),
        "base_score_formula": f"s^2+{score_linear}s+{a0}",
        "base_cost_formula": f"{family.q}/sqrt(5)+s*sqrt(2)",
        "left_partition_count": len(left_rows),
        "A0": a0,
        "F0": f0,
        "max_F_all": max_f,
        "same_F_partition_count": len(same_f),
        "same_F_unique_A0": sum(a == a0 for _, a in same_f) == 1,
        "same_F_second_A": top_same_f[1][0],
        "same_F_second_witness": second_left,
        "max_A_all": max_a_all,
        "max_A_minus_A0": max_a_all - a0,
        "baseline_h_small": baseline_small_h,
        "small_s_exact": small,
        "theorem_inside_grid": {
            "range": "all integers s>=3",
            "unique_maximum": True,
            "minus_one_reachable": False,
            "second_score_gain": -2,
            "second_score_witness": {
                "left": second_left,
                "right": "2^s",
            },
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--small-s-max", type=int, default=7)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/mixed_fixed_cost_spectra.json"),
    )
    args = parser.parse_args()
    if args.small_s_max < 7:
        raise ValueError("small-s-max must cover 1..7")

    families = [family_certificate(family, args.small_s_max) for family in FAMILIES]
    output = {
        "model": ("P partitions Q on 1/sqrt(5), right side partitions 2s on 1/sqrt(2)"),
        "gain_formula": (
            "G=A(P)-A0+s(F(P)-F0)+B2(R)-k(k-1)+W_P(R)-kF(P), "
            "Qright=2^(s-k) union R, 2 not in R, sum(R)=2k"
        ),
        "families": families,
        "uniform_proof": {
            "F_equal_F0": (
                "For h_F(r)=4W_P(r)-(2F-2)r-r^2, floor subadditivity and "
                "Q in {17,22,25,30} give h_F0(1),h_F0(3)<=1 and "
                "h_F0(r)<=-r for r>=4. The number of odd replacement parts "
                "is even, hence C=(sum h-o(o-1))/4<=0. Finite partition data "
                "make the base the unique A0 point and the next A is A0-2."
            ),
            "base_replacement": (
                "For each base, h(r)<=-7 on r=1,3,4,5,6,7; for r>=8 the "
                "generic bound is <=-r. Thus every nonempty R has C<=-2."
            ),
            "F_below_F0": (
                "Put delta=F0-F and t=s-k. Since C_F=C_F0+delta*k and "
                "C_F0<=(3-k)/2, G<=B-delta*t+(3-k)/2 with B=max(A-A0)<=1. "
                "If t>=3, G<=1-t<=-2. If t<=2, G<=5/2-s/2, hence integer "
                "G<=-2 for s>=8. Exact enumeration covers s=3..7."
            ),
        },
        "joint_conclusion": (
            "A5, A6, X3 and X4 all have a systematic top hole of exactly one "
            "score unit for every s>=3 in their complete fixed-cost two-grid slices."
        ),
        "warning": (
            "This is a theorem only in the fixed two-grid repartition model. It does "
            "not exclude a same-cost construction using finer grids, another radical, "
            "or arbitrary real coordinates."
        ),
    }
    _ws.output_path(args.out).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                row["family"]: {
                    "partition_count": row["left_partition_count"],
                    "score_formula": row["base_score_formula"],
                    "theorem": row["theorem_inside_grid"],
                }
                for row in families
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
