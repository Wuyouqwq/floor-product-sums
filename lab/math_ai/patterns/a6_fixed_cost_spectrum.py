"""Certify the fixed-cost score gap below the A6 mixed construction.

The A6 point has six coordinates sqrt(5) and ``s`` coordinates sqrt(2):

    S0(s) = s^2 + 17s + 75,
    T(s)  = 6 sqrt(5) + s sqrt(2).

Inside the exact two-grid repartition model, every construction at this cost
is represented by a partition P of 30 on the 1/sqrt(5) grid and a partition Q
of 2s on the 1/sqrt(2) grid.  Write Q = 2^(s-k) union R, where R has no part
2 and sum(R)=2k.  Then the exact score gain over S0 is

    G = B5(P)-75 + s(F(P)-18)
        + B2(R)-k(k-1) + W_P(R)-kF(P),

where F(P)=sum_a floor(2a/sqrt(10)) and
W_P(R)=sum_{a in P,r in R} floor(ar/sqrt(10)).

The script emits a finite certificate for the two cases F<18 and F=18 and
exhausts the remaining small values s<=12.  The conclusion is exact only
inside this two-grid fixed-cost model; it is not a global theorem about every
possible real-coordinate construction of the same total cost.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from collections import Counter
from decimal import Decimal, getcontext
from functools import cache
from pathlib import Path
from typing import Iterator

getcontext().prec = 100
BASE_LEFT = (5, 5, 5, 5, 5, 5)
SECOND_LEFT = (8, 5, 5, 5, 5, 2)


def partitions(
    total: int, maximum: int | None = None, prefix: tuple[int, ...] = ()
) -> Iterator[tuple[int, ...]]:
    if total == 0:
        yield prefix
        return
    if maximum is None or maximum > total:
        maximum = total
    for first in range(maximum, 0, -1):
        yield from partitions(total - first, first, prefix + (first,))


def partitions_without_two(
    total: int, maximum: int | None = None, prefix: tuple[int, ...] = ()
) -> Iterator[tuple[int, ...]]:
    if total == 0:
        yield prefix
        return
    if maximum is None or maximum > total:
        maximum = total
    for first in range(maximum, 0, -1):
        if first == 2:
            continue
        yield from partitions_without_two(total - first, first, prefix + (first,))


@cache
def floor_over_sqrt10(numerator: int) -> int:
    value = math.isqrt(numerator * numerator // 10)
    while 10 * (value + 1) * (value + 1) <= numerator * numerator:
        value += 1
    while 10 * value * value > numerator * numerator:
        value -= 1
    return value


@cache
def within(parts: tuple[int, ...], denominator: int) -> int:
    return sum(
        left * right // denominator
        for index, left in enumerate(parts)
        for right in parts[index + 1 :]
    )


@cache
def cross_weight(left: tuple[int, ...], right_part: int) -> int:
    return sum(floor_over_sqrt10(left_part * right_part) for left_part in left)


def f_value(left: tuple[int, ...]) -> int:
    return cross_weight(left, 2)


def exact_gain(
    left: tuple[int, ...], b5: int, f: int, replacement: tuple[int, ...], k: int, s: int
) -> int:
    b2 = within(replacement, 2)
    w = sum(cross_weight(left, part) for part in replacement)
    return b5 - 75 + s * (f - 18) + b2 - k * (k - 1) + w - k * f


def u18(left: tuple[int, ...], part: int) -> int:
    return 4 * cross_weight(left, part) - 34 * part - part * part


def small_s_scan(
    left_rows: list[tuple[tuple[int, ...], int, int]], s_max: int = 12
) -> list[dict[str, object]]:
    replacements = {k: list(partitions_without_two(2 * k)) for k in range(s_max + 1)}
    rows: list[dict[str, object]] = []
    for s in range(1, s_max + 1):
        gains: set[int] = set()
        witness_minus_one: dict[str, object] | None = None
        best_nonbaseline = -(10**9)
        best_nonbaseline_witness: dict[str, object] | None = None
        for left, b5, f in left_rows:
            for k in range(s + 1):
                for replacement in replacements[k]:
                    gain = exact_gain(left, b5, f, replacement, k, s)
                    gains.add(gain)
                    is_baseline = left == BASE_LEFT and k == 0
                    if not is_baseline and gain > best_nonbaseline:
                        best_nonbaseline = gain
                        best_nonbaseline_witness = {
                            "left": list(left),
                            "k": k,
                            "replacement": list(replacement),
                        }
                    if gain == -1 and witness_minus_one is None:
                        witness_minus_one = {
                            "left": list(left),
                            "k": k,
                            "replacement": list(replacement),
                        }
        rows.append(
            {
                "s": s,
                "max_gain": max(gains),
                "best_nonbaseline_gain": best_nonbaseline,
                "largest_negative_gain": max((gain for gain in gains if gain < 0), default=None),
                "minus_one_reachable": -1 in gains,
                "near_zero_gains": sorted(gain for gain in gains if -12 <= gain <= 12),
                "minus_one_witness": witness_minus_one,
                "best_nonbaseline_witness": best_nonbaseline_witness,
                "replacement_partition_count": sum(len(replacements[k]) for k in range(s + 1)),
            }
        )
    return rows


CSV_FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "s",
    "minus_one_score",
    "minus_one_reachable",
    "best_nonbaseline_gain",
    "largest_negative_gain",
    "proof_regime",
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--s-max", type=int, default=5000)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/a6_fixed_cost_scan_s5000.csv"),
    )
    args = parser.parse_args()
    if args.s_max < 8:
        raise ValueError("s_max must be at least 8 so the analytic proof regime is represented")

    left_rows: list[tuple[tuple[int, ...], int, int]] = []
    for left in partitions(30):
        left_rows.append((left, within(left, 5), f_value(left)))
    if len(left_rows) != 5604:
        raise AssertionError("unexpected partition count for 30")

    by_f: dict[int, list[tuple[tuple[int, ...], int]]] = {}
    for left, b5, f in left_rows:
        by_f.setdefault(f, []).append((left, b5))
    f18 = by_f[18]
    high_b = [(left, b5) for left, b5 in f18 if b5 >= 61]
    low_b = [(left, b5) for left, b5 in f18 if b5 <= 60]
    high_b_u13_max = max(u18(left, part) for left, _ in high_b for part in (1, 3))
    baseline_u_max_checked = max(u18(BASE_LEFT, part) for part in range(1, 128) if part != 2)
    max_b_all = max(b5 for _, b5, _ in left_rows)
    max_b_by_f = {str(f): max(b5 for _, b5 in group) for f, group in sorted(by_f.items())}

    # Finite facts needed by the analytic proof.
    assert len(f18) == 98
    assert max_b_all == 76
    assert max(b5 for _, b5 in f18) == 75
    assert sum(b5 == 75 for _, b5 in f18) == 1
    assert not any(b5 == 74 for _, b5 in f18)
    assert max(b5 for _, b5 in f18 if b5 < 75) == 73
    assert high_b_u13_max <= 0
    assert baseline_u_max_checked == -8
    assert max(b5 for _, b5 in low_b) == 60

    small = small_s_scan(left_rows)
    sqrt2, sqrt5 = Decimal(2).sqrt(), Decimal(5).sqrt()
    output_rows: list[dict[str, object]] = []
    small_by_s = {int(row["s"]): row for row in small}
    for s in range(1, args.s_max + 1):
        score = s * s + 17 * s + 75
        cost = Decimal(6) * sqrt5 + Decimal(s) * sqrt2
        if s <= 12:
            exact = small_by_s[s]
            reachable = bool(exact["minus_one_reachable"])
            best_nonbaseline = int(exact["best_nonbaseline_gain"])
            largest_negative: object = exact["largest_negative_gain"]
            status = "exact_full_two_grid_enumeration"
            regime = "all P partitions of 30 and all normalized R with k<=s"
        else:
            reachable = False
            best_nonbaseline = -2
            largest_negative = -2
            status = "proved_within_fixed_two_grid_repartition_model"
            regime = (
                "analytic proof valid for s>=8: C<=0 and C<=(3-k)/2, "
                "plus the finite 5604-P/F=18 certificate; gain -2 witness "
                "P=(8,5,5,5,5,2),R=empty"
            )
        output_rows.append(
            {
                "score": score,
                "cost": str(cost),
                "family": "a6_fixed_cost_two_grid",
                "parameters": f"s={s};sum5=30;sum2={2*s}",
                "status": status,
                "s": s,
                "minus_one_score": score - 1,
                "minus_one_reachable": str(reachable).lower(),
                "best_nonbaseline_gain": best_nonbaseline,
                "largest_negative_gain": largest_negative,
                "proof_regime": regime,
            }
        )

    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_FIELDS)
        writer.writeheader()
        writer.writerows(output_rows)

    s233 = output_rows[232] if args.s_max >= 233 else None
    certificate = {
        "model": "P partitions 30 on 1/sqrt(5), Q partitions 2s on 1/sqrt(2)",
        "exact_gain_formula": (
            "G=B5(P)-75+s(F(P)-18)+B2(R)-k(k-1)+W_P(R)-kF(P), "
            "Q=2^(s-k) union R, 2 not in R, sum(R)=2k"
        ),
        "left_partition_count": len(left_rows),
        "f18_partition_count": len(f18),
        "max_b5_all": max_b_all,
        "max_b5_by_f": max_b_by_f,
        "f18_b5_distribution": dict(sorted(Counter(b5 for _, b5 in f18).items())),
        "f18_unique_b75": [list(left) for left, b5 in f18 if b5 == 75],
        "f18_b74_count": sum(b5 == 74 for _, b5 in f18),
        "f18_b73_witnesses": [list(left) for left, b5 in f18 if b5 == 73],
        "f18_high_b_count": len(high_b),
        "f18_high_b_u_at_1_or_3_max": high_b_u13_max,
        "baseline_u_allowed_max": baseline_u_max_checked,
        "f_less_18_bound": {
            "strong_form": (
                "Writing t=s-k and C=(sum h18-o(o-1))/4 gives C<=0 and "
                "C<=(3-k)/2. If t>=3 then G<=1-t<=-2. If t<=2 then "
                "G<=(5-s-t)/2, hence integer G<=-2 for s>=8."
            ),
            "u17_even": "U17(r)<=r for even r!=2",
            "u17_odd": "U17(r)<=7 for odd r",
            "sum_bound": "sum U17(r)-o(o-1)<=2k+16",
            "b5_bound": "B5(P)<=76 from all 5604 partitions",
            "final": "4G<=20-2s for every F(P)<18 and k<=s",
        },
        "f18_bound": (
            "For B5>=61 all possibly nonnegative parts r=1,3 have U18<=0; "
            "all r>=4 have U18<0.  Nonbaseline B5<=73.  The unique B5=75 "
            "baseline has U18<=-8 for every r!=2.  For B5<=60, "
            "sum U18-o(o-1)<=1.  Hence every nonbaseline gain is <=-2."
        ),
        "small_s_exact": small,
        "analytic_proved_range": [8, args.s_max],
        "exact_enumeration_range": [1, 12],
        "combined_all_s_3_to_smax_miss_minus_one": all(
            row["minus_one_reachable"] == "false" for row in output_rows[2:]
        ),
        "combined_all_s_3_to_smax_have_exact_minus_two_as_second_score": all(
            int(row["best_nonbaseline_gain"]) == -2 for row in output_rows[2:]
        ),
        "s233": s233,
        "interpretation_warning": (
            "This proves a hole in the fixed two-grid score spectrum.  It becomes a "
            "counterexample to an exact-platform/no-hole conjecture only if the A6 cost "
            "is independently established as g(S0) and if the conjecture requires the "
            "same optimal cost to realize S0-1.  Other real-coordinate constructions at "
            "that cost are not excluded here."
        ),
    }
    _ws.output_path(args.out.with_name("a6_fixed_cost_certificate.json")).write_text(
        json.dumps(certificate, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "left_partition_count": len(left_rows),
                "f18_partition_count": len(f18),
                "small_s_minus_one_hits": [row["s"] for row in small if row["minus_one_reachable"]],
                "analytic_proved_range": [8, args.s_max],
                "combined_gap_range": [3, args.s_max],
                "s233": s233,
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
