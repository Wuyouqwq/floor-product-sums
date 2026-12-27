#!/usr/bin/env python3
"""Exact fixed-two-grid top-spectrum audit for high reverse mixed states.

The four reverse templates have a large sqrt(5) block and a fixed sqrt(2)
block.  Large left parts are reduced by splitting off 5; the remaining
alphabet 1..13 is handled by an exact residue-weight enumeration.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

HERE = _ws.data_dir("verify")
from math_ai.certificates.mixed_hole_full_integer_proof import (
    floor_over_sqrt10,
    partitions_desc,
)  # noqa: E402

CASES = (
    ("Y3", 19_557, 3, 2),
    ("B3", 19_836, 3, 0),
    ("Y4", 17_111, 4, 2),
    ("B4", 18_949, 4, 0),
)
RESIDUE_PARTS = (1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13)


def cross(part: int, right: tuple[int, ...]) -> int:
    return sum(floor_over_sqrt10(part * q) for q in right)


def right_within(right: tuple[int, ...]) -> int:
    return sum(
        right[i] * right[j] // 2 for i in range(len(right)) for j in range(i + 1, len(right))
    )


def residue_penalty(parts: tuple[int, ...]) -> int:
    return sum(
        (parts[i] * parts[j]) % 5 for i in range(len(parts)) for j in range(i + 1, len(parts))
    )


def integer_quadratic_max(linear: int) -> int:
    return max(linear * n - n * (n - 1) for n in range(max(3, linear + 3)))


def top_score(r: int, k: int, tail: int) -> int:
    # left 5^r plus optional numerator-2 tail; right 2^k
    left = 5 * r * (r - 1) // 2 + (2 * r if tail else 0)
    right = k * (k - 1)
    cross_total = 3 * k * r + (k if tail else 0)
    return left + right + cross_total


def audit_case(name: str, r: int, k: int, tail: int) -> dict[str, object]:
    total_left = 5 * r + tail
    g0 = 3 * k
    b0 = k * (k - 1)
    low_g_rows = []
    near: list[dict[str, object]] = []

    for right in partitions_desc(2 * k):
        G = cross(5, right)
        B = right_within(right)
        C2 = cross(2, right)
        weights = {p: 5 * p - p * p + 10 * cross(p, right) - 2 * G * p for p in range(1, 14)}
        constant = 10 * (B - b0) if tail == 0 else -6 + 4 * G - 10 * C2 + 10 * (B - b0)

        if G < g0:
            linear = max(weights[p] for p in RESIDUE_PARTS)
            upper = (
                10 * r * (G - g0)
                + max(0, weights[10]) * (total_left // 10)
                + integer_quadratic_max(linear)
                + constant
            )
            assert upper < -30
            low_g_rows.append(
                {
                    "right": list(right),
                    "G": G,
                    "constant": constant,
                    "linear_residue_upper": linear,
                    "weight_10": weights[10],
                    "E_times_10_upper": upper,
                }
            )
            continue

        assert G == g0
        linear = max(weights[p] for p in RESIDUE_PARTS)
        possible_n = [n for n in range(40) if n * linear - n * (n - 1) + constant >= -30]
        # The quadratic is strictly decreasing from n=40 onward because
        # linear<=8; its n=40 value is already below -30.
        assert linear <= 8
        assert 40 * linear - 40 * 39 + constant < -30
        for n in possible_n:
            coarse_no_10 = n * linear - n * (n - 1) + constant
            assert weights[10] < 0
            c10_max = max(0, (coarse_no_10 + 30) // (-weights[10]))
            for residues in combinations_with_replacement(RESIDUE_PARTS, n):
                if (sum(residues) - tail) % 5:
                    continue
                base_E = (
                    sum(weights[p] for p in residues) - 2 * residue_penalty(residues) + constant
                )
                for c10 in range(c10_max + 1):
                    c5 = (total_left - sum(residues) - 10 * c10) // 5
                    if c5 < 0:
                        continue
                    E = base_E + c10 * weights[10]
                    if E >= -30:
                        near.append(
                            {
                                "E_times_10": E,
                                "score_difference": E // 10,
                                "right": list(right),
                                "residue_parts": list(residues),
                                "count_10": c10,
                                "count_5": c5,
                            }
                        )

    zeros = [row for row in near if row["E_times_10"] == 0]
    minus_ones = [row for row in near if row["E_times_10"] == -10]
    minus_twos = [row for row in near if row["E_times_10"] == -20]
    assert all(int(row["E_times_10"]) % 10 == 0 for row in near)
    assert max(int(row["E_times_10"]) for row in near) == 0
    expected_residue = [] if tail == 0 else [2]
    assert zeros == [
        {
            "E_times_10": 0,
            "score_difference": 0,
            "right": [2] * k,
            "residue_parts": expected_residue,
            "count_10": 0,
            "count_5": r,
        }
    ]
    assert not minus_ones
    assert minus_twos

    # Completeness beyond the bounded alphabet: splitting p>=14 into
    # 5+(p-5) gains at least p-5-len(right).  An S-1 point would therefore
    # split to the unique top with total gain exactly one.  The final top has
    # right=2^k and left=5^r,(optional 2), so an original large part is 0 or 2
    # mod 5.  It is at least 15 or 17, and its first split gains at least
    # p-5-k >=7 (k=3) or >=6 (k=4), contradiction.

    return {
        "family": name,
        "parameter": r,
        "fixed_cost": f"{r}*sqrt(5)+{k}*sqrt(2)" + ("+2/sqrt(5)" if tail else ""),
        "top_score": top_score(r, k, tail),
        "right_partition_count": sum(1 for _ in partitions_desc(2 * k)),
        "low_G_rows": low_g_rows,
        "bounded_near_top_E_values": sorted({row["E_times_10"] for row in near}, reverse=True),
        "bounded_near_top_records": near,
        "large_part_closure": (
            "split every p>=14 as 5+(p-5); an S-1 point would have to end at the "
            "unique top with total gain 1, but the first compatible original large "
            "part gains at least 7 for k=3 or 6 for k=4"
        ),
        "conclusion": {
            "unique_top": True,
            "S_minus_1_reachable": False,
            "S_minus_2_reachable": True,
        },
    }


def compressed_score(denominator: int, blocks: tuple[tuple[int, int], ...]) -> int:
    total = 0
    for i, (p, count) in enumerate(blocks):
        total += count * (count - 1) // 2 * (p * p // denominator)
        for q, other_count in blocks[i + 1 :]:
            total += count * other_count * (p * q // denominator)
    return total


def main() -> None:
    cases = [audit_case(*case) for case in CASES]
    fillers = {
        "Y3": ((20, 19_557 - 2), (16, 5), (5, 1)),
        "B3": ((20, 19_836), (16, 2), (5, 1)),
        "Y4": ((20, 17_111), (16, 3), (10, 1)),
        "B4": ((20, 18_949 - 2), (16, 5), (10, 1)),
    }
    cost_certificates = {
        "Y3": "45 < 8+12sqrt(10), since 37^2=1369<1440",
        "B3": "37 < 12sqrt(10), since 37^2=1369<1440",
        "Y4": "58 < 8+16sqrt(10), since 50^2=2500<2560",
        "B4": "50 < 16sqrt(10), since 50^2=2500<2560",
    }
    filler_rows = []
    for row in cases:
        family = str(row["family"])
        blocks = fillers[family]
        score = compressed_score(80, blocks)
        assert score == int(row["top_score"]) - 1
        filler_rows.append(
            {
                "family": family,
                "denominator": 80,
                "blocks": [[p, count] for p, count in blocks],
                "score": score,
                "fills": "S-1",
                "strict_lower_cost_certificate": cost_certificates[family],
            }
        )

    payload = {
        "metadata": {
            "scope": "one high visible parameter from each reverse mixed template; complete fixed 1/sqrt(5),1/sqrt(2) integer grids",
            "arithmetic": "integer exact",
        },
        "cases": cases,
        "lower_cost_common_fillers": filler_rows,
        "joint_conclusion": (
            "Y3,B3,Y4,B4 each has an internal fixed-two-grid S-1 hole at the audited "
            "high visible parameter, but each hole is exactly filled below the mixed cost by its d=80 template"
        ),
    }
    _ws.output_path(HERE / "reverse_mixed_high_parameter_fixed_grid_audit.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps({row["family"]: row["conclusion"] for row in cases}, ensure_ascii=False))


if __name__ == "__main__":
    main()
