from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import csv
import json
import math
import re
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.fixed_n5_odd_cycle_batch_audit import old_open_set

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")

RESIDUAL_ACTUAL = {
    555,
    549,
    545,
    539,
    535,
    529,
    519,
    515,
    509,
    499,
    447,
    437,
    427,
    417,
    407,
    397,
    387,
    377,
    367,
    347,
    337,
    327,
    317,
    307,
    249,
    233,
    195,
    179,
    161,
    151,
    141,
    137,
    101,
    87,
    71,
    51,
    47,
    37,
    31,
    21,
    15,
    7,
}
PLATFORMS = {
    357,
    239,
    229,
    219,
    215,
    209,
    205,
    199,
    189,
    153,
    143,
    133,
    131,
    127,
    123,
    121,
    117,
    113,
    111,
    107,
    97,
    95,
    89,
    85,
    79,
    75,
    69,
    65,
    63,
    61,
    59,
    55,
    53,
    49,
    45,
    43,
    39,
    35,
    29,
    27,
    23,
    17,
    13,
    11,
    5,
}
LOW_FULL = {5, 11, 13, 17, 23, 27, 29, 35, 39, 43, 45}


def connected_file(m: int) -> Path:
    if m == 357:
        return HERE / "fixed_n5_m357_connected_basic_exact_w22_52.json"
    if m == 239:
        return HERE / "fixed_n5_m239_connected_basic_exact_w14_37.json"
    if m in {229, 219, 209, 199, 189}:
        return HERE / f"fixed_n5_m{m}_platform_connected_exact.json"
    return HERE / f"fixed_n5_m{m}_left_connected_exact.json"


def disconnected_file(m: int) -> Path:
    if m == 357:
        return HERE / "fixed_n5_m357_disconnected_basic_exact_w22_52.json"
    if m == 239:
        return HERE / "fixed_n5_m239_disconnected_basic_exact_w14_37.json"
    if m in {229, 219, 209, 199, 189}:
        return HERE / f"fixed_n5_m{m}_platform_disconnected_exact.json"
    return HERE / f"fixed_n5_m{m}_left_disconnected_exact.json"


def main() -> None:
    residual = old_open_set()
    assert RESIDUAL_ACTUAL.isdisjoint(PLATFORMS)
    assert RESIDUAL_ACTUAL | PLATFORMS == residual
    full = json.loads(_ws.read_text(HERE / "fixed_n5_full_enum_1_49_audit.json"))
    if full.get("range_fully_audited") != [1, 49]:
        raise ValueError("complete classification requires the full 1-49 baseline profile")
    swallowed = full.get("swallowed_thresholds", full.get("swallowed_thresholds_through_M48"))
    assert set(swallowed) == LOW_FULL

    envelope = {
        int(r["M"]): r
        for r in csv.DictReader(
            _ws.open_input(RESULTS / "fixed_n5_product_triple_m100000.csv", encoding="utf-8")
        )
    }
    platform_rows = []
    for m in sorted(PLATFORMS):
        if m in LOW_FULL:
            row = full["rows"][m - 1]
            platform_rows.append(
                {
                    "M": m,
                    "proof": "full demand-graph enumeration M<=49",
                    "essential_vector_orbits_complete": row["essential_vector_orbits"],
                    "exact_score_orbits_complete": len(
                        {
                            tuple(c["vector_orbit_key"])
                            for c in row["equality_certificates"]
                            if c["actual_floor_score"] == m
                        }
                    ),
                }
            )
            continue
        r = envelope[m]
        match = re.fullmatch(r"product4\+1:a=(\d+):c=(\d+)", r["construction"])
        assert match and int(r["exact_score"]) == m + 1
        a, c = map(int, match.groups())
        ucost = Fraction((4 * a + c) ** 2, a)
        tails = set()
        s = c - a
        for u in range(-a + 1, 3 * a):
            v = s - u
            if a + v > 0 and (u * v) // a == -1:
                tails.add(tuple(sorted((a + u, a + v))))
        assert tails
        for p, q in tails:
            nums = (a, a, a, p, q)
            assert integer_floor_pair_score(nums, a) == m
            assert Fraction(sum(nums) ** 2, a) == ucost
        con = json.loads(_ws.read_text(connected_file(m)))
        dis = json.loads(_ws.read_text(disconnected_file(m)))
        assert Fraction(*map(int, con["best_cost_square"].split("/"))) == ucost
        assert not con["below_upper"]
        assert dis["k3_plus_k2_below_upper"] == 0 and dis["p3_plus_k2_below_upper"] == 0
        # Exclude vectors supported on <=4 positive coordinates.
        assert 4 * math.ceil(2 * m / 3) > ucost
        platform_rows.append(
            {
                "M": m,
                "platform_with": m + 1,
                "cost_square": [ucost.numerator, ucost.denominator],
                "explicit_exact_orbits": len(tails),
                "essential_orbit_lower_bound": len(tails) + 1,
                "active_weight_range": con["range"],
                "proof": "nine basic KKT supports, exact rational/quadratic-surd enumeration",
            }
        )

    result = {
        "residual_set_size_after_analytic_and_strict_tables": len(residual),
        "residual_actual_count": len(RESIDUAL_ACTUAL),
        "platform_count": len(PLATFORMS),
        "platforms": sorted(PLATFORMS),
        "highest_platform": max(PLATFORMS),
        "sharp_eventual_all_step_threshold": max(PLATFORMS) + 1,
        "platform_rows": platform_rows,
        "complete_actual_step_classification": "for every positive M, M is actual iff M is not in the 45-point platform list",
        "complete_exact_score_theorem": "for every positive M, some global optimum has actual floor score exactly M",
        "exact_score_reason": "actual steps are automatic; every platform has an explicit same-cost exact predecessor (complete low-range vectors from full graph enumeration)",
        "coverage_dependency": "all evens analytic; odd two-tail analytic beyond finite bridge; exact strict common/C5/triangle/stability certificates; all 87 residual odd scores partitioned above",
    }
    write_json_report(HERE.joinpath("fixed_n5_complete_step_classification_audit.json"), result)
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "residual_set_size_after_analytic_and_strict_tables",
                    "residual_actual_count",
                    "platform_count",
                    "highest_platform",
                    "sharp_eventual_all_step_threshold",
                    "complete_exact_score_theorem",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
