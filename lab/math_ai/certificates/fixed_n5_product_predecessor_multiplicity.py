#!/usr/bin/env python3
"""Audit the closed exact-predecessor count for n=5 product4+1 platforms."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import csv
import json
import re
from pathlib import Path

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")
OUT = HERE / "fixed_n5_product_predecessor_multiplicity.json"


def h_count(a: int, c: int) -> int:
    delta = abs(a - c)
    h = 0
    while (h + 1) * (h + 1 + delta) <= a:
        h += 1
    return h


def score(nums: tuple[int, ...], d: int) -> int:
    return integer_floor_pair_score(nums, d)


def main() -> None:
    census = list(
        csv.DictReader(
            _ws.open_input(HERE / "fixed_n5_platform_multiplicity_census.csv", encoding="utf-8-sig")
        )
    )
    envelope = {
        int(r["M"]): r
        for r in csv.DictReader(
            _ws.open_input(RESULTS / "fixed_n5_product_triple_m100000.csv", encoding="utf-8-sig")
        )
    }
    rows = []
    failures = []
    for row in census:
        m = int(row["M"])
        if m < 49:
            continue
        construction = envelope[m]["construction"]
        match = re.fullmatch(r"product4\+1:a=(\d+):c=(\d+)", construction)
        if not match:
            failures.append({"M": m, "kind": "construction", "got": construction})
            continue
        a, c = map(int, match.groups())
        hmax = h_count(a, c)
        witnesses = []
        for h in range(1, hmax + 1):
            nums = tuple(sorted((a, a, a, min(a, c) - h, max(a, c) + h), reverse=True))
            actual = score(nums, a)
            cost_num = sum(nums)
            if actual != m or cost_num != 4 * a + c:
                failures.append(
                    {
                        "M": m,
                        "kind": "witness",
                        "h": h,
                        "nums": nums,
                        "score": actual,
                        "cost_num": cost_num,
                    }
                )
            witnesses.append({"h": h, "numerators": nums, "denominator_square": a})
        reported = int(row["exact_score_orbits"])
        if hmax != reported:
            failures.append({"M": m, "kind": "multiplicity", "formula": hmax, "reported": reported})
        rows.append(
            {
                "M": m,
                "right_score": m + 1,
                "a": a,
                "c": c,
                "delta": abs(a - c),
                "H": hmax,
                "reported_exact_orbit_lower_bound": reported,
                "essential_orbit_lower_bound_including_overscore": hmax + 1,
                "witnesses": witnesses,
            }
        )

    distribution = {}
    for r in rows:
        distribution[str(r["H"])] = distribution.get(str(r["H"]), 0) + 1
    payload = {
        "formula": "H(a,c)=max{h>=1: h(h+|a-c|)<=a}",
        "vector": "(a,a,a,min(a,c)-h,max(a,c)+h)/sqrt(a)",
        "scope": "all 34 n=5 platforms M>=49; gives explicit exact-orbit counts/lower bounds, not a complete high-M census",
        "rows": rows,
        "H_distribution": distribution,
        "failures": failures,
        "passed": not failures,
    }
    write_json_report(OUT, payload)
    print(
        json.dumps(
            {
                "output": str(OUT),
                "rows": len(rows),
                "distribution": distribution,
                "passed": not failures,
            }
        )
    )


if __name__ == "__main__":
    main()
