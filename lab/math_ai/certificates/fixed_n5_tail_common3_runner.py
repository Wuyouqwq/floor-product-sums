#!/usr/bin/env python3
"""Checkpointed common-denominator search over the remaining n=5 odd gaps."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")
from math_ai.theory.fixed_n5_triple_step_certificate import enumerate_step_window


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=100_000)
    parser.add_argument("--max-denominator", type=int, default=5_000)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    if args.max_denominator < 1:
        parser.error("--max-denominator must be positive")
    positive, negative = enumerate_step_window(args.limit)
    old_witnessed = set(positive) | set(negative)
    old_missing = [m for m in range(1, args.limit + 1, 2) if m not in old_witnessed]
    exe = build_source(_ws.source_path("research/verify/fixed_n5_m4047_common3_search.cpp"))
    checkpoint = HERE / f"fixed_n5_tail_common3_D{args.max_denominator}.json"
    if _ws.data_is_file(checkpoint):
        payload = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        if (
            payload.get("old_two_tail_limit") != args.limit
            or payload.get("maximum_common_denominator") != args.max_denominator
        ):
            raise ValueError("checkpoint parameters do not match --limit and --max-denominator")
    else:
        payload = {
            "old_two_tail_limit": args.limit,
            "maximum_common_denominator": args.max_denominator,
            "old_missing_odd_count": len(old_missing),
            "rows": [],
        }
    done = {int(row["M"]) for row in payload["rows"]}
    for M in sorted(old_missing, reverse=True):
        if M in done:
            continue
        shard = _ws.output_path(
            HERE / f"fixed_n5_m{M}_common3_search_1_{args.max_denominator}.json"
        )
        subprocess.run(
            [str(exe), str(M), "1", str(args.max_denominator), str(shard)],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        result = json.loads(_ws.read_text(shard, encoding="utf-8"))
        found = bool(result["found_target_score"])
        row = {"M": M, "found": found}
        if found:
            D, S, p, r, t = map(int, result["best_parameters_D_S_p_r_t"])
            numerators = (p, p, p, r, t)
            score = integer_floor_pair_score(numerators, D)
            gap_twice_numerator = 5 * (M + 1) * D - 2 * S * S
            assert score >= M and gap_twice_numerator > 0 and sum(numerators) == S
            gap = Fraction(gap_twice_numerator, 2 * D)
            row.update(
                {
                    "D": D,
                    "numerators": list(numerators),
                    "actual_score": score,
                    "sum_numerators": S,
                    "cost_square": f"{S*S}/{D}",
                    "strict_square_gap": f"{gap.numerator}/{gap.denominator}",
                }
            )
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        filled = {int(item["M"]) for item in payload["rows"] if item["found"]}
        remaining = [m for m in old_missing if m not in filled]
        payload["filled_count"] = len(filled)
        payload["highest_remaining_old_gap"] = max(remaining, default=None)
        payload["continuous_all_step_threshold"] = max(remaining) + 1 if remaining else 1
        write_json_report(checkpoint, payload, atomic=True)
        print(json.dumps(row, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
