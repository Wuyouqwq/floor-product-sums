#!/usr/bin/env python3
"""Checkpointed 2+2+1 search over gaps left by the 3+1+1 scan."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

from fractions import Fraction
import json
from pathlib import Path
import subprocess

HERE = _ws.data_dir("verify")
MAX_D = 5_000


def main() -> None:
    previous = json.loads(
        _ws.read_text(HERE / "fixed_n5_tail_common3_D5000.json", encoding="utf-8")
    )
    targets = sorted((int(row["M"]) for row in previous["rows"] if not row["found"]), reverse=True)
    checkpoint = HERE / "fixed_n5_tail_common221_D5000.json"
    payload = (
        json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        if _ws.data_is_file(checkpoint)
        else {
            "input": "fixed_n5_tail_common3_D5000.json false rows",
            "maximum_common_denominator": MAX_D,
            "rows": [],
        }
    )
    if payload.get("maximum_common_denominator") != MAX_D:
        raise ValueError("checkpoint maximum_common_denominator does not match this runner")
    done = {int(row["M"]) for row in payload["rows"]}
    exe = build_source(_ws.source_path("research/verify/fixed_n5_tail_common221_search.cpp"))
    for M in targets:
        if M in done:
            continue
        shard = _ws.output_path(HERE / f"fixed_n5_m{M}_common221_search_1_{MAX_D}.json")
        subprocess.run(
            [str(exe), str(M), "1", str(MAX_D), str(shard)], check=True, stdout=subprocess.DEVNULL
        )
        result = json.loads(_ws.read_text(shard, encoding="utf-8"))
        found = bool(result["found_target_score"])
        row = {"M": M, "found": found}
        if found:
            D, S, p, r, t = map(int, result["best_parameters_D_S_p_r_t"])
            q = (p, p, r, r, t)
            score = integer_floor_pair_score(q, D)
            gap2 = 5 * (M + 1) * D - 2 * S * S
            assert score >= M and gap2 > 0 and sum(q) == S
            gap = Fraction(gap2, 2 * D)
            row.update(
                {
                    "D": D,
                    "numerators": list(q),
                    "actual_score": score,
                    "sum_numerators": S,
                    "cost_square": f"{S*S}/{D}",
                    "strict_square_gap": f"{gap.numerator}/{gap.denominator}",
                }
            )
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        combined_filled = {int(item["M"]) for item in previous["rows"] if item["found"]} | {
            int(item["M"]) for item in payload["rows"] if item["found"]
        }
        all_old = {int(item["M"]) for item in previous["rows"]}
        remaining = sorted(all_old - combined_filled)
        payload["new_filled_count"] = sum(bool(item["found"]) for item in payload["rows"])
        payload["highest_remaining_old_gap_after_both_shapes"] = max(remaining, default=None)
        payload["continuous_all_step_threshold_after_both_shapes"] = max(remaining, default=0) + 1
        write_json_report(checkpoint, payload, atomic=True)
        print(json.dumps(row, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
