#!/usr/bin/env python3
"""Checkpointed exact-cut/partition pruning for fixed-n=5 demand graphs."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source
from math_ai.theory.fixed_n5_report_io import write_json_report

import argparse
import csv
from decimal import Decimal, ROUND_FLOOR, localcontext
import json
from pathlib import Path
import subprocess

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")
from math_ai.theory.fixed_n5_candidate_audit import reconstruct


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=1)
    parser.add_argument("--max", type=int, default=20)
    args = parser.parse_args()
    source = RESULTS / "fixed_n5_candidates_m1000_d4000_k28.csv"
    candidate_rows = {
        int(row["M"]): row
        for row in csv.DictReader(_ws.open_input(source, encoding="utf-8", newline=""))
    }
    exe = build_source(_ws.source_path("research/verify/fixed_n5_prune_probe.cpp"))
    checkpoint = HERE / f"fixed_n5_cut_prune_{args.min}_{args.max}.json"
    payload = {"minimum_M": args.min, "maximum_M": args.max, "rows": []}
    if _ws.data_is_file(checkpoint):
        old = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
        if old.get("minimum_M") == args.min and old.get("maximum_M") == args.max:
            payload = old
    done = {int(row["M"]) for row in payload["rows"]}
    for M in range(args.min, args.max + 1):
        if M in done:
            continue
        source_row = candidate_rows[M]
        score, U, kind = reconstruct(
            source_row["construction"], int(source_row["construction_score"]), precision=130
        )
        assert score >= M
        with localcontext() as context:
            context.prec = 120
            U2 = U * U
            quarter = U2 / 4
            cut_bound = int(quarter.to_integral_value(rounding=ROUND_FLOOR))
            fraction = quarter - cut_bound
            if fraction < Decimal("1e-90"):
                fraction = Decimal(0)
            elif fraction > 1 - Decimal("1e-90"):
                cut_bound += 1
                fraction = Decimal(0)
            scale = 10**12
            # Always move one grid unit upward; this preserves safety even if
            # U^2 itself is exactly on the 1e-12 rational grid.
            u2_upper_num = int((U2 * scale).to_integral_value(rounding=ROUND_FLOOR)) + 1
        out_csv = _ws.output_path(HERE / f"fixed_n5_cut_survivors_M{M}.csv")
        completed = subprocess.run(
            [str(exe), str(M), str(U), str(cut_bound), str(u2_upper_num), str(scale), str(out_csv)],
            check=True,
            capture_output=True,
            text=True,
        )
        row = json.loads(completed.stdout)
        row.update(
            {
                "candidate_kind": kind,
                "candidate_description": source_row["construction"],
                "candidate_score": score,
                "U_130digit": str(U),
                "U2_over_4_fractional_part": str(fraction),
                "survivor_csv": str(out_csv),
            }
        )
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        write_json_report(checkpoint, payload, atomic=True)
        print(json.dumps(row, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
