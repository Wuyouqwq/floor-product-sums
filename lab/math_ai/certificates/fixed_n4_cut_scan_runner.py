#!/usr/bin/env python3
"""Checkpointed exact-cut pruning for fixed-n=4 full demand graphs."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from decimal import Decimal, ROUND_FLOOR, localcontext
import json
from pathlib import Path

from math_ai.certificates.fixed_graph_runner_support import (
    load_range_checkpoint,
    run_native_json,
    write_json_checkpoint,
)
from math_ai.native import build_source
from math_ai.theory.fixed_n4_closed_form_audit import closed_cost

HERE = _ws.data_dir("verify")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=55)
    parser.add_argument("--max", type=int, default=100)
    args = parser.parse_args()
    if args.min > args.max:
        parser.error("--min must not exceed --max")

    source = _ws.source_path(Path("research/verify/fixed_n4_prune_probe.cpp"))
    executable = _ws.executable_path(HERE / "fixed_n4_prune_probe.exe")
    built = build_source(source)
    if built.resolve() != executable.resolve():
        raise RuntimeError(f"native build path mismatch: {built} != {executable}")

    checkpoint = HERE / f"fixed_n4_cut_prune_{args.min}_{args.max}.json"
    payload = load_range_checkpoint(
        checkpoint,
        minimum=args.min,
        maximum=args.max,
        initial={"minimum_M": args.min, "maximum_M": args.max, "rows": []},
    )
    done = {int(row["M"]) for row in payload["rows"]}
    for M in range(args.min, args.max + 1):
        if M in done:
            continue
        upper, branch = closed_cost(M, precision=100)
        with localcontext() as context:
            context.prec = 100
            cut_bound = int((upper * upper / 4).to_integral_value(rounding=ROUND_FLOOR))
            # Preserve the original wide Decimal interval margin around the integer cut.
            cut_fraction = upper * upper / 4 - cut_bound
            if cut_fraction < Decimal("1e-70"):
                cut_fraction = Decimal(0)
            elif cut_fraction > 1 - Decimal("1e-70"):
                cut_bound += 1
                cut_fraction = Decimal(0)
        out_csv = _ws.output_path(HERE / f"fixed_n4_cut_survivors_M{M}.csv")
        row = run_native_json(executable, (M, upper, cut_bound, out_csv))
        row.update(
            {
                "branch": branch,
                "U_100digit": str(upper),
                "U2_over_4_fractional_part": str(cut_fraction),
                "survivor_csv": str(out_csv),
            }
        )
        payload["rows"].append(row)
        payload["rows"].sort(key=lambda item: int(item["M"]))
        write_json_checkpoint(checkpoint, payload)
        print(json.dumps(row, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
