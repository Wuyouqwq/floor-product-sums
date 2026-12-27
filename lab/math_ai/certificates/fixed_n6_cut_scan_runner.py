#!/usr/bin/env python3
"""Checkpointed safe cut/partition pruning for fixed-n=6 demand graphs.

The embedded fixed-n=5 optimum (sixth coordinate zero) supplies a rigorous
upper bound.  The probe enumerates every 15-edge integer demand graph of total
weight M, then applies only necessary cut and block inequalities before S6
isomorphism reduction.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path

from math_ai.certificates.fixed_graph_runner_support import (
    load_range_checkpoint,
    run_native_json,
    write_json_checkpoint,
)
from math_ai.native import build_source

HERE = _ws.data_dir("verify")
N5_AUDIT = HERE / "fixed_n5_full_enum_1_49_audit.json"
N6_EXACT_UPPER_SQUARES = {
    15: Fraction(36),
    20: Fraction(49),
    24: Fraction(121, 2),
    25: Fraction(121, 2),
    29: Fraction(72),
    30: Fraction(72),
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=1)
    parser.add_argument("--max", type=int, default=15)
    args = parser.parse_args()
    if not 1 <= args.min <= args.max <= 49:
        parser.error("require 1 <= --min <= --max <= 49")

    n5 = json.loads(_ws.read_text(N5_AUDIT, encoding="utf-8"))
    n5_rows = {int(row["M"]): row for row in n5["rows"]}
    source = _ws.source_path(Path("research/verify/fixed_n6_prune_probe.cpp"))
    executable = _ws.executable_path(HERE / "fixed_n6_prune_probe.exe")
    built = build_source(source)
    if built.resolve() != executable.resolve():
        raise RuntimeError(f"native build path mismatch: {built} != {executable}")

    checkpoint = HERE / f"fixed_n6_cut_prune_{args.min}_{args.max}.json"
    payload = load_range_checkpoint(
        checkpoint,
        minimum=args.min,
        maximum=args.max,
        initial={
            "minimum_M": args.min,
            "maximum_M": args.max,
            "upper_bound_source": "embedded exact fixed-n=5 optimum",
            "rows": [],
        },
    )
    rows: list[dict[str, object]] = payload["rows"]  # type: ignore[assignment]
    done = {int(row["M"]) for row in rows}

    for m in range(args.min, args.max + 1):
        if m in done:
            continue
        embedded_square = Fraction(n5_rows[m]["candidate_cost_square_exact"])
        square = min(embedded_square, N6_EXACT_UPPER_SQUARES.get(m, embedded_square))
        cut_bound = square.numerator // (4 * square.denominator)
        with localcontext() as context:
            context.prec = 80
            upper = (Decimal(square.numerator) / Decimal(square.denominator)).sqrt()
        survivors = _ws.output_path(HERE / f"fixed_n6_cut_survivors_M{m}.csv")
        row = run_native_json(
            executable,
            (
                m,
                upper,
                cut_bound,
                square.numerator,
                square.denominator,
                survivors,
            ),
        )
        row.update(
            {
                "upper_bound_square": [square.numerator, square.denominator],
                "upper_bound_source_M": m,
                "upper_bound_source": (
                    "known fixed-n=6 exact-score construction"
                    if square < embedded_square
                    else "embedded exact fixed-n=5 optimum"
                ),
                "survivor_csv": str(survivors),
            }
        )
        rows.append(row)
        rows.sort(key=lambda item: int(item["M"]))
        write_json_checkpoint(checkpoint, payload)
        print(json.dumps(row, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
