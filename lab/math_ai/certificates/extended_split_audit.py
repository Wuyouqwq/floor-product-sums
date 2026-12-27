#!/usr/bin/env python3
"""Same-radical rational zero-loss split closure for extended grid types."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.split_closure import canonical, closure, parse_fraction, vector_json


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument("--input", type=Path, default=here / "extended_grid_results.json")
    parser.add_argument("--max-denominator", type=int, default=64)
    parser.add_argument("--max-support", type=int, default=60)
    parser.add_argument("--max-states", type=int, default=20_000)
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    data = json.loads(_ws.read_text(args.input, encoding="utf-8"))
    records = []
    for item in data["records"]:
        if item["status"] != "audited":
            continue
        grouped: dict[int, set[tuple[Fraction, ...]]] = {}
        for construction in item["canonical_constructions"]:
            c = construction["canonical"]
            s = int(c["squarefree_denominator"])
            coeffs = canonical(tuple(parse_fraction(v) for v in c["coefficients_over_sqrt_s"]))
            grouped.setdefault(s, set()).add(coeffs)
        for s, seeds in grouped.items():
            found, truncated = closure(
                seeds, s, args.max_denominator, args.max_support, args.max_states
            )
            records.append(
                {
                    "score": item["score"],
                    "cost_key": item["cost_key"],
                    "squarefree_denominator": s,
                    "seed_count": len(seeds),
                    "closure_count": len(found),
                    "new_count": len(found - seeds),
                    "truncated": truncated,
                    "new_constructions": [
                        vector_json(s, v) for v in sorted(found - seeds, reverse=True)
                    ],
                    "scope": "same-radical rational lossless splits; reduced piece denominators bounded",
                }
            )
    payload = {
        "metadata": {
            "max_denominator": args.max_denominator,
            "max_support": args.max_support,
            "max_states": args.max_states,
            "warning": "does not cover cross-radical or irrational splits",
        },
        "summary": {
            "records": len(records),
            "new_types": sum(r["new_count"] for r in records),
            "truncated": sum(bool(r["truncated"]) for r in records),
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "extended_split_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "extended_split_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
