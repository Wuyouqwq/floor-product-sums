#!/usr/bin/env python3
"""Reproducible targeted scale checks beyond the dense total-numerator scan."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from pathlib import Path

from math_ai.certificates.scan_scaled_grids import canonical_json, enumerate_grid
from math_ai.certificates.verify_frontier import PLATEAUS, vector_key

DEFAULT_SCORES = (31, 37, 58, 67, 93)


def main() -> None:
    parser = argparse.ArgumentParser()
    here = Path("research/verify")
    parser.add_argument("--scores", type=int, nargs="+", default=DEFAULT_SCORES)
    parser.add_argument("--scale", type=int, default=2)
    parser.add_argument("--out-dir", type=Path, default=here)
    args = parser.parse_args()

    records = []
    for M in args.scores:
        p = next(item for item in PLATEAUS if item.hi == M)
        types, maximum, leaves, pruned = enumerate_grid(p, args.scale)
        constructions = []
        seen = set()
        for q in types.get(M, []):
            key = vector_key(q, p.d * args.scale * args.scale)
            if key in seen:
                continue
            seen.add(key)
            constructions.append(
                {
                    "q": list(q),
                    "d": p.d * args.scale * args.scale,
                    "canonical": canonical_json(key),
                }
            )
        records.append(
            {
                "score": M,
                "cost_label": p.label,
                "scale": args.scale,
                "L": p.L * args.scale,
                "d": p.d * args.scale * args.scale,
                "maximum_score": maximum,
                "multiplicity_grid": len(constructions),
                "canonical_constructions": constructions,
                "visited_relevant_leaves": leaves,
                "pruned_branches": pruned,
                "scope": "complete single common-denominator grid at the stated scale",
            }
        )

    payload = {
        "metadata": {
            "scores": list(args.scores),
            "scale": args.scale,
            "warning": "targeted finite grids only",
        },
        "records": records,
    }
    _ws.output_path(args.out_dir).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out_dir / "targeted_scaled_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(args.out_dir / "targeted_scaled_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    mismatches = [r for r in records if r["maximum_score"] != r["score"]]
    print(json.dumps({"records": len(records), "mismatches": len(mismatches)}, ensure_ascii=False))
    if mismatches:
        raise SystemExit("targeted grid maximum mismatch")


if __name__ == "__main__":
    main()
