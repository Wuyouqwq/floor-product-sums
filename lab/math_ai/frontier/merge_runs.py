#!/usr/bin/env python3
"""Merge heuristic frontier runs using exact rational cost comparisons.

Each input is a candidates_by_m.csv emitted by the Rust searcher.  The merge
never compares rounded floats: L1/sqrt(d1) < L2/sqrt(d2) is decided by
L1^2*d2 < L2^2*d1.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import json
import math
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("inputs", nargs="+", type=Path)
    return parser.parse_args()


def better(a: dict[str, object], b: dict[str, object]) -> bool:
    """Return True iff a is preferred to b."""
    left = int(a["l"]) ** 2 * int(b["d"])
    right = int(b["l"]) ** 2 * int(a["d"])
    if left != right:
        return left < right
    if int(a["score"]) != int(b["score"]):
        return int(a["score"]) > int(b["score"])
    pa = tuple(map(int, str(a["parts"]).split()))
    pb = tuple(map(int, str(b["parts"]).split()))
    return (len(pa), pa, str(a["source"])) < (len(pb), pb, str(b["source"]))


def same_cost(a: dict[str, object], b: dict[str, object]) -> bool:
    return int(a["l"]) ** 2 * int(b["d"]) == int(b["l"]) ** 2 * int(a["d"])


def edges(parts: list[int], d: int) -> list[list[int]]:
    return [
        [i, j, parts[i] * parts[j] // d]
        for i in range(len(parts))
        for j in range(i + 1, len(parts))
        if parts[i] * parts[j] // d
    ]


def main() -> None:
    args = parse_args()
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)
    best: dict[int, dict[str, object]] = {}
    source_meta = []
    for input_path in args.inputs:
        resolved = input_path.resolve()
        source_meta.append({"path": str(resolved), "sha256": sha256(resolved)})
        with _ws.open_input(input_path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                m = int(row["m"])
                candidate: dict[str, object] = {
                    "m": m,
                    "d": int(row["d"]),
                    "l": int(row["l"]),
                    "score": int(row["score"]),
                    "parts": row["parts"],
                    "method": row["method"],
                    "source": input_path.parent.name,
                }
                if m not in best or better(candidate, best[m]):
                    best[m] = candidate

    m_max = max(best)
    missing = [m for m in range(m_max + 1) if m not in best]
    if missing:
        raise SystemExit(f"missing target rows, first values: {missing[:20]}")

    by_m_csv = args.out / "merged_candidates_by_m.csv"
    by_m_jsonl = args.out / "merged_candidates_by_m.jsonl"
    fields = ["m", "cost", "d", "l", "score", "parts", "method", "source"]
    with (
        _ws.output_path(by_m_csv).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(by_m_jsonl).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        for m in range(m_max + 1):
            row = best[m]
            d, l = int(row["d"]), int(row["l"])
            parts = list(map(int, str(row["parts"]).split())) if row["parts"] else []
            cost = l / math.sqrt(d)
            writer.writerow(
                {
                    **{
                        key: row[key]
                        for key in ("m", "d", "l", "score", "parts", "method", "source")
                    },
                    "cost": f"{cost:.15f}",
                }
            )
            json_handle.write(
                json.dumps(
                    {
                        "m": m,
                        "score": int(row["score"]),
                        "cost": cost,
                        "cost_squared": f"{l*l}/{d}",
                        "construction": {"denominator": d, "parts": parts},
                        "method": row["method"],
                        "source": row["source"],
                        "search_scope": "union of listed heuristic runs",
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                + "\n"
            )

    step_csv = args.out / "merged_frontier_steps.csv"
    step_jsonl = args.out / "merged_frontier_states.jsonl"
    step_fields = [
        "range_start",
        "step_m",
        "cost",
        "d",
        "l",
        "score",
        "parts",
        "method",
        "source",
    ]
    step_count = 0
    with (
        _ws.output_path(step_csv).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(step_jsonl).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        writer = csv.DictWriter(csv_handle, fieldnames=step_fields)
        writer.writeheader()
        start = 1
        while start <= m_max:
            row = best[start]
            end = start
            while end < m_max and same_cost(row, best[end + 1]):
                end += 1
            d, l = int(row["d"]), int(row["l"])
            parts = list(map(int, str(row["parts"]).split()))
            cost = l / math.sqrt(d)
            writer.writerow(
                {
                    "range_start": start,
                    "step_m": end,
                    "cost": f"{cost:.15f}",
                    "d": d,
                    "l": l,
                    "score": row["score"],
                    "parts": row["parts"],
                    "method": row["method"],
                    "source": row["source"],
                }
            )
            json_handle.write(
                json.dumps(
                    {
                        "range_start": start,
                        "step_m": end,
                        "score": int(row["score"]),
                        "cost": cost,
                        "cost_squared": f"{l*l}/{d}",
                        "construction": {
                            "denominator": d,
                            "parts": parts,
                            "floor_edges": edges(parts, d),
                        },
                        "method": row["method"],
                        "source": row["source"],
                        "search_scope": {"kind": "merged heuristic runs", "rigorous": False},
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                + "\n"
            )
            step_count += 1
            start = end + 1

    summary = {
        "m_max": m_max,
        "sources": source_meta,
        "frontier_step_count": step_count,
        "comparison": "exact rational comparison of L^2/d; floats are display only",
        "bias_warning": "A union of heuristic upper bounds is still not an exhaustive proof of optimality.",
    }
    _ws.output_path(args.out / "merge_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
