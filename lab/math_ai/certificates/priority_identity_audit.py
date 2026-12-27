#!/usr/bin/env python3
"""Alternative-construction evidence for the narrow final_v2 adjacencies."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.frontier10000_alphabet_audit import audit_row, parse_common
from math_ai.certificates.frontier10000_split_audit import parse_canonical, vector_record
from math_ai.certificates.split_closure import closure

TARGETS = (469, 477, 1036, 1056, 1926, 1936, 7751, 7756)


def main() -> None:
    here = Path("research/verify")
    csv_path = here.parent / "frontier" / "merged_m10000" / "final_v2" / "final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    common = [r for r in rows if r["kind"] == "common_denominator"]
    by_m = {int(r["candidate_score"]): r for r in common}
    alphabets_raw: dict[int, set[int]] = defaultdict(set)
    for row in common:
        d, parts = parse_common(row)
        alphabets_raw[d].update(parts)
    alphabets = {d: tuple(sorted(a, reverse=True)) for d, a in alphabets_raw.items()}

    adjacency = json.loads(
        _ws.read_text(here / "frontier10000_adjacency_results.json", encoding="utf-8")
    )
    pair_map = {(r["left_score"], r["right_score"]): r for r in adjacency["priority_pairs"]}
    records = []
    for M in TARGETS:
        alphabet = audit_row(by_m[M], alphabets)
        grouped = defaultdict(set)
        for construction in alphabet["canonical_constructions"]:
            s, coeffs = parse_canonical(construction)
            grouped[s].add(coeffs)
        s, seeds = next(iter(grouped.items()))
        found, truncated = closure(seeds, s, 16, max(map(len, seeds)) + 2, 5000)
        new = found - seeds
        checkpoint = here / "frontier10000_lowcost_parts" / f"M{M}.json"
        full_grid = None
        if _ws.data_is_file(checkpoint):
            raw = json.loads(_ws.read_text(checkpoint, encoding="utf-8"))
            full_grid = {
                "multiplicity_lower_bound": raw["multiplicity_lower_bound"],
                "same_cost_max_score": raw["same_cost_max_score"],
                "overrun": raw["overrun"],
                "all_fixed_graph_kkt": raw["all_fixed_graph_kkt"],
                "scaled_total_limit": raw["scaled_total_limit"],
                "grids": raw["grids"],
                "evidence_scope": raw["evidence_scope"],
            }
        records.append(
            {
                "score": M,
                "cost_key": alphabet["cost_key"],
                "cost_expression": alphabet["cost_expression"],
                "alphabet": alphabet["candidate_alphabet"],
                "alphabet_multiplicity_lower_bound": alphabet["multiplicity_lower_bound"],
                "alphabet_same_cost_max_score": alphabet["same_cost_alphabet_max_score"],
                "alphabet_overrun": alphabet["overrun"],
                "split_new_count": len(new),
                "alphabet_plus_split_multiplicity_lower_bound": len(found),
                "split_truncated": truncated,
                "new_split_constructions": [vector_record(s, v) for v in sorted(new, reverse=True)],
                "full_partition_grid_evidence": full_grid,
                "scope": "global-by-denominator final_v2 alphabet plus local same-radical rational split closure; full grid field when checkpoint exists",
            }
        )

    lines = [
        "# 身份敏感相邻平台的替代构造扫描",
        "",
        "| M | alphabet mult | +split mult | full-grid mult | same-cost max | overrun |",
        "|---:|---:|---:|---:|---:|---|",
    ]
    for r in records:
        full = r["full_partition_grid_evidence"]
        lines.append(
            f"| {r['score']} | {r['alphabet_multiplicity_lower_bound']} | "
            f"{r['alphabet_plus_split_multiplicity_lower_bound']} | "
            f"{full['multiplicity_lower_bound'] if full else 'pending'} | "
            f"{full['same_cost_max_score'] if full else r['alphabet_same_cost_max_score']} | "
            f"{full['overrun'] if full else r['alphabet_overrun']} |"
        )
    lines.extend(["", "相邻精确平方差：", ""])
    for pair in ((469, 477), (1036, 1056), (1926, 1936), (7751, 7756)):
        p = pair_map[pair]
        gap = p["squared_gap"]
        lines.append(
            f"- {pair[0]}→{pair[1]}: `{gap['numerator']}/{gap['denominator']}`；cost gap `{p['cost_gap_decimal']}`。"
        )
    lines.extend(
        [
            "",
            "> alphabet/+split 是有限范围下界；full-grid 字段才是在所列整数网格和等价缩放内的完整枚举。",
            "",
        ]
    )
    payload = {
        "metadata": {
            "targets": list(TARGETS),
            "split_max_piece_denominator": 16,
            "split_support_extra": 2,
        },
        "records": records,
        "priority_pairs": [
            pair_map[p] for p in ((469, 477), (1036, 1056), (1926, 1936), (7751, 7756))
        ],
    }
    _ws.output_path(here / "priority_identity_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(here / "priority_identity_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(here / "PRIORITY_IDENTITY.md").write_text("\n".join(lines), encoding="utf-8")
    print(
        json.dumps(
            {
                "records": len(records),
                "full_grid_available": sum(
                    r["full_partition_grid_evidence"] is not None for r in records
                ),
                "overrun": sum(r["alphabet_overrun"] for r in records),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
