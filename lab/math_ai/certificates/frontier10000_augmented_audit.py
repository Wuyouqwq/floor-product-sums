#!/usr/bin/env python3
"""Targeted alphabet expansion for high-cost d=5 and d=6 tail families.

The global final_v2 alphabet omits numerator 1 for these denominators.  That
can hide inverse-merge witnesses such as ``5^56,1`` at M=7756, which a
split-only closure cannot reach.  This audit adds numerator 1 and exhausts all
count vectors at the same total cost.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from pathlib import Path

from math_ai.certificates.frontier10000_alphabet_audit import audit_row, parse_common

AUGMENTED = {
    5: (5, 4, 3, 2, 1),
    6: (6, 4, 3, 2, 1),
    12: (6, 4, 3, 2),
}


def main() -> None:
    here = Path("research/verify")
    csv_path = here.parent / "frontier" / "merged_m10000" / "final_v2" / "final_frontier_steps.csv"
    with _ws.open_input(csv_path, "r", encoding="utf-8", newline="") as handle:
        rows = [
            r
            for r in csv.DictReader(handle)
            if r["kind"] == "common_denominator" and float(r["cost_decimal"]) > 50
        ]
    base = {
        r["score"]: r
        for r in json.loads(
            _ws.read_text(here / "frontier10000_alphabet_results.json", encoding="utf-8")
        )["records"]
    }
    selected = []
    for row in rows:
        d, _ = parse_common(row)
        if d in AUGMENTED:
            selected.append((row, d))

    records = []
    for index, (row, d) in enumerate(selected, 1):
        result = audit_row(row, {d: AUGMENTED[d]})
        prior = base[result["score"]]
        record = {
            **result,
            "prior_alphabet": prior["candidate_alphabet"],
            "prior_multiplicity_lower_bound": prior["multiplicity_lower_bound"],
            "new_type_count_vs_prior": result["multiplicity_lower_bound"]
            - prior["multiplicity_lower_bound"],
            "scope": "complete count vectors over the explicitly augmented alphabet including numerator 1",
        }
        records.append(record)
        if record["new_type_count_vs_prior"] or record["overrun"]:
            print(
                f"[{index}/{len(selected)}] M={record['score']} prior={record['prior_multiplicity_lower_bound']} "
                f"augmented={record['multiplicity_lower_bound']} max={record['same_cost_alphabet_max_score']}",
                flush=True,
            )
    payload = {
        "metadata": {
            "input_csv": str(csv_path),
            "alphabets": {str(d): list(a) for d, a in AUGMENTED.items()},
            "warning": "targeted finite alphabet expansion, not unrestricted partitions",
        },
        "summary": {
            "record_count": len(records),
            "increased_platform_count": sum(bool(r["new_type_count_vs_prior"]) for r in records),
            "new_type_count": sum(r["new_type_count_vs_prior"] for r in records),
            "overrun_count": sum(bool(r["overrun"]) for r in records),
            "kkt_failure_count": sum(not r["all_exact_types_fixed_graph_kkt"] for r in records),
        },
        "records": records,
    }
    _ws.output_path(here / "frontier10000_augmented_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(here / "frontier10000_augmented_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    changed = [r for r in records if r["new_type_count_vs_prior"] or r["overrun"]]
    lines = [
        "# final_v2 高成本 d=5,6 增广字母表审计",
        "",
        f"- 平台：**{len(records)}**；重数增加：**{sum(bool(r['new_type_count_vs_prior']) for r in records)}**；overrun：**{sum(bool(r['overrun']) for r in records)}**。",
        "- d=5 使用 `[5,4,3,2,1]`；d=6 使用 `[6,4,3,2,1]`。",
        "",
        "| M | d | prior mult | augmented mult | new | max score |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in changed:
        lines.append(
            f"| {r['score']} | {r['denominator']} | {r['prior_multiplicity_lower_bound']} | "
            f"{r['multiplicity_lower_bound']} | {r['new_type_count_vs_prior']} | {r['same_cost_alphabet_max_score']} |"
        )
    lines.extend(["", "全量计数向量和精确KKT证书见JSON/JSONL。", ""])
    _ws.output_path(here / "FRONTIER10000_AUGMENTED.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))
    if payload["summary"]["overrun_count"] or payload["summary"]["kkt_failure_count"]:
        raise SystemExit("augmented audit failure")


if __name__ == "__main__":
    main()
