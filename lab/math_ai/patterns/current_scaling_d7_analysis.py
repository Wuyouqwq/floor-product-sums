"""Summarize current platform scaling and the corrected d=7 branch."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
import math
from collections import Counter
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows, iter_jsonl_rows

ROOT = Path("research")
FRONTIER = ROOT / "frontier"
PATTERNS = ROOT / "patterns"


def main() -> None:
    scaling: list[dict[str, object]] = []
    for m in (1_000_000, 10_000_000, 100_000_000):
        folder = FRONTIER / f"merged_m{m}" / "final_compact"
        summary = json.loads(_ws.read_text(folder / "summary.json", encoding="utf-8"))
        stats = json.loads(_ws.read_text(folder / "stats" / "stats.json", encoding="utf-8"))
        total = int(summary["frontier_platform_count"])
        common = int(summary["platforms_by_kind"]["common_denominator_levels"])
        mixed = int(summary["platforms_by_kind"]["mixed_radical_types"])
        d7 = int(stats["platforms_by_family"]["common_d7"])
        scaling.append(
            {
                "M": m,
                "total": total,
                "total_over_sqrt_M": total / math.sqrt(m),
                "common": common,
                "common_over_sqrt_M": common / math.sqrt(m),
                "mixed": mixed,
                "mixed_over_sqrt_M": mixed / math.sqrt(m),
                "d7": d7,
                "d7_over_sqrt_M": d7 / math.sqrt(m),
            }
        )

    d7_single_path = PATTERNS / "d7_survival_t15000.csv"
    single = {
        int(row["q"]): row for row in iter_csv_rows(d7_single_path, required_fields=("q", "score"))
    }

    state_path = (
        FRONTIER / "merged_m100000000" / "final_compact" / "final_frontier_states_compact.jsonl"
    )
    d7_rows: list[dict[str, object]] = []
    for row in iter_jsonl_rows(state_path):
        construction = row.get("construction", {})
        if construction.get("denominator") != 7:
            continue
        q = int(str(row["cost_expression"]).split("/")[0])
        prior = single[q]
        levels = construction["levels"]
        d7_rows.append(
            {
                "q": q,
                "range_start": int(row["range_start"]),
                "score": int(row["candidate_score"]),
                "single_tail_score": int(prior["score"]),
                "tail_improvement": int(row["candidate_score"]) - int(prior["score"]),
                "alphabet": ",".join(str(item["part"]) for item in levels),
                "tail_count": sum(
                    int(item["multiplicity"]) for item in levels if int(item["part"]) != 7
                ),
                "levels": levels,
            }
        )

    if len(d7_rows) != 70:
        raise AssertionError("unexpected d=7 platform count at M<=1e8")
    if any(row["q"] not in single for row in d7_rows):
        raise AssertionError("compact d=7 q not present in single-tail event sequence")

    out_csv = PATTERNS / "d7_corrected_platforms_m100m.csv"
    with _ws.output_path(out_csv).open("w", newline="", encoding="utf-8") as handle:
        fields = (
            "q",
            "range_start",
            "score",
            "single_tail_score",
            "tail_improvement",
            "alphabet",
            "tail_count",
            "levels",
        )
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in d7_rows:
            item = dict(row)
            item["levels"] = json.dumps(item["levels"], separators=(",", ":"))
            writer.writerow(item)

    expected_d7_constant = 0.0073557217560989855
    output = {
        "candidate_platform_scaling": scaling,
        "revised_empirical_total_constant": {
            "M_1e6": scaling[0]["total_over_sqrt_M"],
            "M_1e7": scaling[1]["total_over_sqrt_M"],
            "M_1e8": scaling[2]["total_over_sqrt_M"],
            "observation": (
                "The previous 5.258-scale estimate is corrected to about 5.254; "
                "the last two checkpoints are 5.25444 and 5.25400."
            ),
        },
        "d7": {
            "compact_platform_count_M_le_1e8": len(d7_rows),
            "all_q_match_single_tail_event_sequence": True,
            "tail_improvement_distribution": dict(
                sorted(Counter(int(row["tail_improvement"]) for row in d7_rows).items())
            ),
            "alphabet_distribution": dict(
                sorted(Counter(str(row["alphabet"]) for row in d7_rows).items())
            ),
            "maximum_tail_count": max(int(row["tail_count"]) for row in d7_rows),
            "six_backbone_d7_limit_per_sqrt_M": expected_d7_constant,
            "observed_count_at_1e8": len(d7_rows),
            "asymptotic_prediction_at_1e8": expected_d7_constant * 10_000,
            "interpretation": (
                "The richer d=7 tails shift every observed single-tail score upward "
                "by one or two, but introduce no new q-event through M=1e8. Thus the "
                "earlier d=7 density law survives while finite platform endpoints need correction."
            ),
        },
        "warnings": [
            "All scaling constants except the six-backbone contribution are empirical candidate-frontier values.",
            "Matching through M=1e8 is not a proof that richer d=7 tails never create new q-events later.",
        ],
    }
    out_json = PATTERNS / "current_scaling_d7_analysis.json"
    _ws.output_path(out_json).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
