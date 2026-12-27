"""Classify how fixed-grid top holes are filled in the M<=10^8 envelope."""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows, iter_jsonl_rows

ROOT = Path("research")
CATALOG = (
    ROOT / "frontier" / "merged_m100000000" / "final_compact" / "stats" / "platform_catalog.csv"
)
STATES = (
    ROOT
    / "frontier"
    / "merged_m100000000"
    / "final_compact"
    / "final_frontier_states_compact.jsonl"
)


def family_from_construction(row: dict[str, object]) -> tuple[str, int] | None:
    values: dict[tuple[str, int | None, int | None], int] = {}
    for item in row["construction"]["types"]:  # type: ignore[index]
        coordinate = item["coordinate"]
        key = (
            coordinate["kind"],
            coordinate.get("radicand"),
            coordinate.get("numerator"),
        )
        values[key] = int(item["multiplicity"])
    r5 = values.get(("sqrt", 5, None), 0)
    s = values.get(("sqrt", 2, None), 0)
    tail = values.get(("rational_over_sqrt", 5, 2), 0)
    family = {(5, 0): "A5", (6, 0): "A6", (3, 1): "X3", (4, 1): "X4"}.get((r5, tail))
    return (family, s) if family else None


def main() -> None:
    catalog = list(
        iter_csv_rows(
            CATALOG,
            required_fields=("candidate_score", "family", "alphabet", "cost_expression"),
        )
    )
    by_score = {int(row["candidate_score"]): row for row in catalog}

    observed: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in iter_jsonl_rows(STATES):
        if row["kind"] != "mixed_radical_types":
            continue
        classified = family_from_construction(row)
        if classified is None:
            continue
        family, s = classified
        score = int(row["candidate_score"])
        prior = by_score.get(int(row["range_start"]) - 1)
        observed[family].append(
            {
                "s": s,
                "score": score,
                "range_start": int(row["range_start"]),
                "range_end": int(row["range_end"]),
                "platform_length": int(row["range_end"]) - int(row["range_start"]) + 1,
                "predecessor_score": int(prior["candidate_score"]) if prior else None,
                "predecessor_family": prior["family"] if prior else None,
                "predecessor_alphabet": prior["alphabet"] if prior else None,
                "predecessor_expression": prior["cost_expression"] if prior else None,
            }
        )

    summary: dict[str, object] = {}
    for family in ("A5", "A6", "X3", "X4"):
        rows = observed[family]
        summary[family] = {
            "visible_count": len(rows),
            "platform_length_distribution": dict(
                sorted(Counter(row["platform_length"] for row in rows).items())
            ),
            "predecessor_distribution": {
                f"{key[0]}|{key[1]}": count
                for key, count in Counter(
                    (row["predecessor_family"], row["predecessor_alphabet"]) for row in rows
                ).most_common()
            },
            "first_10": rows[:10],
            "last_5": rows[-5:],
        }

    output = {
        "scope": "recurrent A5/A6/X3/X4 states visible in M<=1e8 compact candidate frontier",
        "observed": summary,
        "exact_predecessor_relations": {
            "A5": {
                "score": "S_A5(s)=s^2+14s+50",
                "predecessor": "d=2,q=2s+15",
                "predecessor_score": "(s+7)^2=S_A5(s)-1",
                "cost_order": "(2s+15)/sqrt(2) < 5sqrt(5)+s sqrt(2)",
                "effect": "the fixed-grid missing top-minus-one score is filled before A5",
            },
            "X3": {
                "score": "S_X3(s)=s^2+9s+21",
                "predecessor": "d=2,q=2s+10",
                "predecessor_score": "(s+5)(s+4)=S_X3(s)-1",
                "cost_order": "(2s+10)/sqrt(2) < 3sqrt(5)+s sqrt(2)+2/sqrt(5)",
                "effect": "the fixed-grid missing top-minus-one score is filled before X3",
            },
            "X4": {
                "score": "S_X4(s)=s^2+12s+38",
                "predecessor": "A5(s-1)",
                "predecessor_score": "S_A5(s-1)=S_X4(s)-1",
                "cost_order": "T_A5(s-1)<T_X4(s)",
                "effect": "the fixed-grid missing top-minus-one score is filled before X4",
            },
            "A6": {
                "score": "S_A6(s)=s^2+17s+75",
                "predecessor": "X3(s+4)",
                "predecessor_score": "S_X3(s+4)=S_A6(s)-2",
                "cost_gap": "T_A6(s)-T_X3(s+4)=3sqrt(5)-4sqrt(2)-2/sqrt(5)>0",
                "effect": (
                    "no algebraic predecessor supplies S_A6(s)-1; every observed "
                    "A6 event after s=6 is therefore a length-two candidate platform"
                ),
            },
        },
        "interpretation": (
            "All four families have an internal fixed-grid top hole, but only A6 exposes it "
            "on the recorded global candidate envelope. A5, X3 and X4 have exact cheaper "
            "predecessors which fill their missing score."
        ),
        "warning": "The observed frontier classification is candidate evidence, not global optimality.",
    }
    out = ROOT / "patterns" / "mixed_family_predecessors_m100m.json"
    _ws.output_path(out).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            {"observed": summary, "relations": output["exact_predecessor_relations"]},
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
