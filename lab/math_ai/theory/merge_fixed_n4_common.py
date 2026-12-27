"""Merge a wider common-denominator scan into a fixed-n=4 threshold table."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate


def common_cost(row: dict[str, str], precision: int = 80) -> Decimal:
    with localcontext() as context:
        context.prec = precision
        total = sum(int(row[f"q{i}"]) for i in range(4))
        return Decimal(total) / Decimal(int(row["d"])).sqrt()


def description(row: dict[str, str]) -> str:
    return "common:d={}:q={},{},{},{}".format(row["d"], row["q0"], row["q1"], row["q2"], row["q3"])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("common", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with _ws.open_input(args.baseline, encoding="utf-8", newline="") as stream:
        baseline = list(csv.DictReader(stream))
    with _ws.open_input(args.common, encoding="utf-8", newline="") as stream:
        common_rows = list(csv.DictReader(stream))

    m_max = len(baseline)
    exact_common: dict[int, tuple[Decimal, dict[str, str]]] = {}
    for row in common_rows:
        score = int(row["score"])
        cost = common_cost(row)
        current = exact_common.get(score)
        if current is None or cost < current[0]:
            exact_common[score] = (cost, row)

    suffix: dict[int, tuple[Decimal, dict[str, str], int] | None] = {}
    current: tuple[Decimal, dict[str, str], int] | None = None
    for score in range(max(exact_common, default=m_max), 0, -1):
        candidate = exact_common.get(score)
        if candidate is not None and (current is None or candidate[0] < current[0]):
            current = (candidate[0], candidate[1], score)
        if score <= m_max:
            suffix[score] = current

    merged = []
    replacements = []
    for row in baseline:
        m = int(row["M"])
        advertised = int(row["construction_score"])
        _, baseline_cost = exact_candidate(row["construction"], advertised)
        candidate = suffix.get(m)
        comparison_tolerance = Decimal("1e-50") * max(Decimal(1), abs(baseline_cost))
        if candidate is not None and candidate[0] + comparison_tolerance < baseline_cost:
            cost, common_row, score = candidate
            new_row = {
                "M": str(m),
                "cost": format(cost, ".21g"),
                "construction": description(common_row),
                "construction_score": str(score),
            }
            replacements.append(
                {
                    "M": m,
                    "residue_mod_6": m % 6,
                    "old": row["construction"],
                    "new": new_row["construction"],
                    "delta": str(baseline_cost - cost),
                }
            )
            merged.append(new_row)
        else:
            merged.append(row)

    _ws.output_path(args.output.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=("M", "cost", "construction", "construction_score")
        )
        writer.writeheader()
        writer.writerows(merged)

    summary = {
        "baseline": str(args.baseline),
        "common": str(args.common),
        "output": str(args.output),
        "rows": len(merged),
        "replacement_count": len(replacements),
        "replacement_residues_mod_6": dict(Counter(item["residue_mod_6"] for item in replacements)),
        "largest_replacements": sorted(
            replacements, key=lambda item: Decimal(item["delta"]), reverse=True
        )[:20],
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
