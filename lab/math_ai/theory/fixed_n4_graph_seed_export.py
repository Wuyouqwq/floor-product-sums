"""Export exact positive six-edge seeds from a fixed-n=4 candidate table."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from pathlib import Path

from math_ai.theory.fixed_n4_fast_audit import exact_candidate
from math_ai.theory.fixed_n4_graph_local_search import weights_from_description


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    rows = list(csv.DictReader(_ws.open_input(args.input, encoding="utf-8", newline="")))
    exported = []
    skipped = []
    for row in rows:
        m = int(row["M"])
        if m % 6 != 4:
            continue
        weights = weights_from_description(row["construction"])
        if weights is None or min(weights) <= 0:
            skipped.append((m, row["construction"]))
            continue
        score, cost = exact_candidate(
            row["construction"], int(row["construction_score"]), precision=100
        )
        if sum(weights) != score:
            raise ArithmeticError(f"edge sum mismatch at M={m}")
        exported.append((m, *weights, format(cost, ".30g")))

    with _ws.output_path(args.output).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("M", "w01", "w02", "w03", "w12", "w13", "w23", "cost"))
        writer.writerows(exported)
    print(
        {
            "input": str(args.input),
            "output": str(args.output),
            "exported": len(exported),
            "skipped": skipped,
        }
    )


if __name__ == "__main__":
    main()
