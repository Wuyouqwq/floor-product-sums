from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import csv
import json
from decimal import Decimal
from pathlib import Path

RESULTS = _ws.data_dir("results")


def load_costs(path: Path) -> list[Decimal]:
    rows: dict[int, Decimal] = {0: Decimal(0)}
    with _ws.open_input(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows[int(row["M"])] = Decimal(row["cost"])
    return [rows[m] for m in range(max(rows) + 1)]


def audit(path: Path, n: int) -> dict[str, object]:
    costs = load_costs(path)
    steps = [m for m in range(len(costs) - 1) if costs[m] < costs[m + 1]]
    gaps = [b - a for a, b in zip(steps, steps[1:])]
    d = n - 1 if n % 2 == 0 else (n - 1) // 2
    multiples_missing = [m for m in range(d, len(costs) - 1, d) if m not in set(steps)]
    return {
        "n": n,
        "max_M_with_successor": len(costs) - 2,
        "actual_step_count_including_zero": len(steps),
        "observed_density": len(steps) / (len(costs) - 1),
        "d_n": d,
        "max_observed_consecutive_step_gap": max(gaps, default=0),
        "multiples_of_d_missing": multiples_missing,
        "all_d_multiples_visible": not multiples_missing,
        "role": "candidate-table regression only; the density/platform theorem is analytic",
    }


def main() -> None:
    result = {
        "n4": audit(RESULTS / "fixed_n4_fast_candidates_10000.csv", 4),
        "n5": audit(RESULTS / "fixed_n5_candidates_m1000_d4000_k28.csv", 5),
    }
    out = RESULTS / "fixed_n_step_density_audit.json"
    write_json(out, result, indent=2, ensure_ascii=False, trailing_newline=True)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
