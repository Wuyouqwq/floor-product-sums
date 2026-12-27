"""Exact-score and regression audit for fixed_n4_fast_candidates output."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import argparse
import csv
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path

ROOT = _ws.project_root()
DEFAULT_INPUT = _ws.data_dir("results") / "fixed_n4_fast_candidates_10000.csv"
DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n4_fast_audit_10000.json"


def exact_candidate(
    description: str, advertised_score: int, precision: int = 80
) -> tuple[int, Decimal]:
    kind, _, tail = description.partition(":")
    fields = {}
    if tail:
        for item in tail.split(":"):
            key, value = item.split("=", 1)
            fields[key] = value
    with localcontext() as context:
        context.prec = precision
        if kind == "common":
            d = int(fields["d"])
            parts = tuple(map(int, fields["q"].split(",")))
            score = sum(parts[i] * parts[j] // d for i in range(4) for j in range(i + 1, 4))
            cost = Decimal(sum(parts)) / Decimal(d).sqrt()
        elif kind == "mixed_2x2":
            a, b = int(fields["a"]), int(fields["b"])
            score = a + b + 4 * math.isqrt(a * b)
            cost = 2 * Decimal(a).sqrt() + 2 * Decimal(b).sqrt()
        elif kind == "same_2x2":
            a, c = int(fields["a"]), int(fields["c"])
            score = a + 4 * c + c * c // a
            cost = 2 * Decimal(a + c) / Decimal(a).sqrt()
        elif kind == "same_3x1":
            a, c = int(fields["a"]), int(fields["c"])
            score = 3 * (a + c)
            cost = Decimal(3 * a + c) / Decimal(a).sqrt()
        elif kind == "symmetric":
            from math_ai.theory.fixed_n4_symmetric_polish import reduced_value

            a, b, e, c = (int(fields[key]) for key in ("a", "b", "e", "c"))
            score = a + 2 * b + 2 * e + c
            cost, _, _, _ = reduced_value(a, b, e, c, precision=precision)
        elif kind == "tight4":
            from math_ai.theory.fixed_n4_tight4 import cost as tight4_cost

            weights = tuple(map(int, fields["w"].split(",")))
            active = tuple(map(int, fields["h"]))
            score = sum(weights)
            cost = tight4_cost(weights, active, precision=precision)
        elif kind == "formula_r0":
            q = int(fields["q"])
            score, cost = 6 * q, 4 * Decimal(q).sqrt()
        elif kind == "formula_r2":
            q = int(fields["q"])
            score, cost = 6 * q + 2, 2 * Decimal(4 * q + 2).sqrt()
        elif kind == "formula_r3":
            q = int(fields["q"])
            score = 6 * q + 3
            cost = Decimal(4 * q + 3) / Decimal(q + 1).sqrt()
        elif kind == "formula_r6":
            q = int(fields["q"])
            score, cost = 6 * q + 6, 4 * Decimal(q + 1).sqrt()
        elif kind == "support3_exact":
            # This fallback is entered after suffixing and explicitly stores the
            # threshold as its construction score.  The exact fixed-n=3 formulas
            # provide exact-score witnesses for every positive M.
            score = advertised_score
            if score == 1:
                cost = Decimal(2)
            elif score == 2:
                cost = 2 * Decimal(2).sqrt()
            else:
                q, residue = divmod(score, 3)
                if residue == 0:
                    cost = 3 * Decimal(q).sqrt()
                elif residue == 1:
                    cost = Decimal(3 * q + 2) / Decimal(q + 1).sqrt()
                else:
                    cost = Decimal(3 * q + 1) / Decimal(q).sqrt()
        else:
            raise ValueError(f"unknown construction kind {kind!r}")
        # Round while the requested local context is still active.  Applying
        # unary ``+`` after leaving this block would silently round the result
        # back to Python's process-wide default precision (normally 28 digits),
        # defeating high-precision identity audits.
        rounded_cost = +cost
    return score, rounded_cost


def load_full_scan() -> dict[int, float]:
    values: dict[int, float] = {}
    for name in ("fixed_n4_scan_30.json", "fixed_n4_scan_31_42.json"):
        path = _ws.data_dir("results") / name
        data = json.loads(_ws.read_text(path, encoding="utf-8"))
        values.update({int(row["M"]): float(row["best_cost"]) for row in data["rows"]})
    return values


def main(input_path: Path = DEFAULT_INPUT, output_path: Path = DEFAULT_OUTPUT) -> None:
    path = input_path
    rows = list(csv.DictReader(_ws.open_input(path, encoding="utf-8", newline="")))
    failures = []
    kinds = Counter()
    previous_cost = Decimal("-Infinity")
    step_residues = Counter()
    step_count = 0
    parsed = []
    for row in rows:
        m = int(row["M"])
        advertised = int(row["construction_score"])
        score, exact_cost = exact_candidate(row["construction"], advertised)
        stored_cost = Decimal(row["cost"])
        kinds[row["construction"].split(":", 1)[0]] += 1
        if score != advertised:
            failures.append(
                {"M": m, "type": "score", "advertised": advertised, "recomputed": score}
            )
        if score < m:
            failures.append({"M": m, "type": "threshold", "score": score})
        if abs(exact_cost - stored_cost) > Decimal("2e-17"):
            failures.append(
                {"M": m, "type": "cost", "stored": str(stored_cost), "exact": str(exact_cost)}
            )
        if stored_cost + Decimal("1e-17") < previous_cost:
            failures.append(
                {
                    "M": m,
                    "type": "nonmonotone",
                    "previous": str(previous_cost),
                    "current": str(stored_cost),
                }
            )
        previous_cost = stored_cost
        parsed.append((m, stored_cost))

    for (m, cost), (_, next_cost) in zip(parsed, parsed[1:]):
        if cost + Decimal("1e-17") < next_cost:
            step_count += 1
            step_residues[m % 6] += 1

    full_scan = load_full_scan()
    regression = []
    by_m = {int(row["M"]): Decimal(row["cost"]) for row in rows}
    for m, expected in full_scan.items():
        if m == 0:
            continue
        delta = float(by_m[m]) - expected
        if abs(delta) > 2e-9:
            regression.append({"M": m, "delta": delta})

    result = {
        "input": str(path),
        "rows": len(rows),
        "all_exact_checks_pass": not failures,
        "failures": failures[:100],
        "construction_kind_counts": dict(kinds),
        "full_graph_regression_through_42_mismatches": regression,
        "candidate_actual_step_count_below_right_boundary": step_count,
        "candidate_step_residues_mod_6": dict(step_residues),
        "observed_platform_pattern": "Every M not congruent to 5 mod 6 is a candidate actual step through 9999; residue 5 shares the residue-0 successor cost.",
        "status": "candidate discovery audit, not a global lower-bound proof beyond the full graph range",
    }
    _ws.output_path(output_path).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    main(args.input, args.output)
