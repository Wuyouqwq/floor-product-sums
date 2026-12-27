#!/usr/bin/env python3
"""Search and merge a two-square-class plus one-tail construction family.

Family:
    (sqrt(p))^a, (sqrt(q))^b, [k/sqrt(p)]

The floor score is computed with integers only.  Costs are sums of quadratic
radicals and are compared with Decimal square roots at configurable precision.
This is deliberately a conjecture generator, not an exact algebraic-number
ordering proof.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path


@dataclass(frozen=True)
class MixedCandidate:
    p: int
    q: int
    a: int
    b: int
    k: int
    score: int
    cost: Decimal

    @property
    def key(self) -> tuple[object, ...]:
        return ("mixed", self.p, self.q, self.a, self.b, self.k)

    @property
    def expression(self) -> str:
        p_coeff = f"{self.a}" if self.k == 0 else f"{self.a}+{self.k}/{self.p}"
        return f"({p_coeff})*sqrt({self.p})+{self.b}*sqrt({self.q})"


def squarefree(n: int) -> bool:
    return all(n % (p * p) for p in range(2, math.isqrt(n) + 1))


def floor_k_sqrt_ratio(k: int, q: int, p: int) -> int:
    # floor(k*sqrt(q/p)), decided by z^2*p <= k^2*q.
    target = k * k * q
    z = math.isqrt(target // p)
    while (z + 1) * (z + 1) * p <= target:
        z += 1
    while z * z * p > target:
        z -= 1
    return z


def score_candidate(p: int, q: int, a: int, b: int, k: int) -> int:
    score = p * a * (a - 1) // 2
    score += q * b * (b - 1) // 2
    score += math.isqrt(p * q) * a * b
    if k:
        score += k * a
        score += floor_k_sqrt_ratio(k, q, p) * b
    return score


def better_mixed(a: MixedCandidate, b: MixedCandidate | None) -> bool:
    return b is None or a.cost < b.cost or (a.cost == b.cost and a.key < b.key)


def search_family(
    m_max: int,
    cost_max: Decimal,
    p_max: int,
    tail_coordinate_max: Decimal,
    selected_pairs: set[tuple[int, int]] | None = None,
) -> tuple[list[MixedCandidate | None], int, int, dict[str, int]]:
    radicals = [n for n in range(1, p_max + 1) if squarefree(n)]
    best_reach: list[MixedCandidate | None] = [None] * (m_max + 1)
    scored = 0
    minority_pruned = 0
    minority_bounds: dict[str, int] = {}
    roots = {n: Decimal(n).sqrt() for n in radicals}
    for p in radicals:
        root_p = roots[p]
        max_k = min(
            p - 1, int((tail_coordinate_max * root_p).to_integral_value(rounding="ROUND_FLOOR"))
        )
        for q in radicals:
            if p == q:
                continue
            if selected_pairs is not None and (p, q) not in selected_pairs:
                continue
            root_q = roots[q]
            delta = root_p * root_q - Decimal(math.isqrt(p * q))
            # For the pure two-class family, comparison with the d=1
            # triangular fallback gives the rigorous constant bound
            # min(a,b) <= 3(sqrt(p)+sqrt(q))/(2*{sqrt(pq)}).  High precision
            # Decimal is used only to turn that positive constant into a safe
            # integer loop cap; a +1 guard prevents a rounding exclusion.
            minority_bound = (
                int(
                    (Decimal(3) * (root_p + root_q) / (Decimal(2) * delta)).to_integral_value(
                        rounding="ROUND_FLOOR"
                    )
                )
                + 1
            )
            minority_bounds[f"{p}:{q}"] = minority_bound
            for k in range(0, max_k + 1):
                tail_cost = Decimal(k) / root_p
                if tail_cost >= cost_max:
                    continue
                max_a = int(
                    ((cost_max - tail_cost) / root_p).to_integral_value(rounding="ROUND_FLOOR")
                )
                for a in range(1, max_a + 1):
                    remaining = cost_max - tail_cost - Decimal(a) * root_p
                    max_b = int((remaining / root_q).to_integral_value(rounding="ROUND_FLOOR"))
                    for b in range(1, max_b + 1):
                        if k == 0 and min(a, b) > minority_bound:
                            minority_pruned += 1
                            continue
                        if a + b + (1 if k else 0) > int(cost_max):
                            continue
                        score = score_candidate(p, q, a, b, k)
                        if score <= 0:
                            continue
                        scored += 1
                        cost = Decimal(a) * root_p + Decimal(b) * root_q + tail_cost
                        candidate = MixedCandidate(p, q, a, b, k, score, cost)
                        reach = min(score, m_max)
                        if better_mixed(candidate, best_reach[reach]):
                            best_reach[reach] = candidate

    best_by_m: list[MixedCandidate | None] = [None] * (m_max + 1)
    current: MixedCandidate | None = None
    for m in range(m_max, 0, -1):
        if better_mixed(best_reach[m], current) if best_reach[m] is not None else False:
            current = best_reach[m]
        best_by_m[m] = current
    return best_by_m, scored, minority_pruned, minority_bounds


def mixed_json(candidate: MixedCandidate) -> dict[str, object]:
    p, q, a, b, k = candidate.p, candidate.q, candidate.a, candidate.b, candidate.k
    types: list[dict[str, object]] = [
        {"multiplicity": a, "coordinate": {"kind": "sqrt", "radicand": p}},
        {"multiplicity": b, "coordinate": {"kind": "sqrt", "radicand": q}},
    ]
    if k:
        types.append(
            {
                "multiplicity": 1,
                "coordinate": {"kind": "rational_over_sqrt", "numerator": k, "radicand": p},
            }
        )
    weights = [
        [0, 0, p],
        [1, 1, q],
        [0, 1, math.isqrt(p * q)],
    ]
    if k:
        weights.extend([[0, 2, k], [1, 2, floor_k_sqrt_ratio(k, q, p)]])
    return {
        "kind": "mixed_radical_types",
        "types": types,
        "type_floor_weights": weights,
        "cost_terms": [
            {"coefficient_numerator": a * p + k, "coefficient_denominator": p, "radicand": p},
            {"coefficient_numerator": b, "coefficient_denominator": 1, "radicand": q},
        ],
    }


def load_common(path: Path) -> dict[int, dict[str, object]]:
    rows: dict[int, dict[str, object]] = {}
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            m, d, l = int(row["m"]), int(row["d"]), int(row["l"])
            rows[m] = {
                "m": m,
                "score": int(row["score"]),
                "cost": Decimal(l) / Decimal(d).sqrt(),
                "key": ("grid", d, l, row["parts"]),
                "kind": "common_denominator",
                "expression": f"{l}/sqrt({d})",
                "construction": {
                    "kind": "common_denominator",
                    "denominator": d,
                    "parts": list(map(int, row["parts"].split())) if row["parts"] else [],
                },
                "method": row["method"],
                "source": row.get("source", path.parent.name),
            }
    return rows


def load_external(paths: list[Path], m_max: int) -> tuple[list[dict[str, object] | None], int]:
    best_reach: list[dict[str, object] | None] = [None] * (m_max + 1)
    loaded = 0
    for path in paths:
        with _ws.open_input(path, encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                raw = json.loads(line)
                score = int(raw["score"])
                cost = Decimal(str(raw["cost_decimal"]))
                candidate: dict[str, object] = {
                    "score": score,
                    "cost": cost,
                    "key": ("external", str(path.resolve()), loaded),
                    "kind": raw.get("construction", {}).get("kind", "external_radical"),
                    "expression": raw["cost_expression"],
                    "construction": raw["construction"],
                    "method": raw.get("method", "external_candidate"),
                    "source": raw.get("source", path.name),
                }
                reach = min(score, m_max)
                current = best_reach[reach]
                if current is None or cost < current["cost"]:
                    best_reach[reach] = candidate
                loaded += 1
    best_by_m: list[dict[str, object] | None] = [None] * (m_max + 1)
    current = None
    for m in range(m_max, 0, -1):
        candidate = best_reach[m]
        if candidate is not None and (current is None or candidate["cost"] < current["cost"]):
            current = candidate
        best_by_m[m] = current
    return best_by_m, loaded


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--common", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--m-max", type=int, default=10_000)
    parser.add_argument("--cost-max", type=Decimal, default=Decimal(142))
    parser.add_argument("--p-max", type=int, default=30)
    parser.add_argument("--tail-coordinate-max", type=Decimal, default=Decimal(2))
    parser.add_argument("--precision", type=int, default=80)
    parser.add_argument("--external", type=Path, action="append", default=[])
    parser.add_argument(
        "--pairs",
        help="optional comma-separated ordered radical pairs, e.g. 2:5,5:2",
    )
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)

    common = load_common(args.common)
    selected_pairs = None
    if args.pairs:
        selected_pairs = {tuple(map(int, item.split(":"))) for item in args.pairs.split(",")}
        if any(len(pair) != 2 for pair in selected_pairs):
            raise SystemExit("each --pairs entry must have form p:q")
    family, scored, minority_pruned, minority_bounds = search_family(
        args.m_max,
        args.cost_max,
        args.p_max,
        args.tail_coordinate_max,
        selected_pairs,
    )
    external, external_loaded = load_external(args.external, args.m_max)
    final: dict[int, dict[str, object]] = {}
    family_wins = 0
    external_wins = 0
    for m in range(args.m_max + 1):
        base = common[m]
        candidate = family[m] if m else None
        if candidate is not None and candidate.cost < base["cost"]:
            family_wins += 1
            final[m] = {
                "m": m,
                "score": candidate.score,
                "cost": candidate.cost,
                "key": candidate.key,
                "kind": "mixed_radical",
                "expression": candidate.expression,
                "construction": mixed_json(candidate),
                "method": "mixed_radical_family_exact_score",
                "source": "mixed_radical_search",
            }
        else:
            final[m] = base
        extra = external[m] if m else None
        if extra is not None and extra["cost"] < final[m]["cost"]:
            external_wins += 1
            final[m] = {"m": m, **extra}

    csv_path = args.out / "final_candidates_by_m.csv"
    jsonl_path = args.out / "final_candidates_by_m.jsonl"
    with (
        _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        fields = [
            "m",
            "cost_decimal",
            "score",
            "kind",
            "cost_expression",
            "method",
            "source",
            "construction_json",
        ]
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        for m in range(args.m_max + 1):
            row = final[m]
            construction_text = json.dumps(
                row["construction"], ensure_ascii=False, separators=(",", ":")
            )
            writer.writerow(
                {
                    "m": m,
                    "cost_decimal": format(row["cost"], "f"),
                    "score": row["score"],
                    "kind": row["kind"],
                    "cost_expression": row["expression"],
                    "method": row["method"],
                    "source": row["source"],
                    "construction_json": construction_text,
                }
            )
            json_handle.write(
                json.dumps(
                    {
                        "m": m,
                        "score": row["score"],
                        "cost_decimal": format(row["cost"], "f"),
                        "cost_expression": row["expression"],
                        "construction": row["construction"],
                        "method": row["method"],
                        "source": row["source"],
                        "comparison_precision_digits": args.precision,
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                + "\n"
            )

    steps_csv = args.out / "final_frontier_steps.csv"
    steps_jsonl = args.out / "final_frontier_states.jsonl"
    with (
        _ws.output_path(steps_csv).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(steps_jsonl).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        fields = [
            "range_start",
            "range_end_observed",
            "candidate_score",
            "cost_decimal",
            "kind",
            "cost_expression",
            "method",
            "source",
            "construction_json",
        ]
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        start = 1
        step_count = 0
        while start <= args.m_max:
            row = final[start]
            end = start
            while end < args.m_max and final[end + 1]["key"] == row["key"]:
                end += 1
            payload = {
                "range_start": start,
                "range_end_observed": end,
                "candidate_score": row["score"],
                "cost_decimal": format(row["cost"], "f"),
                "cost_expression": row["expression"],
                "construction": row["construction"],
                "kind": row["kind"],
                "method": row["method"],
                "source": row["source"],
                "comparison_precision_digits": args.precision,
            }
            writer.writerow(
                {
                    key: (
                        json.dumps(
                            payload["construction"], ensure_ascii=False, separators=(",", ":")
                        )
                        if key == "construction_json"
                        else payload[key]
                    )
                    for key in fields
                }
            )
            json_handle.write(json.dumps(payload, ensure_ascii=False, separators=(",", ":")) + "\n")
            start = end + 1
            step_count += 1

    summary = {
        "m_max": args.m_max,
        "cost_max": str(args.cost_max),
        "p_max_squarefree": args.p_max,
        "tail_coordinate_max": str(args.tail_coordinate_max),
        "comparison_precision_digits": args.precision,
        "mixed_family_states_scored": scored,
        "pure_two_class_states_pruned_by_strict_minority_bound": minority_pruned,
        "pure_two_class_minority_bounds_with_one_integer_guard": minority_bounds,
        "selected_ordered_pairs": sorted(selected_pairs) if selected_pairs is not None else "all",
        "target_rows_improved_over_common_grid": family_wins,
        "external_candidates_loaded": external_loaded,
        "target_rows_won_by_external_candidates": external_wins,
        "final_frontier_step_count": step_count,
        "family": "(sqrt(p))^a, (sqrt(q))^b, optional k/sqrt(p)",
        "warning": "Scores are exact integers; mixed-radical cost ordering uses high-precision Decimal approximations, not exact algebraic sign certificates.",
    }
    _ws.output_path(args.out / "mixed_radical_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
