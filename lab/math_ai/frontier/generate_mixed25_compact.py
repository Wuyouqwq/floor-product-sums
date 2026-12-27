#!/usr/bin/env python3
"""Generate a compact exact (sqrt(5),sqrt(2),one-tail) candidate stream.

Pure two-class states use the rigorous constant minority bound.  One-tail
states use a declared configurable minority cap and are therefore heuristic.
Only cost-sorted score records are emitted, which is sufficient for later
threshold-envelope merging.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
import math
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path


@dataclass(frozen=True)
class Candidate:
    p: int
    q: int
    r: int
    s: int
    k: int
    score: int
    cost: Decimal

    @property
    def key(self) -> tuple[int, int, int, int, int]:
        return self.p, self.q, self.r, self.s, self.k


def floor_k_sqrt_ratio(k: int, q: int, p: int) -> int:
    target = k * k * q
    z = math.isqrt(target // p)
    while (z + 1) ** 2 * p <= target:
        z += 1
    return z


def construction(candidate: Candidate) -> dict[str, object]:
    types = [
        {"multiplicity": candidate.r, "coordinate": {"kind": "sqrt", "radicand": candidate.p}},
        {"multiplicity": candidate.s, "coordinate": {"kind": "sqrt", "radicand": candidate.q}},
    ]
    weights = [
        [0, 0, candidate.p],
        [1, 1, candidate.q],
        [0, 1, math.isqrt(candidate.p * candidate.q)],
    ]
    if candidate.k:
        types.append(
            {
                "multiplicity": 1,
                "coordinate": {
                    "kind": "rational_over_sqrt",
                    "numerator": candidate.k,
                    "radicand": candidate.p,
                },
            }
        )
        weights.extend(
            [
                [0, 2, candidate.k],
                [1, 2, floor_k_sqrt_ratio(candidate.k, candidate.q, candidate.p)],
            ]
        )
    return {"kind": "mixed_radical_types", "types": types, "type_floor_weights": weights}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--cost-max", type=Decimal, required=True)
    parser.add_argument("--tail-coordinate-max", type=Decimal, default=Decimal(2))
    parser.add_argument("--tail-minority-cap", type=int, default=50)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)

    candidates = []
    states = 0
    pure_pruned = 0
    tail_pruned = 0
    roots = {2: Decimal(2).sqrt(), 5: Decimal(5).sqrt()}
    bounds = {}
    for p, q in ((5, 2), (2, 5)):
        root_p, root_q = roots[p], roots[q]
        delta = root_p * root_q - Decimal(math.isqrt(p * q))
        pure_bound = (
            int(
                (Decimal(3) * (root_p + root_q) / (Decimal(2) * delta)).to_integral_value(
                    rounding="ROUND_FLOOR"
                )
            )
            + 1
        )
        bounds[f"{p}:{q}"] = pure_bound
        max_k = min(
            p - 1,
            int((args.tail_coordinate_max * root_p).to_integral_value(rounding="ROUND_FLOOR")),
        )
        for k in range(max_k + 1):
            tail_cost = Decimal(k) / root_p
            max_r = int(
                ((args.cost_max - tail_cost) / root_p).to_integral_value(rounding="ROUND_FLOOR")
            )
            for r in range(1, max_r + 1):
                remaining = args.cost_max - tail_cost - Decimal(r) * root_p
                raw_max_s = int((remaining / root_q).to_integral_value(rounding="ROUND_FLOOR"))
                # The old version looped over every pruned s, making runtime
                # quadratic in cost_max even though the admissible minority is
                # bounded.  Restrict the loop algebraically and account for the
                # skipped states in bulk; the emitted candidate stream and the
                # pruning counters are exactly unchanged.
                minority_cap = pure_bound if k == 0 else args.tail_minority_cap
                max_s = raw_max_s if r <= minority_cap else min(raw_max_s, minority_cap)
                skipped = raw_max_s - max_s
                if k == 0:
                    pure_pruned += skipped
                else:
                    tail_pruned += skipped
                for s in range(1, max_s + 1):
                    score = p * r * (r - 1) // 2 + q * s * (s - 1) // 2 + math.isqrt(p * q) * r * s
                    if k:
                        score += k * r + floor_k_sqrt_ratio(k, q, p) * s
                    cost = Decimal(r) * root_p + Decimal(s) * root_q + tail_cost
                    candidates.append(Candidate(p, q, r, s, k, score, cost))
                    states += 1

    candidates.sort(key=lambda candidate: (candidate.cost, candidate.key))
    visible = []
    max_score = 0
    for candidate in candidates:
        if candidate.score > max_score:
            visible.append(candidate)
            max_score = candidate.score
            if max_score >= args.m_max:
                break

    with _ws.output_path(args.out).open("w", encoding="utf-8", newline="\n") as handle:
        for candidate in visible:
            coefficient = (
                f"{candidate.r}"
                if not candidate.k
                else f"{candidate.r}+{candidate.k}/{candidate.p}"
            )
            handle.write(
                json.dumps(
                    {
                        "score": candidate.score,
                        "cost_decimal": format(candidate.cost, "f"),
                        "cost_expression": f"({coefficient})*sqrt({candidate.p})+{candidate.s}*sqrt({candidate.q})",
                        "construction": construction(candidate),
                        "method": "mixed25_compact_exact_score",
                        "source": args.out.name,
                        "search_scope": {
                            "pure_minority_bound_with_integer_guard": pure_bound,
                            "tail_minority_cap": args.tail_minority_cap,
                            "tail_coordinate_max": str(args.tail_coordinate_max),
                        },
                    },
                    separators=(",", ":"),
                )
                + "\n"
            )
    forced = [
        candidate
        for candidate in candidates
        if candidate.p == 5
        and candidate.q == 2
        and candidate.r == 6
        and candidate.s == 2075
        and candidate.k == 0
    ]
    summary = {
        "m_max": args.m_max,
        "cost_max": str(args.cost_max),
        "states_scored": states,
        "pure_states_pruned": pure_pruned,
        "tail_states_pruned": tail_pruned,
        "pure_minority_bounds": bounds,
        "tail_minority_cap": args.tail_minority_cap,
        "visible_candidate_count": len(visible),
        "max_score_reached": max_score,
        "forced_A6_s2075_present": len(forced) == 1,
        "forced_A6_s2075_score": forced[0].score if forced else None,
        "forced_A6_s2075_cost": format(forced[0].cost, "f") if forced else None,
        "warning": "Pure two-class slice uses a rigorous minority bound; tail slice is heuristic outside the declared minority cap.",
    }
    _ws.output_path(args.out.with_suffix(".summary.json")).write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(f"scored {states} states; emitted {len(visible)} cost-score records")


if __name__ == "__main__":
    main()
