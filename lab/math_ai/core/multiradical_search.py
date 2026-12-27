"""Search mixtures of two homogeneous radical cliques.

For squarefree a!=b, the vector (sqrt(a)^r, sqrt(b)^s) has exact score

    a*C(r,2) + b*C(s,2) + r*s*floor(sqrt(a*b))

and cost r*sqrt(a)+s*sqrt(b).  Each clique is independently KKT-optimal for
its internal floor graph; cross edges can carry zero multipliers.  This is the
simplest systematic source of multi-radical, fixed-graph-optimal candidates.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
from math_ai.core.surd_cost import is_squarefree


@dataclass(frozen=True, slots=True)
class MultiCandidate:
    a: int
    r: int
    b: int
    s: int
    score: int
    cost: Decimal

    @property
    def description(self) -> str:
        return f"sqrt({self.a})^{self.r};sqrt({self.b})^{self.s}"


def generate(d_max: int, t_max: Decimal, precision: int) -> list[MultiCandidate]:
    radicals = [d for d in range(1, d_max + 1) if is_squarefree(d)]
    rows: list[MultiCandidate] = []
    with localcontext() as ctx:
        ctx.prec = precision
        roots = {d: Decimal(d).sqrt() for d in radicals}
        for ai, a in enumerate(radicals):
            for b in radicals[ai + 1 :]:
                cross = math.isqrt(a * b)
                for r in range(2, int(t_max / roots[a]) + 1):
                    remaining = t_max - Decimal(r) * roots[a]
                    for s in range(2, int(remaining / roots[b]) + 1):
                        cost = Decimal(r) * roots[a] + Decimal(s) * roots[b]
                        score = a * r * (r - 1) // 2 + b * s * (s - 1) // 2 + r * s * cross
                        rows.append(MultiCandidate(a, r, b, s, score, +cost))
    return rows


def load_rational_envelope(path: Path, precision: int) -> list[tuple[Decimal, int, str]]:
    rows = []
    with localcontext() as ctx:
        ctx.prec = precision
        for row in csv.DictReader(_ws.open_input(path, encoding="utf-8")):
            frac = Fraction(row["cost_squared"])
            cost = (Decimal(frac.numerator) / Decimal(frac.denominator)).sqrt()
            rows.append((+cost, int(row["step_score"]), "rational_envelope"))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--d-max", type=int, default=50)
    parser.add_argument("--t-max", type=Decimal, default=Decimal(100))
    parser.add_argument("--precision", type=int, default=70)
    parser.add_argument(
        "--baseline",
        type=Path,
        default=_ws.data_dir("results") / "exploratory_frontier.csv",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=_ws.data_dir("results") / "multiradical_homogeneous.jsonl",
    )
    args = parser.parse_args()

    multi = generate(args.d_max, args.t_max, args.precision)
    events: list[tuple[Decimal, int, str, MultiCandidate | None]] = [
        (cost, score, source, None)
        for cost, score, source in load_rational_envelope(args.baseline, args.precision)
        if cost <= args.t_max
    ]
    events.extend((row.cost, row.score, "two_radical_homogeneous", row) for row in multi)
    events.sort(key=lambda item: (item[0], -item[1], item[2]))

    frontier_score = -1
    discoveries = []
    for cost, score, source, candidate in events:
        if score <= frontier_score:
            continue
        frontier_score = score
        if candidate is not None:
            discoveries.append(
                {
                    "score": score,
                    "cost": str(cost),
                    "a": candidate.a,
                    "r": candidate.r,
                    "b": candidate.b,
                    "s": candidate.s,
                    "construction": candidate.description,
                    "source": source,
                }
            )
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(
        "\n".join((json.dumps(row, separators=(",", ":")) for row in discoveries))
        + ("\n" if discoveries else ""),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {"generated": len(multi), "new_visible_events": len(discoveries), "out": str(args.out)}
        )
    )


if __name__ == "__main__":
    main()
