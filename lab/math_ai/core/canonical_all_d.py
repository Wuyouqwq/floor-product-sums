"""Exact all-denominator canonical family envelope.

For any d>=1 and q=d*r+j (0<=j<d), use

    P[d,q] = (d repeated r times, j if j>0) / sqrt(d).

Its cost is q/sqrt(d) and its exact score is

    H_d(q) = d*C(r,2) + j*r.

Unlike the early d=1,2,3 skeleton, this module scans arbitrary d.  Cost order
and ties are compared exactly through Fraction(q*q,d).
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
import math
from pathlib import Path


def canonical_score(d: int, q: int) -> int:
    r, j = divmod(q, d)
    return d * r * (r - 1) // 2 + j * r


def canonical_parts(d: int, q: int) -> tuple[int, ...]:
    r, j = divmod(q, d)
    return (d,) * r + ((j,) if j else ())


@dataclass(frozen=True, slots=True)
class Event:
    d: int
    q: int
    score: int
    cost_squared: Fraction

    @property
    def parts(self) -> tuple[int, ...]:
        return canonical_parts(self.d, self.q)


@dataclass(frozen=True, slots=True)
class VisibleEvent:
    score: int
    cost_squared: Fraction
    witnesses: tuple[Event, ...]


def visible_events(d_max: int, t_max: float) -> list[VisibleEvent]:
    events: list[Event] = []
    t2_limit = Fraction.from_float(t_max * t_max)
    for d in range(1, d_max + 1):
        q_max = math.isqrt(int(math.floor(t_max * t_max * d)))
        while Fraction((q_max + 1) ** 2, d) <= t2_limit:
            q_max += 1
        while Fraction(q_max**2, d) > t2_limit:
            q_max -= 1
        for q in range(d + 1, q_max + 1):
            score = canonical_score(d, q)
            if score:
                events.append(Event(d, q, score, Fraction(q * q, d)))
    events.sort(key=lambda event: (event.cost_squared, -event.score, event.d, event.q))

    visible: list[VisibleEvent] = []
    frontier_score = -1
    index = 0
    while index < len(events):
        end = index + 1
        cost = events[index].cost_squared
        while end < len(events) and events[end].cost_squared == cost:
            end += 1
        group = events[index:end]
        best_score = max(event.score for event in group)
        if best_score > frontier_score:
            witnesses = tuple(event for event in group if event.score == best_score)
            visible.append(VisibleEvent(best_score, cost, witnesses))
            frontier_score = best_score
        index = end
    return visible


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--d-max", type=int, default=200)
    parser.add_argument("--t-max", type=float, default=100.0)
    parser.add_argument("--out", type=Path, default=Path("canonical_all_d.csv"))
    args = parser.parse_args()
    rows = visible_events(args.d_max, args.t_max)
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("score", "cost_squared", "cost", "witness_count", "witnesses"))
        for row in rows:
            witnesses = ";".join(
                f"d={event.d},q={event.q},parts={','.join(map(str, event.parts))}"
                for event in row.witnesses
            )
            writer.writerow(
                (
                    row.score,
                    str(row.cost_squared),
                    math.sqrt(float(row.cost_squared)),
                    len(row.witnesses),
                    witnesses,
                )
            )
    print(f"wrote {len(rows)} visible events to {args.out}")


if __name__ == "__main__":
    main()
