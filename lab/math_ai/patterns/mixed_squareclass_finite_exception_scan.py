"""Audit finite low-parameter exceptions omitted by the recurrent eta scan.

For every ordered squarefree pair a != b <= 200, 1 <= k <= 12, and no tail
or one c/sqrt(t) tail with t in {a,b}, compare

    (sqrt(b))^n, (sqrt(a))^k, [c/sqrt(t)]

against its exact homogeneous/single-tail d=b competitor.  If the competitor
has a larger linear coefficient, retain only the finite n interval where the
mixed template can still beat it.  The survivors are then merged against the
full 17-denominator cap-6 common envelope through M=10^10.

This closes the finite-exception gap of mixed_squareclass_template_scan.py
inside the same two-block/one-tail template class.  It is not an exhaustive
search over multiple tails or arbitrary real vectors.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import heapq
import json
import math
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.io import iter_csv_rows

ROOT = Path("research")
COMMON = (
    ROOT
    / "frontier"
    / "out_streaming_m10000000000_cap6_squareclass_audit"
    / "frontier_steps_compact.csv"
)
OUT = ROOT / "patterns" / "mixed_squareclass_finite_exception_scan.json"
M_MAX = 10_000_000_000
TIE_EPS = 5e-10


KNOWN_EIGHT = {
    (5, 2, 3, 5, 2): "X3",
    (5, 2, 5, 0, 0): "A5",
    (5, 2, 4, 5, 2): "X4",
    (5, 2, 6, 0, 0): "A6",
    (2, 5, 3, 5, 2): "Y3",
    (2, 5, 3, 0, 0): "B3",
    (2, 5, 4, 5, 2): "Y4",
    (2, 5, 4, 0, 0): "B4",
}


@dataclass(frozen=True, slots=True)
class Template:
    a: int
    b: int
    k: int
    tail_d: int
    tail_c: int
    cross: int
    u: int
    constant: int
    own_slope_loss: int
    own_constant_advantage: int
    own_n_max: int | None

    @property
    def signature(self) -> tuple[int, int, int, int, int]:
        return self.a, self.b, self.k, self.tail_d, self.tail_c

    @property
    def fixed_cost(self) -> float:
        return self.k * math.sqrt(self.a) + (
            self.tail_c / math.sqrt(self.tail_d) if self.tail_d else 0.0
        )

    def score(self, n: int) -> int:
        return self.b * n * (n - 1) // 2 + (self.k * self.cross + self.u) * n + self.constant

    def cost(self, n: int) -> float:
        return n * math.sqrt(self.b) + self.fixed_cost


def squarefree_values(limit: int) -> list[int]:
    return [
        value
        for value in range(1, limit + 1)
        if all(value % (p * p) for p in range(2, math.isqrt(value) + 1))
    ]


def floor_sqrt_ratio(numerator: int, denominator: int) -> int:
    return math.isqrt(numerator // denominator)


def enumerate_survivors() -> tuple[list[Template], dict[str, object]]:
    values = squarefree_values(200)
    survivors: list[Template] = []
    tested = 0
    dominated_for_all_n = 0
    recurrent = 0
    finite = 0
    min_floor_margin = 1.0
    near_integer_offsets: list[dict[str, object]] = []

    for a in values:
        sqrt_a = math.sqrt(a)
        for b in values:
            if a == b:
                continue
            sqrt_b = math.sqrt(b)
            cross = math.isqrt(a * b)
            sqrt_ab = math.sqrt(a * b)
            tail_options = [(0, 0, 0, 0, 0.0)]
            for tail_d in (a, b):
                sqrt_tail_d = math.sqrt(tail_d)
                for tail_c in range(1, tail_d):
                    u = floor_sqrt_ratio(tail_c * tail_c * b, tail_d)
                    v = floor_sqrt_ratio(tail_c * tail_c * a, tail_d)
                    tail_real_b = tail_c * sqrt_b / sqrt_tail_d
                    tail_options.append((tail_d, tail_c, u, v, tail_real_b))

            for k in range(1, 13):
                fixed_constant = a * k * (k - 1) // 2
                base_real_b = k * sqrt_ab
                base_linear = k * cross
                for tail_d, tail_c, u, v, tail_real_b in tail_options:
                    tested += 1
                    raw_offset = base_real_b + tail_real_b
                    nearest_distance = abs(raw_offset - round(raw_offset))
                    min_floor_margin = min(min_floor_margin, nearest_distance)
                    if nearest_distance < 1e-9:
                        near_integer_offsets.append(
                            {
                                "signature": [a, b, k, tail_d, tail_c],
                                "raw_offset": raw_offset,
                                "nearest_integer_distance": nearest_distance,
                            }
                        )
                    lattice_offset = math.floor(raw_offset + 1e-12)
                    mixed_linear = base_linear + u
                    slope_loss = lattice_offset - mixed_linear
                    if slope_loss < 0:
                        raise AssertionError("floor subadditivity violated")
                    constant = fixed_constant + k * v
                    own_constant = homogeneous_tail_score(b, lattice_offset)
                    constant_advantage = constant - own_constant

                    # At n>=1 the exact difference to the cheaper d=b state is
                    # constant_advantage - slope_loss*n.
                    if constant_advantage <= slope_loss:
                        dominated_for_all_n += 1
                        continue
                    if slope_loss == 0:
                        own_n_max = None
                        recurrent += 1
                    else:
                        own_n_max = (constant_advantage - 1) // slope_loss
                        finite += 1
                    survivors.append(
                        Template(
                            a,
                            b,
                            k,
                            tail_d,
                            tail_c,
                            cross,
                            u,
                            constant,
                            slope_loss,
                            constant_advantage,
                            own_n_max,
                        )
                    )

    return survivors, {
        "squarefree_count": len(values),
        "all_template_signatures_tested": tested,
        "dominated_by_own_d_b_for_every_n_ge_1": dominated_for_all_n,
        "survivor_count": len(survivors),
        "recurrent_survivor_count": recurrent,
        "finite_survivor_count": finite,
        "minimum_distance_of_cost_offset_to_integer": min_floor_margin,
        "offsets_within_1e-9_of_integer": near_integer_offsets,
    }


def read_common() -> Iterator[tuple[float, int]]:
    for row in iter_csv_rows(COMMON, required_fields=("cost", "candidate_score")):
        yield float(row["cost"]), int(row["candidate_score"])


def score_n_limit(template: Template) -> int:
    lo, hi = 0, 1
    while template.score(hi) <= M_MAX:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if template.score(mid) <= M_MAX:
            lo = mid
        else:
            hi = mid
    return lo


def merge(
    templates: list[Template], common: Iterable[tuple[float, int]]
) -> tuple[Counter[tuple[int, ...]], dict[tuple[int, ...], dict[str, object]], int, int]:
    limits = []
    for template in templates:
        limit = score_n_limit(template)
        if template.own_n_max is not None:
            limit = min(limit, template.own_n_max)
        limits.append(limit)
    common_rows = iter(common)
    try:
        first_common = next(common_rows)
    except StopIteration as exc:
        raise ValueError("common frontier input is empty") from exc
    common_count = 1
    common_index = 0
    heap: list[tuple[float, int, int, int, int]] = [
        (first_common[0], 0, common_index, 0, first_common[1])
    ]
    for index, template in enumerate(templates):
        if limits[index] >= 1:
            heapq.heappush(heap, (template.cost(1), 1, index, 1, template.score(1)))
    running_score = 0
    counts: Counter[tuple[int, ...]] = Counter()
    summaries: dict[tuple[int, ...], dict[str, object]] = {}
    while heap:
        first = heapq.heappop(heap)
        group = [first]
        group_cost = first[0]
        while heap and abs(heap[0][0] - group_cost) <= TIE_EPS:
            group.append(heapq.heappop(heap))
        best = max(item[4] for item in group)
        if best > running_score:
            for cost, kind, index, n, score in group:
                if kind != 1 or score != best:
                    continue
                template = templates[index]
                signature = template.signature
                counts[signature] += 1
                row = summaries.setdefault(
                    signature,
                    {
                        "signature": list(signature),
                        "known_family": KNOWN_EIGHT.get(signature),
                        "count": 0,
                        "first_n": n,
                        "last_n": n,
                        "first_score": score,
                        "last_score": score,
                        "first_cost": cost,
                        "last_cost": cost,
                        "own_slope_loss": template.own_slope_loss,
                        "own_constant_advantage": template.own_constant_advantage,
                        "own_n_max": template.own_n_max,
                    },
                )
                row["count"] = int(row["count"]) + 1
                row["last_n"] = n
                row["last_score"] = score
                row["last_cost"] = cost
            running_score = best
        for _, kind, index, n, _ in group:
            if kind == 0:
                next_common = next(common_rows, None)
                if next_common is not None:
                    common_index += 1
                    common_count += 1
                    heapq.heappush(heap, (next_common[0], 0, common_index, 0, next_common[1]))
            else:
                next_n = n + 1
                if next_n <= limits[index]:
                    template = templates[index]
                    heapq.heappush(
                        heap,
                        (template.cost(next_n), 1, index, next_n, template.score(next_n)),
                    )
    return counts, summaries, running_score, common_count


def main() -> None:
    if not _ws.data_is_file(COMMON):
        raise FileNotFoundError(COMMON)
    templates, enumeration = enumerate_survivors()
    common = read_common()
    counts, summaries, final_score, common_platform_count = merge(templates, common)
    visible = sorted(summaries.values(), key=lambda row: (-int(row["count"]), row["signature"]))
    new_visible = [row for row in visible if row["known_family"] is None]
    output = {
        "scope": {
            "squarefree_a_b_max": 200,
            "fixed_block_multiplicity_k_max": 12,
            "tail": "none or one c/sqrt(t), t in {a,b}, 1<=c<t",
            "M_max": M_MAX,
            "common_envelope": str(COMMON),
            "common_platform_count": common_platform_count,
        },
        "enumeration": enumeration,
        "visible_signature_count": len(visible),
        "new_visible_signature_count": len(new_visible),
        "visible_signatures": visible,
        "new_visible_signatures": new_visible,
        "final_merged_score": final_score,
        "warning": (
            "The own-d_b dominance bounds are exact integer statements after floor ordering. "
            "The final merge remains relative to the current 17-denominator cap-6 common alphabet. "
            "Multiple tails, k>12, a or b>200, and arbitrary real vectors are out of scope."
        ),
    }
    _ws.output_path(OUT).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, ensure_ascii=False))


if __name__ == "__main__":
    main()
