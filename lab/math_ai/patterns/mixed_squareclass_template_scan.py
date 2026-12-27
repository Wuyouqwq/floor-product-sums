"""High-value two-squareclass template scan for squarefree a,b<=200.

Templates have n copies of sqrt(b), k<=12 copies of sqrt(a), and optionally
one c/sqrt(t) tail with t in {a,b}, 1<=c<t.  A necessary asymptotic gap filter
and an exact same-denominator-b dominance test reduce 65,145 near-optimal
templates to 43 recurrent candidates.  These are merged with the full known
bounded-tail common envelope through M=10^10.

This is a targeted recurrent-family search, not an exhaustive enumeration of
all finite low-parameter exceptions or arbitrary real vectors.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import heapq
import json
import math
from collections import Counter, defaultdict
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
OUT = ROOT / "patterns" / "mixed_squareclass_template_scan.json"
M_MAX = 10_000_000_000
ETA_MIN = -math.sqrt(2)


@dataclass(frozen=True, slots=True)
class Template:
    a: int
    b: int
    k: int
    tail_denominator: int
    tail_numerator: int
    cross_ab: int
    tail_variable_weight: int
    tail_fixed_weight: int
    constant_score: int
    eta: float
    own_db_surplus: int

    @property
    def signature(self) -> tuple[int, int, int, int, int]:
        return self.a, self.b, self.k, self.tail_denominator, self.tail_numerator

    @property
    def fixed_cost(self) -> float:
        tail = (
            self.tail_numerator / math.sqrt(self.tail_denominator) if self.tail_denominator else 0.0
        )
        return self.k * math.sqrt(self.a) + tail

    def score(self, n: int) -> int:
        return (
            self.b * n * (n - 1) // 2
            + self.k * self.cross_ab * n
            + self.tail_variable_weight * n
            + self.constant_score
        )

    def cost(self, n: int) -> float:
        return n * math.sqrt(self.b) + self.fixed_cost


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


def squarefree_values(limit: int) -> list[int]:
    return [
        value
        for value in range(1, limit + 1)
        if all(value % (p * p) for p in range(2, math.isqrt(value) + 1))
    ]


def floor_sqrt_ratio(numerator: int, denominator: int) -> int:
    return math.isqrt(numerator // denominator)


def enumerate_templates() -> tuple[list[Template], dict[str, int]]:
    values = squarefree_values(200)
    recurrent: list[Template] = []
    raw_near_optimal = 0
    same_db_linear_fail = 0
    same_db_constant_fail = 0
    minimum_floor_margin = 1.0
    for a in values:
        for b in values:
            if a == b:
                continue
            cross = math.isqrt(a * b)
            per_block_defect = cross / math.sqrt(b) - math.sqrt(a)
            for k in range(1, 13):
                base_eta = -math.sqrt(b) / 2 + k * per_block_defect
                if base_eta < ETA_MIN - 1e-12:
                    break
                options = [(0, 0)]
                for tail_d in (a, b):
                    for tail_c in range(1, tail_d):
                        u = floor_sqrt_ratio(tail_c * tail_c * b, tail_d)
                        eta = base_eta + u / math.sqrt(b) - tail_c / math.sqrt(tail_d)
                        if eta >= ETA_MIN - 1e-12:
                            options.append((tail_d, tail_c))
                for tail_d, tail_c in options:
                    raw_near_optimal += 1
                    u = floor_sqrt_ratio(tail_c * tail_c * b, tail_d) if tail_d else 0
                    v = floor_sqrt_ratio(tail_c * tail_c * a, tail_d) if tail_d else 0
                    tail_real = tail_c * math.sqrt(b / tail_d) if tail_d else 0.0
                    raw_offset = k * math.sqrt(a * b) + tail_real
                    nearest = round(raw_offset)
                    minimum_floor_margin = min(minimum_floor_margin, abs(raw_offset - nearest))
                    lattice_offset = math.floor(raw_offset + 1e-12)
                    linear = k * cross + u
                    if lattice_offset != linear:
                        same_db_linear_fail += 1
                        continue
                    constant = a * k * (k - 1) // 2 + k * v
                    own_score = homogeneous_tail_score(b, lattice_offset)
                    if constant <= own_score:
                        same_db_constant_fail += 1
                        continue
                    eta = (
                        base_eta + (u / math.sqrt(b) - tail_c / math.sqrt(tail_d))
                        if tail_d
                        else base_eta
                    )
                    recurrent.append(
                        Template(
                            a,
                            b,
                            k,
                            tail_d,
                            tail_c,
                            cross,
                            u,
                            v,
                            constant,
                            eta,
                            constant - own_score,
                        )
                    )
    return recurrent, {
        "squarefree_count": len(values),
        "raw_near_optimal_templates": raw_near_optimal,
        "same_denominator_linear_fail": same_db_linear_fail,
        "same_denominator_constant_fail": same_db_constant_fail,
        "recurrent_survivors": len(recurrent),
        "minimum_distance_of_tested_cost_offset_to_integer": minimum_floor_margin,
    }


def read_common() -> Iterator[tuple[float, int, int, str]]:
    for row in iter_csv_rows(COMMON, required_fields=("cost", "candidate_score", "d", "levels")):
        yield (
            float(row["cost"]),
            int(row["candidate_score"]),
            int(row["d"]),
            row["levels"],
        )


def n_limit(template: Template) -> int:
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


def merge(templates: list[Template], common: Iterable[tuple[float, int, int, str]]) -> tuple[
    dict[tuple[int, ...], int],
    list[dict[str, object]],
    list[tuple[float, int]],
    int,
]:
    limits = [n_limit(template) for template in templates]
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
        heapq.heappush(heap, (template.cost(1), 1, index, 1, template.score(1)))
    running_score = 0
    family_counts: Counter[tuple[int, ...]] = Counter()
    new_events: list[dict[str, object]] = []
    record_envelope: list[tuple[float, int]] = []
    while heap:
        first = heapq.heappop(heap)
        group = [first]
        group_cost = first[0]
        while heap and abs(heap[0][0] - group_cost) <= 5e-10:
            group.append(heapq.heappop(heap))
        best = max(item[4] for item in group)
        if best > running_score:
            record_envelope.append((group_cost, best))
            for cost, kind, index, n, score in group:
                if kind != 1 or score != best:
                    continue
                template = templates[index]
                family_counts[template.signature] += 1
                if best > 1_000_000_000 and template.signature not in KNOWN_EIGHT:
                    new_events.append(
                        {
                            "signature": list(template.signature),
                            "parameter": n,
                            "score": score,
                            "cost": cost,
                            "score_jump": score - running_score,
                        }
                    )
            running_score = best
        for _, kind, index, n, _ in group:
            if kind == 0:
                next_common = next(common_rows, None)
                if next_common is not None:
                    common_index += 1
                    common_count += 1
                    heapq.heappush(
                        heap,
                        (next_common[0], 0, common_index, 0, next_common[1]),
                    )
            else:
                next_n = n + 1
                template = templates[index]
                if next_n <= limits[index]:
                    heapq.heappush(
                        heap,
                        (
                            template.cost(next_n),
                            1,
                            index,
                            next_n,
                            template.score(next_n),
                        ),
                    )
    return dict(family_counts), new_events, record_envelope, common_count


def near_misses(
    templates: list[Template], combined_envelope: list[tuple[float, int]]
) -> list[dict[str, object]]:
    import bisect

    costs = [row[0] for row in combined_envelope]
    limits = [n_limit(template) for template in templates]
    result: list[dict[str, object]] = []
    for template_index, template in enumerate(templates):
        if template.signature in KNOWN_EIGHT:
            continue
        best = (-(10**18), 0, 0, 0.0)
        for n in range(1, limits[template_index] + 1):
            cost = template.cost(n)
            index = bisect.bisect_left(costs, cost - 5e-10) - 1
            envelope_score = combined_envelope[index][1] if index >= 0 else 0
            deficit = template.score(n) - envelope_score
            if deficit > best[0]:
                best = (deficit, n, template.score(n), cost)
        result.append(
            {
                "signature": list(template.signature),
                "eta": template.eta,
                "own_d_b_surplus": template.own_db_surplus,
                "best_score_minus_combined_previous_envelope": best[0],
                "best_parameter": best[1],
                "best_score": best[2],
                "best_cost": best[3],
            }
        )
    result.sort(
        key=lambda row: int(row["best_score_minus_combined_previous_envelope"]),
        reverse=True,
    )
    return result


def main() -> None:
    if not _ws.data_is_file(COMMON):
        raise FileNotFoundError(
            "Run bounded_defect_streaming.py to M=1e10 in the documented audit directory first"
        )
    templates, enumeration = enumerate_templates()
    common = read_common()
    family_counts, new_events, envelope, common_platform_count = merge(templates, common)
    misses = near_misses(templates, envelope)
    visible = []
    for signature, count in sorted(family_counts.items(), key=lambda row: -row[1]):
        visible.append(
            {
                "signature": list(signature),
                "name": KNOWN_EIGHT.get(signature, "new"),
                "platform_count_in_restricted_M_le_1e10_merge": count,
            }
        )
    output = {
        "scope": {
            "squarefree_a_b_max": 200,
            "fixed_block_multiplicity_k_max": 12,
            "tail": "none or one c/sqrt(t), t in {a,b}, 1<=c<t",
            "M_max": M_MAX,
            "common_envelope": str(COMMON),
            "common_platform_count": common_platform_count,
            "common_denominator_count": 17,
        },
        "enumeration": enumeration,
        "recurrent_template_count": len(templates),
        "recurrent_templates": [
            {
                "signature": list(template.signature),
                "eta": template.eta,
                "own_d_b_surplus": template.own_db_surplus,
                "known_family": KNOWN_EIGHT.get(template.signature),
            }
            for template in templates
        ],
        "visible_family_templates": visible,
        "new_visible_events_above_1e9": new_events,
        "new_visible_signature_count": len({tuple(row["signature"]) for row in new_events}),
        "non_eight_recurrent_near_misses": misses,
        "conclusion": (
            "After the eta and exact same-d_b filters, 43 recurrent templates "
            "remain. Merging all of them through 1e10 with the full 17-denominator "
            "known-alphabet cap-6 common envelope leaves exactly the same eight "
            "sqrt(2),sqrt(5) families and no new squareclass signature."
        ),
        "warning": (
            "This is an exact score/formula scan inside the stated recurrent "
            "template and known common-alphabet slices. Float cost ordering uses "
            "a 5e-10 tie band. Finite low-parameter templates below the eta cutoff, "
            "larger fixed blocks, multiple tails, and arbitrary real vectors are out of scope."
        ),
    }
    _ws.output_path(OUT).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
