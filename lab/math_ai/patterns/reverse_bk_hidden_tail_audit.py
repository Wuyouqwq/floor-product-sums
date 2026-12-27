"""Audit reverse B_k families and hidden common-denominator tail holes.

The compact M<=1e9 frontier reports 59 mixed platforms of length two.  This
script classifies them and then inserts an explicit d=80 construction missing
from the bounded alphabet.  It also scans the reverse family

    B_k(r) = (sqrt(2))^k, (sqrt(5))^r

and performs a recurrent-template audit for possible common-denominator
fillers of the A6 score-minus-one hole.

The six-backbone scans and all displayed score identities are exact (apart
from a high-precision floor evaluation).  The continuous remainder search for
A6 is deliberately labelled heuristic; it is not a global exclusion theorem.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
import random
from collections import Counter
from decimal import Decimal, ROUND_FLOOR, getcontext
from pathlib import Path

from math_ai.patterns.a6_fixed_cost_spectrum import partitions, within
from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.io import iter_jsonl_rows

getcontext().prec = 100
ROOT = Path("research")
FRONTIER_V1 = (
    ROOT
    / "frontier"
    / "merged_m1000000000"
    / "final_compact"
    / "final_frontier_states_compact.jsonl"
)
FRONTIER = (
    ROOT
    / "frontier"
    / "merged_m1000000000"
    / "final_compact_v2"
    / "final_frontier_states_compact.jsonl"
)
DS = (1, 2, 3, 5, 6, 7)
SQRT = {d: Decimal(d).sqrt() for d in (1, 2, 3, 5, 6, 7, 10, 80)}


def b_score(k: int, r: int) -> int:
    return 5 * r * (r - 1) // 2 + 3 * k * r + k * (k - 1)


def b4_six_backbone_visible(r: int) -> bool:
    cost = Decimal(r) * SQRT[5] + Decimal(4) * SQRT[2]
    score = b_score(4, r)
    for d in DS:
        q = int((cost * SQRT[d]).to_integral_value(rounding=ROUND_FLOOR))
        if homogeneous_tail_score(d, q) >= score:
            return False
    return True


def classify_length_two(path: Path) -> tuple[list[dict[str, object]], Counter[str]]:
    rows: list[dict[str, object]] = []
    classes: Counter[str] = Counter()
    for row in iter_jsonl_rows(path):
        if row["kind"] != "mixed_radical_types":
            continue
        if int(row["range_end"]) - int(row["range_start"]) + 1 != 2:
            continue
        expression = str(row["cost_expression"])
        if "6*sqrt(5)" in expression:
            label = "A6"
        elif expression == "(4)*sqrt(2)+18949*sqrt(5)":
            label = "B4_raw_alphabet_artifact"
        else:
            label = "other"
        classes[label] += 1
        rows.append(
            {
                "range": [int(row["range_start"]), int(row["range_end"])],
                "score": int(row["candidate_score"]),
                "expression": expression,
                "classification": label,
            }
        )
    return rows, classes


def b4_hidden_filler(r: int) -> dict[str, object]:
    """The omitted d=80 tail (20^(r-2),16^5,10)."""

    if r < 2:
        raise ValueError("B4 filler needs r>=2")
    score = (
        5 * (r - 2) * (r - 3) // 2
        + 4 * 5 * (r - 2)  # floor(20*16/80)=4
        + 2 * (r - 2)  # floor(20*10/80)=2
        + 3 * 5 * 4 // 2  # floor(16^2/80)=3
        + 2 * 5  # floor(16*10/80)=2
    )
    numerator = 20 * (r - 2) + 16 * 5 + 10
    return {
        "r": r,
        "denominator": 80,
        "levels": [[20, r - 2], [16, 5], [10, 1]],
        "numerator": numerator,
        "score": score,
        "cost_decimal": str(Decimal(numerator) / SQRT[80]),
        "B4_score": b_score(4, r),
        "score_deficit": b_score(4, r) - score,
        "cost_is_strictly_lower": Decimal(numerator) / SQRT[80]
        < Decimal(r) * SQRT[5] + Decimal(4) * SQRT[2],
        "integer_cost_inequality": "20r+50 < 20r+16*sqrt(10)",
    }


def pure_reverse_visibility(path: Path = FRONTIER) -> dict[str, object]:
    counts: Counter[tuple[int, int]] = Counter()
    examples: list[dict[str, object]] = []
    for row in iter_jsonl_rows(path):
        if row["kind"] != "mixed_radical_types":
            continue
        types = row["construction"]["types"]
        if len(types) != 2 or not all(item["coordinate"]["kind"] == "sqrt" for item in types):
            continue
        multiplicity = {
            int(item["coordinate"]["radicand"]): int(item["multiplicity"]) for item in types
        }
        if multiplicity[5] < multiplicity[2]:
            continue
        k, r = multiplicity[2], multiplicity[5]
        length = int(row["range_end"]) - int(row["range_start"]) + 1
        counts[(k, length)] += 1
        if k in (4, 6):
            examples.append(
                {
                    "k": k,
                    "r": r,
                    "score": int(row["candidate_score"]),
                    "range": [int(row["range_start"]), int(row["range_end"])],
                    "expression": row["cost_expression"],
                }
            )
    return {
        "counts_by_k_and_raw_platform_length": {
            f"k={k},length={length}": count for (k, length), count in sorted(counts.items())
        },
        "exception_examples": examples,
    }


def reverse_bk_spectrum_and_d80_templates() -> dict[str, object]:
    """Finite fixed-minority spectrum and useful d=80 predecessor templates."""

    fixed_rows: list[dict[str, object]] = []
    for k in range(1, 13):
        rows: list[tuple[int, int, tuple[int, ...]]] = []
        for part in partitions(2 * k):
            # floor(p*sqrt(5/2)) = floor(p*sqrt(10)/2), evaluated exactly.
            f_value = sum(math.isqrt(10 * value * value) // 2 for value in part)
            rows.append((f_value, within(part, 2), part))
        f0, a0 = 3 * k, k * (k - 1)
        max_f = max(row[0] for row in rows)
        max_a_at_max_f = max(row[1] for row in rows if row[0] == max_f)
        same_f_a = sorted((row[1] for row in rows if row[0] == f0), reverse=True)
        fixed_rows.append(
            {
                "k": k,
                "base_F": f0,
                "max_F_over_partitions_of_2k": max_f,
                "base_A": a0,
                "max_A_on_max_F_layer": max_a_at_max_f,
                "base_wins_as_r_tends_to_infinity": max_f == f0 and max_a_at_max_f == a0,
                "same_F_second_deficit": (a0 - same_f_a[1] if len(same_f_a) > 1 else None),
            }
        )

    # Each row represents q=20r+c_k on the d=80 grid, with main count r+m.
    # The score calculation is exact and independent of r after matching the
    # linear coefficient.  These templates are intentionally explicit so a
    # future alphabet generator can add them as regression cases.
    templates = {
        1: (0, (12,)),
        2: (-3, (16, 16, 16, 16, 16, 5)),
        3: (0, (16, 16, 5)),
        4: (-2, (16, 16, 16, 16, 16, 10)),
        5: (0, (16, 16, 16, 15)),
        6: (-1, (16, 16, 16, 16, 16, 15)),
    }
    template_rows: list[dict[str, object]] = []
    for k, (main_shift, tail) in templates.items():
        c_k = math.isqrt(160 * k * k)  # floor(4k*sqrt(10)) exactly
        assert 20 * main_shift + sum(tail) == c_k
        f_value = sum(value // 4 for value in tail)
        assert 5 * main_shift + f_value == 3 * k
        tail_a = sum(
            tail[left] * tail[right] // 80
            for left in range(len(tail))
            for right in range(left + 1, len(tail))
        )
        constant = 5 * main_shift * (main_shift - 1) // 2 + main_shift * f_value + tail_a
        deficit = k * (k - 1) - constant
        template_rows.append(
            {
                "k": k,
                "d80_numerator": f"20r+{c_k}",
                "main_20_multiplicity": f"r{main_shift:+d}",
                "tail": list(tail),
                "score_deficit_from_Bk": deficit,
                "strictly_cheaper_than_Bk": True,
                "cost_reason": f"{c_k}<4*{k}*sqrt(10)",
            }
        )
    return {
        "fixed_sqrt2_grid_minority_partition_scan": fixed_rows,
        "conclusion": (
            "Only k<=6 can be recurrent B_k winners in this fixed-grid slope "
            "test.  For every k>=7 through 12, a partition of 2k has F>3k "
            "and eventually beats the homogeneous k copies of sqrt(2)."
        ),
        "explicit_d80_predecessor_templates_k1_to_k6": template_rows,
        "template_scope": (
            "The listed templates are exact constructions, not claims that they "
            "are globally best d=80 partitions.  In particular k=4 supplies the "
            "previously omitted score-minus-one filler."
        ),
    }


def b4_window_scan(limit: int = 1_000_000) -> dict[str, object]:
    # Binary float is used only as a fast presieve.  Every hit is rechecked at
    # 100 decimal digits, and a one-unit neighbor band is rechecked too.
    sqrt = {d: math.sqrt(d) for d in DS}
    fast: list[int] = []
    for r in range(1, limit + 1):
        cost = r * math.sqrt(5) + 4 * math.sqrt(2)
        score = b_score(4, r)
        if all(homogeneous_tail_score(d, math.floor(cost * sqrt[d])) < score for d in DS):
            fast.append(r)
    candidates = set(fast)
    for r in fast:
        candidates.update((r - 1, r + 1))
    exact_near = sorted(r for r in candidates if 1 <= r <= limit and b4_six_backbone_visible(r))
    if exact_near != fast:
        raise AssertionError({"fast": fast, "exact_near": exact_near})

    limiting_thresholds = {
        d: SQRT[d] * (Decimal(4) * SQRT[2] - Decimal(19) / (Decimal(2) * SQRT[5]))
        - Decimal(d) / Decimal(2)
        for d in (1, 2, 3, 6, 7)
    }
    density = Decimal(1)
    for value in limiting_thresholds.values():
        density *= Decimal(1) - value
    return {
        "limit": limit,
        "count": len(fast),
        "r_values": fast,
        "first_M_le_1e9_value": [r for r in fast if r <= 20_000],
        "limiting_window_thresholds": {
            str(d): str(value) for d, value in limiting_thresholds.items()
        },
        "d5_identity": (
            "floor((r*sqrt(5)+4*sqrt(2))*sqrt(5))=5r+12 and " "H_5(5r+12)=S_B4(r)-3 for every r"
        ),
        "formal_product_density": str(density),
        "density_scope": (
            "positive-density statement for the six homogeneous single-tail "
            "backbones only; richer common tails can and do change platform lengths"
        ),
    }


def continuous_a6_remainder_search(trials_per_partition: int = 300) -> list[dict[str, object]]:
    """Heuristic audit of recurrent d=2m^2 fillers for A6.

    Write each non-main tail p_i/m=b_i+u_i.  Matching the linear score term
    forces sum b_i=F=18-2j.  Being cheaper than A6 forces sum u_i<epsilon,
    epsilon=6*sqrt(10)-18.  A score S_A6-1 would require the displayed A.
    We search every integer partition of F and deterministic/random allocations
    of the fractional budget.  This is evidence, not a proof of the maximum.
    """

    epsilon = float(Decimal(6) * SQRT[10] - Decimal(18))
    rng = random.Random(20260819)
    rows: list[dict[str, object]] = []
    for j in range(10):
        f_value = 18 - 2 * j
        required_a = j * j - 17 * j + 74
        best_a = -1
        best_base: tuple[int, ...] = ()
        for base_partition in partitions(f_value):
            for add_zero in (False, True):
                base = tuple(base_partition) + ((0,) if add_zero else ())
                if not base:
                    candidate_allocations = [()]
                else:
                    candidate_allocations: list[tuple[float, ...]] = []
                    for index in range(len(base)):
                        allocation = [0.0] * len(base)
                        allocation[index] = epsilon * (1 - 1e-12)
                        candidate_allocations.append(tuple(allocation))
                    for _ in range(trials_per_partition):
                        raw = [rng.expovariate(1.0) for _ in base]
                        total = sum(raw)
                        candidate_allocations.append(
                            tuple(epsilon * (1 - 1e-12) * value / total for value in raw)
                        )
                for allocation in candidate_allocations:
                    value = sum(
                        math.floor(
                            (base[left] + allocation[left]) * (base[right] + allocation[right]) / 2
                            + 1e-12
                        )
                        for left in range(len(base))
                        for right in range(left + 1, len(base))
                    )
                    if value > best_a:
                        best_a, best_base = value, base
        rows.append(
            {
                "main_count_shift_j": j,
                "F=sum_floor_p_over_m": f_value,
                "A_needed_for_score_S_minus_1": required_a,
                "largest_A_found": best_a,
                "shortfall": required_a - best_a,
                "best_integer_quotient_partition": list(best_base),
            }
        )
    return rows


def main() -> None:
    old_length_two_rows, old_classes = classify_length_two(FRONTIER_V1)
    length_two_rows, classes = classify_length_two(FRONTIER)
    filler = b4_hidden_filler(18_949)
    assert filler["score_deficit"] == 1
    assert filler["cost_is_strictly_lower"]
    assert old_classes == Counter({"A6": 58, "B4_raw_alphabet_artifact": 1})
    assert classes == Counter({"A6": 58})

    a6_audit = continuous_a6_remainder_search()
    output = {
        "deprecated_v1_M_le_1e9_length_two_mixed_platforms": {
            "count": len(old_length_two_rows),
            "classification": dict(old_classes),
            "rows": old_length_two_rows,
        },
        "final_v2_M_le_1e9_length_two_mixed_platforms": {
            "count": len(length_two_rows),
            "classification": dict(classes),
            "rows": length_two_rows,
        },
        "B4_definition": {
            "construction": "k copies sqrt(2), r copies sqrt(5), with k=4",
            "score_formula": "S_B4(r)=(5r^2+19r+24)/2",
            "cost_formula": "T_B4(r)=r*sqrt(5)+4*sqrt(2)",
        },
        "B4_hidden_d80_filler": filler,
        "patched_interpretation": {
            "mixed_length_two_after_inserting_filler": 58,
            "all_remaining_length_two_are_A6_in_current_candidate_union": True,
            "B4_new_platform_length": 1,
            "focused_local_remerge": [
                {
                    "range": [897_841_528, 897_841_528],
                    "score": 897_841_528,
                    "cost": "379029/sqrt(80)",
                    "role": "old known-alphabet d80 predecessor, deficit two",
                },
                {
                    "range": [897_841_529, 897_841_529],
                    "score": 897_841_529,
                    "cost": "379030/sqrt(80)",
                    "role": "new part-10 d80 filler, deficit one",
                },
                {
                    "range": [897_841_530, 897_841_530],
                    "score": 897_841_530,
                    "cost": "18949*sqrt(5)+4*sqrt(2)",
                    "role": "B4 itself after remerge",
                },
            ],
            "deprecated_local_one_insertion_platform_count": 166_189,
            "final_v2_total_platform_count": 166_277,
            "final_v2_common_platform_count": 162_765,
            "full_common_stream_new_platforms": 89,
            "new_reduced_family": "d=20, alphabet {10,8,5}",
            "patched_mixed_platform_length_distribution": {"1": 3454, "2": 58},
            "reason_for_original_miss": (
                "bounded d=80 alphabet is {20,16,5}; the exact filler needs part 10"
            ),
        },
        "pure_reverse_Bk_current_frontier": pure_reverse_visibility(),
        "reverse_Bk_spectrum_and_templates": reverse_bk_spectrum_and_d80_templates(),
        "B4_six_backbone_scan": b4_window_scan(),
        "A6_exact_majority_common_grid_audit": {
            "model": (
                "d=2m^2, main part 2m exactly represents sqrt(2); tails are " "p_i/m=b_i+u_i"
            ),
            "reduction": (
                "linear score matching gives sum b_i=18-2j; cheaper cost gives "
                "sum u_i<epsilon=6sqrt(10)-18; S_A6-1 requires "
                "sum floor((b_i+u_i)(b_j+u_j)/2)=j^2-17j+74"
            ),
            "epsilon": str(Decimal(6) * SQRT[10] - Decimal(18)),
            "search": a6_audit,
            "finding": (
                "No score-minus-one recurrent template was found.  Every searched "
                "j misses by at least one A-unit; this supports, but does not prove, "
                "that the 58 A6 holes survive all exact-majority common grids."
            ),
            "scope_warning": (
                "This does not exclude finite-s near-resonant denominators d not of "
                "the form 2m^2, richer mixed radicals, or arbitrary real coordinates."
            ),
        },
    }
    out = ROOT / "patterns" / "reverse_bk_hidden_tail_audit.json"
    _ws.output_path(out).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
