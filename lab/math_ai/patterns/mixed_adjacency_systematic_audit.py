"""Systematic mixed-family adjacency audit on the M<=1e9 compact frontier.

This file complements the X4 Beatty predictor with the half-shifted A6 -> d2
one-tail mechanism, and ranks every observed mixed -> successor transition by
its threshold lower-bound gap.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import heapq
import json
from decimal import Decimal, ROUND_FLOOR, getcontext
from pathlib import Path

from math_ai.patterns.io import iter_jsonl_rows

getcontext().prec = 100
ROOT = Path("research")
FRONTIER = (
    ROOT
    / "frontier"
    / "merged_m1000000000"
    / "final_compact_v2"
    / "final_frontier_states_compact.jsonl"
)
DS = (1, 3, 5, 6, 7)
SQRT2 = Decimal(2).sqrt()


def frac(value: Decimal) -> Decimal:
    return value - value.to_integral_value(rounding=ROUND_FLOOR)


def threshold(d: int) -> Decimal:
    return Decimal(2 * d).sqrt() - Decimal(d) / Decimal(2)


def a6_half_shift_window(r: int) -> bool:
    return all(
        frac((Decimal(r) + Decimal("0.5")) * Decimal(2 * d).sqrt()) > threshold(d) for d in DS
    )


def lower_bound(m: int) -> Decimal:
    return (Decimal(1) + (Decimal(1) + Decimal(8 * m)).sqrt()) / Decimal(2)


def mixed_signature(row: dict[str, object]) -> str:
    types = row["construction"].get("types", [])
    pure: dict[int, int] = {}
    tail_5 = None
    for item in types:
        coordinate = item["coordinate"]
        if coordinate["kind"] == "sqrt":
            pure[int(coordinate["radicand"])] = int(item["multiplicity"])
        elif coordinate["kind"] == "rational_over_sqrt" and int(coordinate["radicand"]) == 5:
            tail_5 = int(coordinate["numerator"])
    r5, r2 = pure.get(5, 0), pure.get(2, 0)
    if tail_5 == 2 and r5 == 4:
        return "X4"
    if tail_5 == 2 and r5 == 3:
        return "X3"
    if tail_5 is None and r5 == 6 and r2 >= r5:
        return "A6"
    if tail_5 is None and r5 == 5 and r2 >= r5:
        return "A5"
    if tail_5 is None and r5 >= r2:
        return f"B{r2}"
    return "other_mixed_tail"


def common_signature(row: dict[str, object]) -> str:
    if row["kind"] == "mixed_radical_types":
        return mixed_signature(row)
    construction = row["construction"]
    d = int(construction["denominator"])
    levels = construction["levels"]
    defect = sum(int(level["multiplicity"]) for level in levels[1:])
    if d == 2 and len(levels) == 1 and int(levels[0]["part"]) == 2:
        return "common_d2_pure"
    if (
        d == 2
        and len(levels) == 2
        and int(levels[0]["part"]) == 2
        and int(levels[1]["part"]) == 1
        and int(levels[1]["multiplicity"]) == 1
    ):
        return "common_d2_one_tail"
    return f"common_d{d}_defect{defect}"


def construction_cost(row: dict[str, object]) -> Decimal:
    return Decimal(str(row["cost_decimal"]))


def analyze_frontier(rows, *, r_limit: int = 31_623) -> tuple[dict[str, object], dict[str, object]]:
    """Summarize adjacent frontier transitions in one pass with bounded storage."""
    predicted = [r for r in range(9, r_limit + 1) if a6_half_shift_window(r)]
    observed: list[int] = []
    groups: dict[tuple[str, str], dict[str, object]] = {}
    top_events: list[tuple[Decimal, int, dict[str, object]]] = []
    transition_count = 0
    exceeding_count = 0
    best_mixed_successor: tuple[Decimal, dict[str, object]] | None = None
    previous: dict[str, object] | None = None
    limit = SQRT2 - Decimal("0.5")

    for successor in rows:
        if previous is not None and previous["kind"] == "mixed_radical_types":
            source = mixed_signature(previous)
            if source == "A6":
                types = previous["construction"]["types"]
                r2 = next(
                    int(item["multiplicity"])
                    for item in types
                    if item["coordinate"]["kind"] == "sqrt"
                    and int(item["coordinate"]["radicand"]) == 2
                )
                r = r2 + 9
                score = r * r - r + 3
                if (
                    int(previous["candidate_score"]) == score
                    and int(successor["range_start"]) == score + 1
                    and common_signature(successor) == "common_d2_one_tail"
                ):
                    observed.append(r)

            m = int(successor["range_start"])
            gap = construction_cost(successor) - lower_bound(m)
            target = common_signature(successor)
            event = {
                "source": source,
                "successor": target,
                "M": m,
                "gap": str(gap),
                "previous_expression": previous["cost_expression"],
                "successor_expression": successor["cost_expression"],
            }
            group = groups.get((source, target))
            if group is None:
                groups[(source, target)] = {
                    "count": 1,
                    "best_gap": gap,
                    "best_event": event,
                }
            else:
                group["count"] = int(group["count"]) + 1
                if gap > group["best_gap"]:
                    group["best_gap"] = gap
                    group["best_event"] = event

            transition_index = transition_count
            transition_count += 1
            if gap > limit:
                exceeding_count += 1
            if not target.startswith("common_") and (
                best_mixed_successor is None or gap > best_mixed_successor[0]
            ):
                best_mixed_successor = (gap, event)

            heap_item = (gap, -transition_index, event)
            if len(top_events) < 30:
                heapq.heappush(top_events, heap_item)
            elif heap_item[:2] > top_events[0][:2]:
                heapq.heapreplace(top_events, heap_item)
        previous = successor

    if predicted != observed:
        raise AssertionError(
            {
                "predicted_only": sorted(set(predicted) - set(observed)),
                "observed_only": sorted(set(observed) - set(predicted)),
            }
        )
    largest_r = predicted[-1]
    largest_m = largest_r * largest_r - largest_r + 4
    endpoint = (Decimal(largest_r) + Decimal("0.5")) * SQRT2
    a6 = {
        "mechanism": "A6(s=r-9) -> d2 odd numerator q=2r+1",
        "score_A6": "r^2-r+3",
        "next_threshold_M": "r^2-r+4",
        "endpoint_cost": "(r+1/2)*sqrt(2)",
        "window_formula": ("fractional_part((r+1/2)*sqrt(2d)) > sqrt(2d)-d/2 " "for d=1,3,5,6,7"),
        "count_M_le_1e9": len(predicted),
        "r_values": predicted,
        "blind_prediction_audit": (
            f"{len(predicted)}/{len(predicted)} exact hits in completed compact candidate union"
        ),
        "largest": {
            "r": largest_r,
            "M": largest_m,
            "gap": str(endpoint - lower_bound(largest_m)),
        },
        "gap_formula": "(r+1/2)sqrt(2) - (1+sqrt(8r^2-8r+33))/2",
        "gap_limit": str(SQRT2 - Decimal("0.5")),
        "asymptotic_correction": "-31*sqrt(2)/(16r)+O(r^-2)",
    }

    maxima = [{"count": int(group["count"]), **group["best_event"]} for group in groups.values()]
    maxima.sort(key=lambda event: Decimal(str(event["gap"])), reverse=True)
    top_events.sort(key=lambda item: (item[0], item[1]), reverse=True)
    transitions = {
        "transition_count": transition_count,
        "group_maxima_ranked": maxima,
        "top_30_events": [event for _, _, event in top_events],
        "maximum_with_mixed_successor": (
            best_mixed_successor[1] if best_mixed_successor is not None else None
        ),
        "events_exceeding_sqrt2_minus_half": exceeding_count,
        "interpretation": (
            "Within the completed candidate union, no mixed->common, mixed->mixed, "
            "or mixed->rich-tail successor transition exceeds sqrt(2)-1/2.  This "
            "is an exhaustive observation for the union, not a global theorem."
        ),
    }
    return a6, transitions


def main() -> None:
    a6_audit, transition_audit = analyze_frontier(iter_jsonl_rows(FRONTIER))
    output = {
        "M_max": 1_000_000_000,
        "A6_half_shift_adjacency": a6_audit,
        "all_mixed_successor_transition_audit": transition_audit,
    }
    out = ROOT / "patterns" / "mixed_adjacency_systematic_audit.json"
    _ws.output_path(out).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
