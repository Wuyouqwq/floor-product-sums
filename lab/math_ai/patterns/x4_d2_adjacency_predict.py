"""Beatty-window model for the X4 -> pure sqrt(2) adjacency mechanism.

The simple window test is audited against the exact six-backbone score and
empty-cost-interval test through r=10^6.  The former blind M<=1e9 predictions
are also audited against the completed compact candidate union.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import csv
import json
import math
from collections import Counter
from collections.abc import Iterable
from decimal import Decimal, ROUND_FLOOR, getcontext
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score
from math_ai.patterns.io import iter_jsonl_rows

getcontext().prec = 100
DS = (1, 3, 5, 6, 7)
ALL_DS = (1, 2, 3, 5, 6, 7)
SQRT = {d: Decimal(d).sqrt() for d in ALL_DS}
DELTA = Decimal(7) * SQRT[2] - Decimal(22) / SQRT[5]


def fractional(value: Decimal) -> Decimal:
    return value - value.to_integral_value(rounding=ROUND_FLOOR)


def window_threshold(d: int) -> Decimal:
    return Decimal(2 * d).sqrt() - Decimal(d) / Decimal(2)


def simple_window(r: int) -> bool:
    return all(fractional(Decimal(r) * Decimal(2 * d).sqrt()) > window_threshold(d) for d in DS)


def exact_six_backbone_and_empty(r: int) -> bool:
    if r < 8:
        return False
    s = r - 7
    cost = Decimal(s) * SQRT[2] + Decimal(22) / SQRT[5]
    score = s * s + 12 * s + 38
    for d in ALL_DS:
        q = int((cost * SQRT[d]).to_integral_value(rounding=ROUND_FLOOR))
        if homogeneous_tail_score(d, q) >= score:
            return False
    for d in DS:
        phase = fractional(Decimal(r) * Decimal(2 * d).sqrt())
        if phase < DELTA * SQRT[d]:
            return False
    return True


def threshold_gap(r: int) -> Decimal:
    m = (r - 1) ** 2 + 3
    return Decimal(r) * SQRT[2] - (Decimal(1) + (Decimal(1) + Decimal(8 * m)).sqrt()) / Decimal(2)


def _is_x4_successor(current: dict[str, object], successor: dict[str, object], r: int) -> bool:
    score = r * r - 2 * r + 3
    types = current["construction"].get("types", [])
    type_signature = sorted(
        (
            item["coordinate"]["kind"],
            int(item["coordinate"].get("radicand", -1)),
            int(item["coordinate"].get("numerator", -1)),
            int(item["multiplicity"]),
        )
        for item in types
    )
    is_x4 = (
        current["kind"] == "mixed_radical_types"
        and len(types) == 3
        and type_signature
        == sorted(
            [
                ("sqrt", 5, -1, 4),
                ("sqrt", 2, -1, r - 7),
                ("rational_over_sqrt", 5, 2, 1),
            ]
        )
    )
    levels = successor["construction"].get("levels", [])
    is_pure_d2 = (
        successor["kind"] == "common_denominator_levels"
        and int(successor["construction"].get("denominator", -1)) == 2
        and levels == [{"part": 2, "multiplicity": r}]
    )
    return is_x4 and is_pure_d2 and int(successor["range_start"]) == score + 1


def audit_frontier_rows(predicted: list[int], rows: Iterable[dict[str, object]]) -> dict[int, bool]:
    """Check predicted X4 rows with one-row lookahead and bounded storage."""
    by_score = {r * r - 2 * r + 3: r for r in predicted}
    result = {r: False for r in predicted}
    pending: tuple[int, dict[str, object]] | None = None
    for row in rows:
        score = int(row["candidate_score"])
        if pending is not None and score != pending[0]:
            target_score, current = pending
            result[by_score[target_score]] = _is_x4_successor(current, row, by_score[target_score])
            pending = None
        if score in by_score:
            # Match the old score-index map's last-row behavior on duplicate scores.
            result[by_score[score]] = False
            pending = (score, row)
    return result


def audit_full_frontier(predicted: list[int], path: Path) -> dict[int, bool]:
    return audit_frontier_rows(predicted, iter_jsonl_rows(path))


def main() -> None:
    root = Path("research")
    audit_limit = 1_000_000
    simple = [r for r in range(8, audit_limit + 1) if simple_window(r)]
    exact = [r for r in range(8, audit_limit + 1) if exact_six_backbone_and_empty(r)]
    if simple != exact:
        raise AssertionError(
            {
                "simple_only": sorted(set(simple) - set(exact))[:20],
                "exact_only": sorted(set(exact) - set(simple))[:20],
            }
        )

    current = [r for r in simple if r <= 10_000]
    expected_current = [1644, 3148, 3346, 4990, 5188, 5811, 8761, 8959, 9157]
    if current != expected_current:
        raise AssertionError("M<=1e8 adjacency regression failed")

    r_max_1e9 = 1 + math.isqrt(1_000_000_000 - 3)
    predicted = [r for r in simple if r <= r_max_1e9]
    frontier_path = (
        root
        / "frontier"
        / "merged_m1000000000"
        / "final_compact_v2"
        / "final_frontier_states_compact.jsonl"
    )
    observed = audit_full_frontier(predicted, frontier_path)
    if not all(observed.values()):
        raise AssertionError(
            {"missing_full_frontier_adjacencies": [r for r, ok in observed.items() if not ok]}
        )
    prediction_rows: list[dict[str, object]] = []
    for r in predicted:
        m = (r - 1) ** 2 + 3
        prediction_rows.append(
            {
                "r": r,
                "s_x4": r - 7,
                "threshold_M": m,
                "gap": str(threshold_gap(r)),
                "known_M_le_1e8": r in expected_current,
                "status": "observed_full_candidate_adjacency_M_le_1e9",
            }
        )

    out_csv = root / "patterns" / "x4_d2_adjacency_to_1e9.csv"
    with _ws.output_path(out_csv).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=prediction_rows[0].keys())
        writer.writeheader()
        writer.writerows(prediction_rows)

    density = Decimal(1)
    for d in DS:
        density *= Decimal(1) - window_threshold(d)
    differences = [right - left for left, right in zip(predicted, predicted[1:])]
    output = {
        "mechanism": "X4(s=r-7) immediately followed by r copies of sqrt(2)",
        "cost_interval_width": str(DELTA),
        "window_condition": {
            str(d): {
                "phase": f"fractional_part(r*sqrt({2*d}))",
                "lower_threshold": str(window_threshold(d)),
            }
            for d in DS
        },
        "condition_formula": ("{r sqrt(2d)} > sqrt(2d)-d/2 simultaneously for d=1,3,5,6,7"),
        "derivation": (
            "X4 visibility contributes a shifted phase threshold; requiring the "
            "open interval (T_X4,r sqrt(2)) to contain no six-backbone lattice "
            "cost adds delta*sqrt(d). The shifts cancel exactly, leaving "
            "sqrt(2d)-d/2."
        ),
        "audit": {
            "range": [8, audit_limit],
            "simple_window_count": len(simple),
            "exact_six_backbone_empty_count": len(exact),
            "sequences_identical": simple == exact,
            "current_M_le_1e8_regression": current,
        },
        "asymptotic_density": str(density),
        "density_count_prediction_at_r_1e6": str(density * Decimal(1_000_000)),
        "observed_count_at_r_1e6": len(simple),
        "infinity_statement": (
            "The five frequencies are rationally independent. Kronecker-Weyl "
            "therefore proves the open Beatty-window sequence is infinite with "
            "the displayed positive density. This proves infinitely many events "
            "inside the six-backbone/empty-interval model, not in the unrestricted frontier."
        ),
        "prediction_M_le_1e9": {
            "r_max": r_max_1e9,
            "count_total": len(predicted),
            "count_already_seen": len(expected_current),
            "count_new": len(predicted) - len(expected_current),
            "r_values": predicted,
            "new_r_values": [r for r in predicted if r not in expected_current],
            "largest": prediction_rows[-1],
            "blind_prediction_audit": {
                "predicted_count": len(predicted),
                "observed_count": sum(observed.values()),
                "false_positives": [r for r, ok in observed.items() if not ok],
                "result": "29/29 exact hits in the completed compact candidate union",
            },
        },
        "pell_return_structure": {
            "successive_gap_distribution_to_1e9": dict(Counter(differences).most_common()),
            "dominant_gap": 198,
            "identity": "485^2-6*198^2=1",
            "dominant_gap_count": differences.count(198),
        },
        "gap_limit": {
            "formula": "sqrt(2)-1/2",
            "decimal": str(SQRT[2] - Decimal(1) / Decimal(2)),
            "largest_predicted_M_le_1e9_gap": prediction_rows[-1]["gap"],
        },
        "warning": (
            "All 29 rows are now observed in the completed M<=1e9 compact candidate "
            "union. This is a strong blind-prediction validation, but the union is "
            "still not a proof over every common tail, mixed radical, or real vector."
        ),
    }
    out_json = root / "patterns" / "x4_d2_adjacency_predict.json"
    _ws.output_path(out_json).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
