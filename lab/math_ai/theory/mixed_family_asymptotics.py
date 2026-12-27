"""Infer one-growing-block asymptotics from the recorded mixed candidate stream."""

from __future__ import annotations

from math_ai import workspace as _ws

from ._io import iter_jsonl, write_json

from collections import defaultdict
from decimal import Decimal, localcontext
import json

INPUT = _ws.data_dir("frontier") / "external_t3000_candidates.jsonl"
OUTPUT = _ws.data_dir("results") / "mixed_family_asymptotics.json"


def coordinate_value(coordinate: dict, precision: int = 80) -> Decimal:
    with localcontext() as context:
        context.prec = precision
        if coordinate["kind"] == "sqrt":
            return Decimal(int(coordinate["radicand"])).sqrt()
        if coordinate["kind"] == "rational_over_sqrt":
            return (
                Decimal(int(coordinate["numerator"])) / Decimal(int(coordinate["radicand"])).sqrt()
            )
    raise ValueError(coordinate)


def coordinate_key(coordinate: dict) -> tuple:
    return tuple(sorted(coordinate.items()))


def main() -> None:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    skipped = []
    input_rows = 0
    for row in iter_jsonl(INPUT):
        input_rows += 1
        construction = row["construction"]
        types = construction["types"]
        candidates = [
            (int(item["multiplicity"]), index)
            for index, item in enumerate(types)
            if item["coordinate"]["kind"] == "sqrt" and int(item["multiplicity"]) >= 10
        ]
        if not candidates:
            skipped.append(row["score"])
            continue
        growing_multiplicity, growing_index = max(candidates)
        fixed_total = sum(
            int(item["multiplicity"]) for i, item in enumerate(types) if i != growing_index
        )
        if fixed_total > 10:
            skipped.append(row["score"])
            continue
        fixed_signature = tuple(
            sorted(
                (coordinate_key(item["coordinate"]), int(item["multiplicity"]))
                for i, item in enumerate(types)
                if i != growing_index
            )
        )
        key = (coordinate_key(types[growing_index]["coordinate"]), fixed_signature)
        groups[key].append({"row": row, "growing_index": growing_index, "s": growing_multiplicity})

    output_groups = []
    for key, members in groups.items():
        example = members[0]
        row = example["row"]
        types = row["construction"]["types"]
        grow = example["growing_index"]
        weights = {
            (int(i), int(j)): int(w) for i, j, w in row["construction"]["type_floor_weights"]
        }
        d = weights[(grow, grow)]
        cross_sum = 0
        fixed_score = 0
        fixed_cost = Decimal(0)
        for i, item in enumerate(types):
            if i == grow:
                continue
            multiplicity = int(item["multiplicity"])
            fixed_cost += multiplicity * coordinate_value(item["coordinate"])
            pair = (min(i, grow), max(i, grow))
            cross_sum += multiplicity * weights[pair]
            if multiplicity >= 2:
                fixed_score += weights[(i, i)] * multiplicity * (multiplicity - 1) // 2
        fixed_indices = [i for i in range(len(types)) if i != grow]
        for offset, i in enumerate(fixed_indices):
            mi = int(types[i]["multiplicity"])
            for j in fixed_indices[offset + 1 :]:
                mj = int(types[j]["multiplicity"])
                fixed_score += weights[(min(i, j), max(i, j))] * mi * mj

        failures = []
        observed = []
        with localcontext() as context:
            context.prec = 80
            root_d = Decimal(d).sqrt()
            linear = Decimal(cross_sum) - Decimal(d) / 2
            gap_limit = fixed_cost - linear / root_d - Decimal(1) / 2
            for member in members:
                s = member["s"]
                predicted = d * s * (s - 1) // 2 + cross_sum * s + fixed_score
                if predicted != int(member["row"]["score"]):
                    failures.append(
                        {"s": s, "predicted": predicted, "actual": member["row"]["score"]}
                    )
                observed.append(s)
        output_groups.append(
            {
                "growing_coordinate": dict(key[0]),
                "fixed_signature": [
                    {"coordinate": dict(coordinate), "multiplicity": multiplicity}
                    for coordinate, multiplicity in key[1]
                ],
                "self_floor_weight": d,
                "cross_linear_sum": cross_sum,
                "fixed_score": fixed_score,
                "score_formula": f"{d}*C(s,2)+{cross_sum}*s+{fixed_score}",
                "fixed_cost_decimal": str(fixed_cost),
                "asymptotic_gap_to_L": str(gap_limit),
                "visible_event_count": len(members),
                "visible_s_min": min(observed),
                "visible_s_max": max(observed),
                "visible_s": sorted(observed),
                "formula_failures": failures,
            }
        )
    output_groups.sort(key=lambda row: Decimal(row["asymptotic_gap_to_L"]), reverse=True)
    result = {
        "input_rows": input_rows,
        "classified_rows": sum(row["visible_event_count"] for row in output_groups),
        "skipped_scores": skipped,
        "one_growing_block_families": output_groups,
        "interpretation": "For M=d*C(s,2)+Cs+K and T=s*sqrt(d)+A, T-L(M) tends to A-(C-d/2)/sqrt(d)-1/2.",
    }
    write_json(OUTPUT, result, indent=2)
    print(
        json.dumps(
            {"input_rows": input_rows, "groups": len(output_groups), "top": output_groups[:10]},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
