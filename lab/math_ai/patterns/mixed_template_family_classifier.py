"""Automatically classify every mixed platform in the M<=1e9 v2 frontier.

The normalized signature keeps the multiplicities of sqrt(2), sqrt(5), and
the optional 2/sqrt(5) tail.  It discovers eight one-parameter families with
100% coverage, derives their exact score/cost formulae, compares visibility
against the six homogeneous single-tail backbones, and records systematic
score-minus-one fillers.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, ROUND_FLOOR, getcontext
from pathlib import Path

from math_ai.patterns.family_envelope import homogeneous_tail_score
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
DS = (1, 2, 3, 5, 6, 7)
SQRT = {d: Decimal(d).sqrt() for d in (1, 2, 3, 5, 6, 7, 10, 80)}


@dataclass(frozen=True, slots=True)
class Family:
    name: str
    variable_square: int
    fixed_sqrt2: int
    fixed_sqrt5: int
    tail2_over_sqrt5: bool
    score_quadratic_twice: int
    score_linear_twice: int
    score_constant_twice: int
    cost_formula: str
    score_formula: str
    filler: str

    def score(self, n: int) -> int:
        twice = (
            self.score_quadratic_twice * n * n
            + self.score_linear_twice * n
            + self.score_constant_twice
        )
        assert twice % 2 == 0
        return twice // 2

    def fixed_cost(self) -> Decimal:
        value = Decimal(self.fixed_sqrt2) * SQRT[2]
        value += Decimal(self.fixed_sqrt5) * SQRT[5]
        if self.tail2_over_sqrt5:
            value += Decimal(2) / SQRT[5]
        return value


FAMILIES = (
    Family(
        "X3",
        2,
        0,
        3,
        True,
        2,
        18,
        42,
        "n*sqrt(2)+17/sqrt(5)",
        "n^2+9n+21",
        "d2 q=2n+10 has score S-1",
    ),
    Family(
        "A5",
        2,
        0,
        5,
        False,
        2,
        28,
        100,
        "n*sqrt(2)+5sqrt(5)",
        "n^2+14n+50",
        "d2 q=2n+15 has score S-1",
    ),
    Family(
        "X4",
        2,
        0,
        4,
        True,
        2,
        24,
        76,
        "n*sqrt(2)+22/sqrt(5)",
        "n^2+12n+38",
        "A5(n-1) has score S-1 and lower cost",
    ),
    Family(
        "A6",
        2,
        0,
        6,
        False,
        2,
        34,
        150,
        "n*sqrt(2)+6sqrt(5)",
        "n^2+17n+75",
        "no universal S-1 filler found; fixed two-grid S-1 is impossible",
    ),
    Family(
        "Y3",
        5,
        3,
        0,
        True,
        5,
        17,
        18,
        "n*sqrt(5)+3sqrt(2)+2/sqrt(5)",
        "(5n^2+17n+18)/2",
        "d80: 20^(n-2),16^5,5 has score S-1",
    ),
    Family(
        "B3",
        5,
        3,
        0,
        False,
        5,
        13,
        12,
        "n*sqrt(5)+3sqrt(2)",
        "(5n^2+13n+12)/2",
        "d80: 20^n,16^2,5 has score S-1",
    ),
    Family(
        "Y4",
        5,
        4,
        0,
        True,
        5,
        23,
        32,
        "n*sqrt(5)+4sqrt(2)+2/sqrt(5)",
        "(5n^2+23n+32)/2",
        "d80: 20^n,16^3,10 has score S-1 (reduces to d20)",
    ),
    Family(
        "B4",
        5,
        4,
        0,
        False,
        5,
        19,
        24,
        "n*sqrt(5)+4sqrt(2)",
        "(5n^2+19n+24)/2",
        "d80: 20^(n-2),16^5,10 has score S-1 (reduces to d20)",
    ),
)
BY_NAME = {family.name: family for family in FAMILIES}


def extract_signature(row: dict[str, object]) -> tuple[int, int, bool] | None:
    r2 = r5 = 0
    tail = False
    for item in row["construction"].get("types", []):
        coordinate = item["coordinate"]
        multiplicity = int(item["multiplicity"])
        if coordinate["kind"] == "sqrt" and int(coordinate["radicand"]) == 2:
            r2 = multiplicity
        elif coordinate["kind"] == "sqrt" and int(coordinate["radicand"]) == 5:
            r5 = multiplicity
        elif (
            coordinate["kind"] == "rational_over_sqrt"
            and int(coordinate["radicand"]) == 5
            and int(coordinate["numerator"]) == 2
            and multiplicity == 1
        ):
            tail = True
        else:
            return None
    return r2, r5, tail


def classify(signature: tuple[int, int, bool]) -> tuple[str, int] | None:
    r2, r5, tail = signature
    mapping = {
        (3, True): "X3",
        (5, False): "A5",
        (4, True): "X4",
        (6, False): "A6",
    }
    forward = mapping.get((r5, tail))
    if forward is not None and r2 >= r5:
        return forward, r2
    reverse_mapping = {
        (3, True): "Y3",
        (3, False): "B3",
        (4, True): "Y4",
        (4, False): "B4",
    }
    reverse = reverse_mapping.get((r2, tail))
    if reverse is not None and r5 > r2:
        return reverse, r5
    return None


def family_limit(family: Family) -> int:
    n = 0
    while family.score(n + 1) <= 1_000_000_000:
        n += 1
    return n


def six_backbone_visible(family: Family, n: int) -> bool:
    cost = Decimal(n) * SQRT[family.variable_square] + family.fixed_cost()
    score = family.score(n)
    return all(
        homogeneous_tail_score(
            d,
            int((cost * SQRT[d]).to_integral_value(rounding=ROUND_FLOOR)),
        )
        < score
        for d in DS
    )


def density_data(family: Family) -> dict[str, object]:
    # If S=A n^2+B n+C with A=a/2, the asymptotic boundary is
    # n*sqrt(ad)+B*sqrt(d/a)+d/2.  Hence the phase threshold below.
    a = family.variable_square
    linear_b = Decimal(family.score_linear_twice) / Decimal(2)
    fixed = family.fixed_cost()
    thresholds: dict[int, Decimal] = {}
    active: list[int] = []
    constant_phase: list[int] = []
    for d in DS:
        value = (
            fixed * SQRT[d] - linear_b * (Decimal(d) / Decimal(a)).sqrt() - Decimal(d) / Decimal(2)
        )
        thresholds[d] = value
        if math.isqrt(a * d) ** 2 == a * d:
            constant_phase.append(d)
        elif Decimal(0) < value < Decimal(1):
            active.append(d)
    density = Decimal(1)
    for d in active:
        density *= Decimal(1) - thresholds[d]
    return {
        "phase_formula": f"fractional_part(n*sqrt({a}d)+C*sqrt(d))",
        "threshold_formula": "C*sqrt(d)-B*sqrt(d/a)-d/2",
        "thresholds": {str(d): str(value) for d, value in thresholds.items()},
        "active_independent_dimensions": active,
        "constant_phase_dimensions": constant_phase,
        "formal_density": str(density),
        "density_times_parameter_limit": str(density * Decimal(family_limit(family))),
    }


def verify_reverse_fillers() -> dict[str, object]:
    templates = {
        "B3": (0, (16, 16, 5)),
        "Y3": (-2, (16, 16, 16, 16, 16, 5)),
        "B4": (-2, (16, 16, 16, 16, 16, 10)),
        "Y4": (0, (16, 16, 16, 10)),
    }
    result: dict[str, object] = {}
    for name, (shift, tail) in templates.items():
        family = BY_NAME[name]
        # Compare the constant term after matching the n coefficient.
        f_value = sum(value // 4 for value in tail)
        tail_a = sum(
            tail[i] * tail[j] // 80 for i in range(len(tail)) for j in range(i + 1, len(tail))
        )
        common_constant = 5 * shift * (shift - 1) // 2 + shift * f_value + tail_a
        family_constant = family.score_constant_twice // 2
        offset = 20 * shift + sum(tail)
        exact_cost_offset = Decimal(family.fixed_sqrt2) * Decimal(4) * SQRT[10] + (
            Decimal(8) if family.tail2_over_sqrt5 else Decimal(0)
        )
        assert Decimal(f_value + 5 * shift) == (
            Decimal(family.score_linear_twice) / Decimal(2) + Decimal("2.5")
        )
        assert family_constant - common_constant == 1
        assert Decimal(offset) < exact_cost_offset
        result[name] = {
            "d": 80,
            "main_20_multiplicity": f"n{shift:+d}",
            "tail": list(tail),
            "numerator": f"20n+{offset}",
            "score_deficit": 1,
            "strict_cost_offset_inequality": f"{offset}<{exact_cost_offset}",
        }
    return result


def main() -> None:
    groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    anomalies: list[dict[str, object]] = []
    total_mixed = 0
    for row in iter_jsonl_rows(FRONTIER):
        if row["kind"] != "mixed_radical_types":
            continue
        total_mixed += 1
        signature = extract_signature(row)
        assigned = classify(signature) if signature is not None else None
        if assigned is None:
            anomalies.append(
                {
                    "score": int(row["candidate_score"]),
                    "expression": row["cost_expression"],
                    "signature": signature,
                }
            )
            continue
        name, parameter = assigned
        if BY_NAME[name].score(parameter) != int(row["candidate_score"]):
            raise AssertionError((name, parameter, row))
        groups[name].append({"parameter": parameter, "row": row})

    family_rows: list[dict[str, object]] = []
    for family in FAMILIES:
        records = groups[family.name]
        observed = {int(record["parameter"]) for record in records}
        limit = family_limit(family)
        six = {n for n in range(1, limit + 1) if six_backbone_visible(family, n)}
        if observed - six:
            raise AssertionError((family.name, "observed outside six backbone", observed - six))
        first, last = records[0], records[-1]
        density = density_data(family)
        family_rows.append(
            {
                "family": family.name,
                "normalized_signature": {
                    "variable_square": family.variable_square,
                    "fixed_sqrt2": family.fixed_sqrt2,
                    "fixed_sqrt5": family.fixed_sqrt5,
                    "tail_2_over_sqrt5": family.tail2_over_sqrt5,
                },
                "count": len(records),
                "coverage_fraction": len(records) / total_mixed,
                "parameter_min": min(observed),
                "parameter_max": max(observed),
                "parameter_limit_from_score_le_1e9": limit,
                "first_visible": {
                    "parameter": first["parameter"],
                    "range_start": int(first["row"]["range_start"]),
                    "score": int(first["row"]["candidate_score"]),
                    "expression": first["row"]["cost_expression"],
                },
                "last_visible": {
                    "parameter": last["parameter"],
                    "range_start": int(last["row"]["range_start"]),
                    "score": int(last["row"]["candidate_score"]),
                    "expression": last["row"]["cost_expression"],
                },
                "cost_formula": family.cost_formula,
                "score_formula": family.score_formula,
                "six_backbone_visible_count": len(six),
                "observed_count": len(observed),
                "six_backbone_points_preempted_by_richer_families": sorted(six - observed),
                "density": density,
                "S_minus_1_filler": family.filler,
            }
        )

    output = {
        "frontier": str(FRONTIER),
        "total_mixed_platforms": total_mixed,
        "classified_count": sum(len(rows) for rows in groups.values()),
        "classification_coverage": sum(len(rows) for rows in groups.values()) / total_mixed,
        "family_count": len(groups),
        "families": family_rows,
        "unclassified_anomalies": anomalies,
        "reverse_family_exact_S_minus_1_d80_templates": verify_reverse_fillers(),
        "joint_hole_conclusion": (
            "Seven of the eight recurrent families have an explicit universal "
            "cheaper score-minus-one filler. A6 is the only family left as a "
            "systematic candidate length-two platform mechanism."
        ),
        "evidence_scope": (
            "Formulae and displayed fillers are exact. Six-backbone counts are "
            "exact within that restricted model. Density products are limiting "
            "Kronecker-window predictions; frontier visibility remains conditional "
            "on the enumerated candidate union."
        ),
    }
    out = ROOT / "patterns" / "mixed_template_family_classifier.json"
    _ws.output_path(out).write_text(
        json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
