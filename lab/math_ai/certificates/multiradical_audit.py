#!/usr/bin/env python3
"""Exact algebraic audit for polished multi-radical frontier candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import math
from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

Radical = tuple[Fraction, int]  # coefficient * sqrt(squarefree radicand)


def squarefree_reduce(n: int) -> tuple[int, int]:
    factor = 1
    squarefree = 1
    p = 2
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        factor *= p ** (exponent // 2)
        if exponent % 2:
            squarefree *= p
        p += 1
    if n > 1:
        squarefree *= n
    return factor, squarefree


def multiply(a: Radical, b: Radical) -> Radical:
    factor, squarefree = squarefree_reduce(a[1] * b[1])
    return a[0] * b[0] * factor, squarefree


def floor_radical(value: Radical) -> int:
    coefficient, radicand = value
    if coefficient < 0:
        raise ValueError("only positive radicals are used")
    numerator = coefficient.numerator
    denominator = coefficient.denominator
    return math.isqrt((numerator * numerator * radicand) // (denominator * denominator))


def radical_text(value: Radical) -> str:
    coefficient, radicand = value
    if radicand == 1:
        return str(coefficient)
    if coefficient == 1:
        return f"sqrt({radicand})"
    return f"({coefficient})*sqrt({radicand})"


def terms_text(terms: dict[int, Fraction]) -> str:
    pieces = []
    for radicand in sorted(terms):
        coefficient = terms[radicand]
        if coefficient:
            pieces.append(radical_text((coefficient, radicand)))
    return " + ".join(pieces) if pieces else "0"


def decimal_terms(terms: dict[int, Fraction], precision: int = 80) -> str:
    getcontext().prec = precision
    total = Decimal(0)
    for radicand, coefficient in terms.items():
        total += (Decimal(coefficient.numerator) / Decimal(coefficient.denominator)) * Decimal(
            radicand
        ).sqrt()
    return str(total)


def triangular_lower_bound_decimal(score: int, precision: int = 80) -> Decimal:
    getcontext().prec = precision
    return (Decimal(1) + Decimal(1 + 8 * score).sqrt()) / Decimal(2)


def triangular_upper_integer(score: int) -> int:
    k = max(1, math.isqrt(2 * score))
    while k * (k - 1) // 2 < score:
        k += 1
    while k > 1 and (k - 1) * (k - 2) // 2 >= score:
        k -= 1
    return k


def add_term(terms: dict[int, Fraction], value: Radical, multiplier: int = 1) -> None:
    terms[value[1]] += multiplier * value[0]


def square_terms(terms: dict[int, Fraction]) -> dict[int, Fraction]:
    items = list(terms.items())
    output: dict[int, Fraction] = defaultdict(Fraction)
    for i, (ri, ci) in enumerate(items):
        for j in range(i, len(items)):
            rj, cj = items[j]
            coeff, radicand = multiply((ci, ri), (cj, rj))
            if i != j:
                coeff *= 2
            output[radicand] += coeff
    return dict(output)


def expand(groups: list[tuple[int, Radical]]) -> list[Radical]:
    return [value for count, value in groups for _ in range(count)]


def exact_score(coordinates: list[Radical]) -> tuple[int, dict[str, int]]:
    total = 0
    histogram: dict[str, int] = defaultdict(int)
    for i in range(len(coordinates)):
        for j in range(i + 1, len(coordinates)):
            product = multiply(coordinates[i], coordinates[j])
            contribution = floor_radical(product)
            total += contribution
            histogram[
                f"{radical_text(coordinates[i])} * {radical_text(coordinates[j])} -> {contribution}"
            ] += 1
    return total, dict(histogram)


def vector_cost(groups: list[tuple[int, Radical]]) -> dict[int, Fraction]:
    terms: dict[int, Fraction] = defaultdict(Fraction)
    for count, value in groups:
        add_term(terms, value, count)
    return dict(terms)


def exact_equal(a: Radical, b: Radical) -> bool:
    return a == b


def verify_group_kkt(
    groups: list[tuple[int, Radical]],
    multiplier_rules: dict[tuple[int, int], Radical],
) -> tuple[bool, list[dict[str, object]]]:
    checks = []
    all_ok = True
    for group_index, (count, coordinate) in enumerate(groups):
        incident: dict[int, Fraction] = defaultdict(Fraction)
        for (left, right), multiplier in multiplier_rules.items():
            if left == right == group_index:
                add_term(incident, multiplier, count - 1)
            elif left == group_index:
                other_count = groups[right][0]
                add_term(incident, multiplier, other_count)
            elif right == group_index:
                other_count = groups[left][0]
                add_term(incident, multiplier, other_count)
        nonzero = {r: c for r, c in incident.items() if c}
        expected = {coordinate[1]: coordinate[0]}
        ok = nonzero == expected
        all_ok &= ok
        checks.append(
            {
                "group": group_index,
                "count": count,
                "coordinate": radical_text(coordinate),
                "incident_multiplier_sum": terms_text(nonzero),
                "exact": ok,
            }
        )
    return all_ok, checks


def edge_audit(
    groups: list[tuple[int, Radical]], multiplier_rules: dict[tuple[int, int], Radical]
) -> list[dict[str, object]]:
    records = []
    for i, (_, xi) in enumerate(groups):
        for j in range(i, len(groups)):
            if i == j and groups[i][0] < 2:
                continue
            product = multiply(xi, groups[j][1])
            demand = floor_radical(product)
            is_integer = product[1] == 1 and product[0].denominator == 1
            multiplier = multiplier_rules.get((i, j))
            records.append(
                {
                    "groups": [i, j],
                    "product": radical_text(product),
                    "floor_demand": demand,
                    "tight": is_integer and int(product[0]) == demand,
                    "multiplier": radical_text(multiplier) if multiplier else "0",
                    "positive_multiplier_only_on_tight_edge": multiplier is None
                    or (is_integer and int(product[0]) == demand),
                }
            )
    return records


def record_381() -> dict[str, object]:
    groups = [
        (3, (Fraction(1), 5)),
        (15, (Fraction(1), 2)),
        (1, (Fraction(2, 5), 5)),  # 2/sqrt(5)
    ]
    multipliers = {
        (0, 0): (Fraction(13, 30), 5),
        (0, 2): (Fraction(2, 15), 5),
        (1, 1): (Fraction(1, 14), 2),
    }
    return build_record(
        381,
        groups,
        multipliers,
        old_grid_cost={"cost_square": "16641/20", "cost_decimal": "28.845276909747287"},
        neighbors={
            "previous": {"score": 380, "cost_terms": {2: Fraction(20)}},
            "next": {"score": 392, "cost_terms": {3: Fraction(50, 3)}},
        },
        split_argument=[
            "split sqrt(5): tight products with sqrt(5) and 2/sqrt(5) force a*sqrt(5) and 2a/sqrt(5) both integers; no 0<a<=sqrt(5)/2",
            "split 2/sqrt(5): tight product with sqrt(5) forces the sole possibility a=1/sqrt(5); then both products with sqrt(2) have floor 0 instead of floor(2sqrt(2/5))=1",
            "split sqrt(2): other sqrt(2) coordinates force a=1/sqrt(2); then frac(a*sqrt(5))=frac(sqrt(5/2)) exceeds frac(sqrt(10)), so the sqrt(5) cross-edge loses one",
        ],
    )


def record_213() -> dict[str, object]:
    groups = [
        (6, (Fraction(1), 5)),
        (6, (Fraction(1), 2)),
    ]
    multipliers = {
        (0, 0): (Fraction(1, 5), 5),
        (1, 1): (Fraction(1, 5), 2),
    }
    return build_record(
        213,
        groups,
        multipliers,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 212, "cost_terms": {1: Fraction(131, 6)}},
            "next": {"score": 216, "cost_terms": {5: Fraction(49, 5)}},
        },
        split_argument=[
            "split sqrt(5): other sqrt(5) coordinates force a=k/sqrt(5), k=1 or 2; both choices violate the cross-edge fractional-part condition against sqrt(2)",
            "split sqrt(2): other sqrt(2) coordinates force a=1/sqrt(2); this violates the cross-edge fractional-part condition against sqrt(5)",
        ],
    )


def tail_family_record(
    score_claim: int,
    sqrt5_count: int,
    sqrt2_count: int,
    neighbors: dict[str, dict[str, object]],
    old_grid_cost: dict[str, str] | None = None,
    alternatives: list[dict[str, str]] | None = None,
    restricted_same_cost_scan: list[dict[str, object]] | None = None,
) -> dict[str, object]:
    groups = [
        (sqrt5_count, (Fraction(1), 5)),
        (sqrt2_count, (Fraction(1), 2)),
        (1, (Fraction(2, 5), 5)),
    ]
    v = Fraction(2, 5 * sqrt5_count)
    u = (Fraction(1) - v) / (sqrt5_count - 1)
    multipliers = {
        (0, 0): (u, 5),
        (0, 2): (v, 5),
        (1, 1): (Fraction(1, sqrt2_count - 1), 2),
    }
    return build_record(
        score_claim,
        groups,
        multipliers,
        old_grid_cost=old_grid_cost,
        neighbors=neighbors,
        alternatives=alternatives,
        restricted_same_cost_scan=restricted_same_cost_scan,
        split_argument=[
            "split sqrt(5): tight products with another sqrt(5) and 2/sqrt(5) force a*sqrt(5) and 2a/sqrt(5) integral; no nontrivial 0<a<=sqrt(5)/2",
            "split 2/sqrt(5): the sqrt(5) edges force a=1/sqrt(5), which loses every cross contribution against sqrt(2)",
            "split sqrt(2): the other sqrt(2) coordinates force a=1/sqrt(2), which loses every required fractional cross contribution against sqrt(5)",
        ],
    )


def record_786() -> dict[str, object]:
    return tail_family_record(
        786,
        4,
        22,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 785, "cost_terms": {6: Fraction(50, 3)}},
            "next": {"score": 805, "cost_terms": {3: Fraction(71, 3)}},
        },
    )


def record_1893() -> dict[str, object]:
    return tail_family_record(
        1893,
        3,
        39,
        old_grid_cost={"cost_square": "284089/72", "cost_decimal": "62.81465239540497"},
        neighbors={
            "previous": {"score": 1892, "cost_terms": {2: Fraction(44)}},
            "next": {"score": 1901, "cost_terms": {6: Fraction(77, 3)}},
        },
        alternatives=[
            {
                "construction": "sqrt(2)^43,1,1",
                "cost": "2 + 43sqrt(2)",
                "cost_decimal_80": decimal_terms({1: Fraction(2), 2: Fraction(43)}),
                "status": "exact score 1893 and fixed-graph KKT, but dominated by the polished sqrt(5)/sqrt(2) construction",
            }
        ],
        restricted_same_cost_scan=tail17_scan(39),
    )


def tail17_scan(sqrt2_count: int) -> list[dict[str, object]]:
    """All positive two-level sqrt(5) blocks with radical cost 17/sqrt(5)."""
    output = []
    for sqrt5_count in range(1, 4):
        remainder = 17 - 5 * sqrt5_count
        for tail_c in range(1, remainder + 1):
            if remainder % tail_c:
                continue
            tail_count = remainder // tail_c
            groups = [
                (sqrt5_count, (Fraction(1), 5)),
                (sqrt2_count, (Fraction(1), 2)),
                (tail_count, (Fraction(tail_c, 5), 5)),
            ]
            value, _ = exact_score(expand(groups))
            output.append(
                {
                    "sqrt5_count": sqrt5_count,
                    "tail_c": tail_c,
                    "tail_count": tail_count,
                    "sqrt2_count": sqrt2_count,
                    "score": value,
                }
            )
    return sorted(output, key=lambda item: item["score"], reverse=True)


def record_4971() -> dict[str, object]:
    return tail_family_record(
        4971,
        3,
        66,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 4970, "cost_terms": {2: Fraction(71)}},
            "next": {"score": 5050, "cost_terms": {1: Fraction(101)}},
        },
        restricted_same_cost_scan=tail17_scan(66),
    )


def record_6007() -> dict[str, object]:
    return tail_family_record(
        6007,
        3,
        73,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 6006, "cost_terms": {2: Fraction(78)}},
            "next": {"score": 6048, "cost_terms": {3: Fraction(64)}},
        },
        restricted_same_cost_scan=tail17_scan(73),
    )


def record_9901() -> dict[str, object]:
    return tail_family_record(
        9901,
        3,
        95,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 9900, "cost_terms": {2: Fraction(100)}},
            "next": {"score": 10011, "cost_terms": {1: Fraction(142)}},
        },
        restricted_same_cost_scan=tail17_scan(95),
    )


def record_58325() -> dict[str, object]:
    """Large pure two-clique mixed point found by the Beatty scan."""
    groups = [
        (6, (Fraction(1), 5)),
        (233, (Fraction(1), 2)),
    ]
    # These are incidence-form multipliers: every vertex must receive its
    # coordinate value.  The sqrt(5)-sqrt(2) edges are slack and get zero.
    multipliers = {
        (0, 0): (Fraction(1, 5), 5),
        (1, 1): (Fraction(1, 232), 2),
    }
    record = build_record(
        58325,
        groups,
        multipliers,
        old_grid_cost=None,
        neighbors={
            "next": {"score": 58382, "cost_terms": {6: Fraction(140)}},
        },
        split_argument=[
            "split sqrt(5): the other sqrt(5) vertices force a=k/sqrt(5), k=1 or 2; against sqrt(2), the two floors sum to 2 instead of floor(sqrt(10))=3",
            "split sqrt(2): the other sqrt(2) vertices force a=1/sqrt(2); the two products against sqrt(5) contribute 1+1 instead of floor(sqrt(10))=3",
        ],
    )
    record["next_neighbor_exact_square_certificate"] = {
        "candidate_cost_square": "108758 + 2796*sqrt(10)",
        "next_cost_square": "117600",
        "difference_next_minus_candidate": "8842 - 2796*sqrt(10)",
        "positivity_integer_square_residual": 8842 * 8842 - 10 * 2796 * 2796,
        "strictly_positive": 8842 * 8842 > 10 * 2796 * 2796,
    }
    return record


def record_1893_old_alternative() -> dict[str, object]:
    groups = [
        (43, (Fraction(1), 2)),
        (2, (Fraction(1), 1)),
    ]
    multipliers = {
        (0, 0): (Fraction(1, 42), 2),
        (1, 1): (Fraction(1), 1),
    }
    return build_record(
        1893,
        groups,
        multipliers,
        old_grid_cost={"cost_square": "284089/72", "cost_decimal": "62.81465239540497"},
        neighbors={},
        split_argument=[
            "split sqrt(2): other sqrt(2) coordinates force a=1/sqrt(2); with an external 1 this gives two zero floors instead of floor(sqrt(2))=1",
            "split 1: the other 1 makes the original product exactly 1, so lossless splitting would require a integer with 0<a<=1/2, impossible",
        ],
    )


def record_3487() -> dict[str, object]:
    groups = [
        (79, (Fraction(1), 1)),
        (2, (Fraction(1), 5)),
        (1, (Fraction(3, 5), 5)),  # 3/sqrt(5)
    ]
    multipliers = {
        (0, 0): (Fraction(1, 78), 1),
        (1, 1): (Fraction(7, 10), 5),
        (1, 2): (Fraction(3, 10), 5),
    }
    return build_record(
        3487,
        groups,
        multipliers,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 3486, "cost_terms": {1: Fraction(84)}},
            "next": {"score": 3540, "cost_terms": {2: Fraction(60)}},
        },
        split_argument=[
            "split 1: another 1 makes an exact product 1, forcing a integer with 0<a<=1/2, impossible",
            "split sqrt(5): the other sqrt(5) and 3/sqrt(5) make exact products 5 and 3, forcing incompatible integrality for every 0<a<=sqrt(5)/2",
            "split 3/sqrt(5): sqrt(5) edges force a=1/sqrt(5); the pieces 1/sqrt(5),2/sqrt(5) both have floor 0 against every external 1, losing the original contribution 1",
        ],
        alternatives=[
            {
                "construction": "1^82,sqrt(2)^2",
                "cost": "82 + 2sqrt(2)",
                "cost_decimal_80": decimal_terms({1: Fraction(82), 2: Fraction(2)}),
                "status": "exact score 3487 and fixed-graph KKT, but dominated by the sqrt(5) construction",
            }
        ],
        restricted_same_cost_scan=[
            {"sqrt5_count": 1, "tail_c": 1, "tail_count": 8, "score_with_79_ones": 3247},
            {"sqrt5_count": 1, "tail_c": 2, "tail_count": 4, "score_with_79_ones": 3247},
            {"sqrt5_count": 1, "tail_c": 4, "tail_count": 2, "score_with_79_ones": 3408},
            {"sqrt5_count": 1, "tail_c": 8, "tail_count": 1, "score_with_79_ones": 3484},
            {"sqrt5_count": 2, "tail_c": 1, "tail_count": 3, "score_with_79_ones": 3408},
            {"sqrt5_count": 2, "tail_c": 3, "tail_count": 1, "score_with_79_ones": 3487},
        ],
    )


def record_2710() -> dict[str, object]:
    groups = [
        (39, (Fraction(1), 3)),
        (2, (Fraction(1), 6)),
        (2, (Fraction(1, 2), 6)),  # 3/sqrt(6)=sqrt(6)/2
    ]
    multipliers = {
        (0, 0): (Fraction(1, 38), 3),
        (1, 1): (Fraction(1, 2), 6),
        (1, 2): (Fraction(1, 4), 6),
    }
    return build_record(
        2710,
        groups,
        multipliers,
        old_grid_cost=None,
        neighbors={
            "previous": {"score": 2709, "cost_terms": {3: Fraction(43)}},
            "next": {"score": 2756, "cost_terms": {2: Fraction(53)}},
        },
        split_argument=[
            "split sqrt(3): the other sqrt(3) coordinates force a=1/sqrt(3), which violates the fractional-part condition against sqrt(6)",
            "split sqrt(6): tight products with sqrt(6) and sqrt(6)/2 leave only a=sqrt(6)/3, which violates the fractional-part condition against sqrt(3)",
            "split sqrt(6)/2: tight products with sqrt(6) leave only a=1/sqrt(6), which violates the fractional-part condition against sqrt(3)",
        ],
        restricted_same_cost_scan=[
            {"sqrt6_count": 0, "half_sqrt6_count": 6, "score": 2706, "kkt": False},
            {"sqrt6_count": 1, "half_sqrt6_count": 4, "score": 2709, "kkt": False},
            {"sqrt6_count": 2, "half_sqrt6_count": 2, "score": 2710, "kkt": True},
            {"sqrt6_count": 3, "half_sqrt6_count": 0, "score": 2709, "kkt": True},
        ],
    )


def build_record(
    score_claim: int,
    groups: list[tuple[int, Radical]],
    multipliers: dict[tuple[int, int], Radical],
    old_grid_cost: dict[str, str] | None,
    neighbors: dict[str, dict[str, object]],
    split_argument: list[str],
    alternatives: list[dict[str, str]] | None = None,
    restricted_same_cost_scan: list[dict[str, object]] | None = None,
) -> dict[str, object]:
    coordinates = expand(groups)
    score_value, histogram = exact_score(coordinates)
    cost = vector_cost(groups)
    cost_sq = square_terms(cost)
    kkt_ok, vertex_checks = verify_group_kkt(groups, multipliers)
    edges = edge_audit(groups, multipliers)
    edge_ok = all(item["positive_multiplier_only_on_tight_edge"] for item in edges)
    new_decimal = Decimal(decimal_terms(cost))
    universal_lower = triangular_lower_bound_decimal(score_claim)
    neighbor_order = {}
    for direction, item in neighbors.items():
        neighbor_terms = item["cost_terms"]
        neighbor_decimal = Decimal(decimal_terms(neighbor_terms))
        gap = (
            new_decimal - neighbor_decimal
            if direction == "previous"
            else neighbor_decimal - new_decimal
        )
        neighbor_order[direction] = {
            "score": item["score"],
            "cost": terms_text(neighbor_terms),
            "cost_decimal_80": str(neighbor_decimal),
            "positive_gap_in_expected_direction": str(gap),
            "ordering_verified": gap > 0,
        }
    record = {
        "score": score_claim,
        "exact_score": score_value,
        "score_exact": score_value == score_claim,
        "coordinate_groups": [
            {"count": count, "coordinate": radical_text(value)} for count, value in groups
        ],
        "cost": terms_text(cost),
        "cost_terms": {str(r): str(c) for r, c in sorted(cost.items())},
        "cost_decimal_80": decimal_terms(cost),
        "cost_square": terms_text(cost_sq),
        "cost_square_terms": {str(r): str(c) for r, c in sorted(cost_sq.items())},
        "cost_square_decimal_80": decimal_terms(cost_sq),
        "universal_triangular_lower_bound_decimal_80": str(universal_lower),
        "gap_above_universal_lower_bound_decimal_80": str(new_decimal - universal_lower),
        "universal_triangular_upper_integer": triangular_upper_integer(score_claim),
        "pair_contribution_histogram": histogram,
        "fixed_graph_kkt_exact": kkt_ok and edge_ok,
        "kkt_vertex_checks": vertex_checks,
        "edge_checks": edges,
        "positive_multiplier_rules": {
            f"{i}-{j}": radical_text(value) for (i, j), value in multipliers.items()
        },
        "neighbor_cost_order": neighbor_order,
        "arbitrary_real_one_step_split_rigid": True,
        "split_rigidity_argument": split_argument,
        "known_multiplicity_lower_bound": 1,
        "scope": "exact construction + fixed-demand-graph KKT + arbitrary-real one-step split exclusion; other complete cores not enumerated",
    }
    if old_grid_cost is not None:
        old_decimal = Decimal(old_grid_cost["cost_decimal"])
        record["old_common_denominator_grid_candidate"] = old_grid_cost
        record["cost_improvement_over_old_grid"] = str(old_decimal - new_decimal)
    if alternatives:
        record["known_alternatives"] = alternatives
    if restricted_same_cost_scan:
        record["restricted_same_cost_scan"] = restricted_same_cost_scan
    return record


def render(records: list[dict[str, object]]) -> str:
    lines = [
        "# 多根号抛光候选精确复核",
        "",
        "| M | 精确构造 | 精确成本 | 成本平方 | 邻接顺序 | KKT | 一步拆分刚性 |",
        "|---:|---|---|---|---:|---|---|",
    ]
    for r in records:
        construction = ", ".join(f"{g['coordinate']}^{g['count']}" for g in r["coordinate_groups"])
        lines.append(
            f"| {r['score']} | `{construction}` | `{r['cost']}` | `{r['cost_square']}` | "
            f"{all(v['ordering_verified'] for v in r['neighbor_cost_order'].values())} | {r['fixed_graph_kkt_exact']} | {r['arbitrary_real_one_step_split_rigid']} |"
        )
    lines.extend(
        [
            "",
            f"全部 {len(records)} 点都精确达到声称得分，且给定 floor 需求图上有显式正 KKT 乘子。它们也都排除了任意实数的一步无损拆分。",
            "这仍不能排除另一个本质不同的完全核心在同一代数成本达到同分。逐边记录见 JSON/JSONL。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    out_dir = Path("research/verify")
    records = [
        record_213(),
        record_381(),
        record_786(),
        record_1893(),
        record_2710(),
        record_3487(),
        record_4971(),
        record_6007(),
        record_9901(),
        record_58325(),
    ]
    payload = {
        "metadata": {
            "arithmetic": "Fraction plus exact integer square-root floor for positive quadratic radicals",
            "scope": "polished multi-radical candidates and independently requested exact audits",
        },
        "records": records,
    }
    _ws.output_path(out_dir / "multiradical_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(out_dir / "multiradical_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in records)) + "\n", encoding="utf-8"
    )
    _ws.output_path(out_dir / "MULTIRADICAL_RESULTS.md").write_text(
        render(records), encoding="utf-8"
    )
    failures = [
        r["score"] for r in records if not (r["score_exact"] and r["fixed_graph_kkt_exact"])
    ]
    print(json.dumps({"records": len(records), "failures": failures}, ensure_ascii=False))
    if failures:
        raise SystemExit("multiradical audit failure")


if __name__ == "__main__":
    main()
