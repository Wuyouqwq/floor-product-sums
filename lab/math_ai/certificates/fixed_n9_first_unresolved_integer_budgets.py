"""Exact closure of the first unresolved integer budgets for fixed n=9.

The general balanced-integer theorem already covers every residue satisfying
``r(9-r) <= 18``.  The first missing residues are therefore k=13 and k=14
(r=4,5).  This script proves that the balanced integer vectors are still
optimal:

    F(9,13) = 74,    F(9,14) = 86.

Only integer arithmetic and rational upper bounds for square roots are used in
the certificate.  The two k=13 fixed graphs are closed by explicit exact KKT
certificates, while the thirteen k=14 shifted graphs are all excluded by a
single vertex-degree inequality.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from fractions import Fraction
from math import isqrt
import json
from pathlib import Path

N = 9
EDGES = tuple((i, j) for i in range(N) for j in range(i + 1, N))
ROOT_SCALE = 10**15


def shifted_high_graphs(high_edge_count: int) -> list[tuple[int, ...]]:
    """Enumerate shifted/Ferrers 0-1 upper-triangular graphs."""

    values: dict[tuple[int, int], int] = {}
    output: list[tuple[int, ...]] = []

    def visit(index: int, remaining: int) -> None:
        if index == len(EDGES):
            if remaining == 0:
                output.append(tuple(values[edge] for edge in EDGES))
            return
        left = len(EDGES) - index
        if remaining < 0 or remaining > left:
            return
        i, j = EDGES[index]
        upper = 1
        if j > i + 1:
            upper = min(upper, values[(i, j - 1)])
        if i > 0:
            upper = min(upper, values[(i - 1, j)])
        for value in range(min(upper, remaining), -1, -1):
            values[(i, j)] = value
            visit(index + 1, remaining - value)
        values.pop((i, j), None)

    visit(0, high_edge_count)
    return output


def degree_sequence(graph: tuple[int, ...]) -> tuple[int, ...]:
    degrees = [0] * N
    for (i, j), value in zip(EDGES, graph):
        if value:
            degrees[i] += 1
            degrees[j] += 1
    return tuple(degrees)


def ceil_sqrt_scaled(integer: int, scale: int = ROOT_SCALE) -> int:
    """Return ceil(scale*sqrt(integer)) using integer arithmetic."""

    square = integer * scale * scale
    lower = isqrt(square)
    return lower if lower * lower == square else lower + 1


def certify_k14_degree_sequence(degrees: tuple[int, ...]) -> dict[str, object]:
    # If T=14, then x_i(14-x_i) >= 16+d_i.  The variance bound gives
    # x_i<=2, hence x_i >= 7-sqrt(33-d_i).  It remains to certify
    # sum_i sqrt(33-d_i) < 49.
    upper_terms = tuple(ceil_sqrt_scaled(33 - degree) for degree in degrees)
    assert all(
        value * value >= (33 - degree) * ROOT_SCALE**2
        for value, degree in zip(upper_terms, degrees)
    )
    upper_sum = sum(upper_terms)
    assert upper_sum < 49 * ROOT_SCALE
    return {
        "degree_sequence": list(degrees),
        "sqrt_upper_scale": ROOT_SCALE,
        "sqrt_upper_numerators": list(upper_terms),
        "sqrt_upper_sum_numerator": upper_sum,
        "strict_margin_numerator_below_49": 49 * ROOT_SCALE - upper_sum,
    }


def verify_k13_exact_kkt(graphs: list[tuple[int, ...]]) -> list[dict[str, object]]:
    assert len(graphs) == 2
    high_sets = [frozenset(edge for edge, value in zip(EDGES, graph) if value) for graph in graphs]
    star = frozenset({(0, 1), (0, 2), (0, 3)})
    triangle = frozenset({(0, 1), (0, 2), (1, 2)})
    assert set(high_sets) == {star, triangle}

    rows: list[dict[str, object]] = []

    # Star: x=(3/sqrt(2),sqrt(2)^8).  Positive multipliers are
    # center--A: sqrt(2)/2, A--A: sqrt(2)/4, B--B: sqrt(2)/4.
    # All stationarity checks reduce to rational coefficients of sqrt(2).
    x_coeff = [Fraction(3, 2)] + [Fraction(1)] * 8
    lambdas: dict[tuple[int, int], Fraction] = {}
    for j in (1, 2, 3):
        lambdas[(0, j)] = Fraction(1, 2)
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            if i < j:
                lambdas[(i, j)] = Fraction(1, 4)
    for i in range(4, 9):
        for j in range(i + 1, 9):
            lambdas[(i, j)] = Fraction(1, 4)
    incident = [Fraction(0)] * 9
    for (i, j), value in lambdas.items():
        incident[i] += value
        incident[j] += value
    assert incident == x_coeff
    # Every positive multiplier is on an exact-product edge.
    for edge in lambdas:
        i, j = edge
        product = 2 * x_coeff[i] * x_coeff[j]
        demand = 3 if edge in star else 2
        assert product == demand
    assert Fraction(19 * 19, 2) > 13 * 13
    rows.append(
        {
            "type": "three-edge star",
            "high_edges": [list(edge) for edge in sorted(star)],
            "x": ["3/sqrt(2)"] + ["sqrt(2)"] * 8,
            "cost": "19/sqrt(2)",
            "cost_square": "361/2",
            "kkt": "center-A sqrt(2)/2; A-A and B-B sqrt(2)/4; all other multipliers zero",
        }
    )

    # Triangle: x=(sqrt(3)^3,sqrt(2)^6), with uniform clique multipliers.
    # Stationarity is immediate: 2*(sqrt(3)/2)=sqrt(3) and
    # 5*(sqrt(2)/5)=sqrt(2).  Cross products sqrt(6)>2 are slack.
    assert 6 > 4
    # (3 sqrt(3)+6 sqrt(2))^2=99+36 sqrt(6)>169 because 36sqrt(6)>70.
    assert 36 * 36 * 6 > 70 * 70
    rows.append(
        {
            "type": "three-edge triangle",
            "high_edges": [list(edge) for edge in sorted(triangle)],
            "x": ["sqrt(3)"] * 3 + ["sqrt(2)"] * 6,
            "cost": "3sqrt(3)+6sqrt(2)",
            "cost_square": "99+36sqrt(6)",
            "kkt": "K3 edges sqrt(3)/2; K6 edges sqrt(2)/5; cross multipliers zero",
        }
    )
    return rows


def balanced_score(k: int) -> int:
    q, r = divmod(k, N)
    parts = [q + 1] * r + [q] * (N - r)
    return sum(parts[i] * parts[j] for i, j in EDGES)


def main() -> None:
    graphs13 = shifted_high_graphs(3)
    graphs14 = shifted_high_graphs(15)
    assert len(graphs13) == 2
    assert len(graphs14) == 13

    k13_kkt = verify_k13_exact_kkt(graphs13)
    degree_rows = [certify_k14_degree_sequence(degree_sequence(graph)) for graph in graphs14]

    assert balanced_score(13) == 74
    assert balanced_score(14) == 86

    result = {
        "theorem": {"F(9,13)": 74, "F(9,14)": 86},
        "continuous_upper_values": {
            "k=13": "676/9 = 75+1/9",
            "k=14": "784/9 = 87+1/9",
        },
        "near_equality_reduction": {
            "identity": "V/2 + E = 1/9",
            "pair_product_interval": "((k-sqrt(7))/9)^2 <= x_i*x_j <= ((k+sqrt(7))/9)^2",
            "consequence": "all 36 floor weights are 2 or 3",
            "high_edge_counts": {"k=13": 3, "k=14": 15},
        },
        "k13": {
            "shifted_graph_count": len(graphs13),
            "degree_sequences": [list(degree_sequence(graph)) for graph in graphs13],
            "exact_kkt_closures": k13_kkt,
        },
        "k14": {
            "shifted_graph_count": len(graphs14),
            "distinct_degree_sequence_count": len({degree_sequence(g) for g in graphs14}),
            "degree_certificates": degree_rows,
            "degree_inequality": "x_i >= 7-sqrt(33-d_i); every listed lower-root sum is >14",
        },
        "certificate_arithmetic": (
            "integer-only enumeration plus rational upper bounds to all square roots"
        ),
        "status": "PASS",
    }
    output = _ws.data_dir("verify") / "fixed_n9_first_unresolved_integer_budgets.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "theorem": result["theorem"],
                "k13_graphs": len(graphs13),
                "k14_graphs": len(graphs14),
                "minimum_k14_root_margin_numerator": min(
                    row["strict_margin_numerator_below_49"] for row in degree_rows
                ),
                "root_scale": ROOT_SCALE,
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
