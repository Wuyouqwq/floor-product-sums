#!/usr/bin/env python3
"""Close the fixed-n=4 integer-demand enumeration for M=55..100.

The cut stage is exact.  Strictly more expensive survivors use the stored
100-digit dual intervals.  Equality graphs are reconstructed over quadratic
surds and supplied with exact primal/KKT certificates.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
import hashlib
import json
import math
from pathlib import Path

HERE = _ws.data_dir("verify")

from math_ai.theory.fixed_n4_closed_form_audit import closed_cost
from math_ai.theory.fixed_n4_symmetric_polish import EDGES, symmetric_reductions
from math_ai.certificates.fixed_n4_r4_multiplicity_audit import target_data


def squarefree_split(n: int) -> tuple[int, int]:
    """Return (squarefree_part, square_root_of_square_part)."""
    if n <= 0:
        raise ValueError(n)
    remaining = n
    root = 1
    p = 2
    while p * p <= remaining:
        exponent = 0
        while remaining % p == 0:
            remaining //= p
            exponent += 1
        root *= p ** (exponent // 2)
        p += 1
    return n // (root * root), root


@dataclass(frozen=True)
class Surd:
    """A small exact Q-linear combination of square roots."""

    terms: tuple[tuple[int, Fraction], ...]

    @staticmethod
    def from_terms(raw: dict[int, Fraction]) -> "Surd":
        combined: dict[int, Fraction] = {}
        for radicand, coefficient in raw.items():
            if not coefficient:
                continue
            sf, root = squarefree_split(radicand)
            combined[sf] = combined.get(sf, Fraction()) + coefficient * root
        return Surd(tuple(sorted((key, value) for key, value in combined.items() if value)))

    @staticmethod
    def rational(value: Fraction | int) -> "Surd":
        return Surd.from_terms({1: Fraction(value)})

    @staticmethod
    def sqrt_fraction(value: Fraction) -> "Surd":
        if value <= 0:
            raise ValueError(value)
        # sqrt(p/q) = sqrt(p*q)/q.
        sf, root = squarefree_split(value.numerator * value.denominator)
        return Surd.from_terms({sf: Fraction(root, value.denominator)})

    def __add__(self, other: "Surd") -> "Surd":
        raw = dict(self.terms)
        for key, value in other.terms:
            raw[key] = raw.get(key, Fraction()) + value
        return Surd.from_terms(raw)

    def __neg__(self) -> "Surd":
        return Surd(tuple((key, -value) for key, value in self.terms))

    def __sub__(self, other: "Surd") -> "Surd":
        return self + (-other)

    def scale(self, scalar: Fraction | int) -> "Surd":
        scalar = Fraction(scalar)
        return Surd.from_terms({key: scalar * value for key, value in self.terms})

    def __mul__(self, other: "Surd") -> "Surd":
        raw: dict[int, Fraction] = {}
        for left_key, left_value in self.terms:
            for right_key, right_value in other.terms:
                key = left_key * right_key
                raw[key] = raw.get(key, Fraction()) + left_value * right_value
        return Surd.from_terms(raw)

    def decimal(self, precision: int = 140) -> Decimal:
        with localcontext() as context:
            context.prec = precision + 16
            value = sum(
                (
                    Decimal(coef.numerator) / Decimal(coef.denominator) * Decimal(rad).sqrt()
                    for rad, coef in self.terms
                ),
                Decimal(0),
            )
            context.prec = precision
            return +value

    def sign(self) -> int:
        """Exact sign for the at-most-two-radical expressions used here."""
        if not self.terms:
            return 0
        if len(self.terms) == 1:
            return 1 if self.terms[0][1] > 0 else -1
        if len(self.terms) == 2:
            (r1, c1), (r2, c2) = self.terms
            if (c1 > 0) == (c2 > 0):
                return 1 if c1 > 0 else -1
            comparison = c1 * c1 * r1 - c2 * c2 * r2
            if comparison == 0:
                return 0
            return (1 if comparison > 0 else -1) * (1 if c1 > 0 else -1)
        # This path is not expected in the certificates.  It is still guarded
        # by a very high precision separation test rather than silently rounded.
        value = self.decimal(220)
        if abs(value) < Decimal("1e-180"):
            raise ArithmeticError(f"unseparated multi-surd sign: {self}")
        return 1 if value > 0 else -1

    def floor(self) -> int:
        estimate = math.floor(self.decimal(80))
        while (self - Surd.rational(estimate)).sign() < 0:
            estimate -= 1
        while (self - Surd.rational(estimate + 1)).sign() >= 0:
            estimate += 1
        return estimate

    def text(self) -> str:
        if not self.terms:
            return "0"
        pieces = []
        for rad, coef in self.terms:
            if rad == 1:
                atom = f"{abs(coef.numerator)}" + (
                    f"/{coef.denominator}" if coef.denominator != 1 else ""
                )
            else:
                numerator = abs(coef.numerator)
                prefix = "" if numerator == 1 else str(numerator) + "*"
                atom = prefix + f"sqrt({rad})"
                if coef.denominator != 1:
                    atom = f"({atom})/{coef.denominator}"
            if not pieces:
                pieces.append(("-" if coef < 0 else "") + atom)
            else:
                pieces.append((" - " if coef < 0 else " + ") + atom)
        return "".join(pieces)


ZERO = Surd.rational(0)


def closed_surd(M: int) -> tuple[Surd, str]:
    q, residue = divmod(M, 6)
    if residue == 0:
        return Surd.sqrt_fraction(Fraction(q)).scale(4), "r0"
    if residue == 1:
        n = math.isqrt(q)
        if q <= n * (n + 1):
            d = q + n + 1
            return (
                Surd.sqrt_fraction(Fraction(d)).scale(Fraction(2 * (2 * q + n + 1), d)),
                "r1_same_square_class",
            )
        return (
            Surd.sqrt_fraction(Fraction(q - n)).scale(2)
            + Surd.sqrt_fraction(Fraction(q + n + 1)).scale(2)
        ), "r1_two_square_classes"
    if residue == 2:
        return Surd.sqrt_fraction(Fraction(4 * q + 2)).scale(2), "r2"
    if residue == 3:
        d = q + 1
        return Surd.sqrt_fraction(Fraction(d)).scale(Fraction(4 * q + 3, d)), "r3"
    if residue == 4:
        data = target_data(q)
        return Surd.sqrt_fraction(Fraction(data["d"])).scale(
            Fraction(data["N"], data["den_extra"] * data["d"])
        ), "r4_branch_" + str(data["branch"])
    return Surd.sqrt_fraction(Fraction(q + 1)).scale(4), "r5_shared_with_successor"


def candidate_vector(a: int, b: int, e: int, c: int, R: Fraction):
    """Exact vector on the reduced piece containing A^2=R."""
    R = max(Fraction(a), R)
    A = Surd.sqrt_fraction(R)
    if Fraction(b * e, 1) >= c * R:
        C = A.scale(Fraction(b, 1) / R)
        D = A.scale(Fraction(e, 1) / R)
        face = "product_sufficient"
    elif Fraction(b * b, 1) <= c * R:
        C = D = Surd.sqrt_fraction(Fraction(c))
        face = "balanced_cd"
    else:
        C = A.scale(Fraction(b, 1) / R)
        D = A.scale(Fraction(c, b))
        face = "product_deficient"
    return R, A, C, D, A.scale(2) + C + D, face


def exact_minimizer(parameters: tuple[int, int, int, int], target: Surd):
    a, b, e, c = parameters
    swapped = False
    if b < e:
        b, e = e, b
        swapped = True
    radicands = {
        Fraction(a),
        Fraction(b + e, 2),
        Fraction(b * e, c),
        Fraction(b * b, c),
        Fraction(b * b, 2 * b + c),
    }
    matches = []
    for raw_R in radicands:
        item = candidate_vector(a, b, e, c, raw_R)
        if item[4] == target:
            matches.append(item)
    if not matches:
        return None
    # Prefer a root/breakpoint with the shortest exact description.
    R, A, C, D, cost, face = min(matches, key=lambda z: (len(z[4].terms), z[0]))
    if swapped:
        C, D = D, C
    return R, A, C, D, cost, face


def solve_linear_square(matrix: list[list[Fraction]], rhs: list[Surd]) -> list[Surd] | None:
    n = len(matrix)
    augmented = [row[:] + [rhs_value] for row, rhs_value in zip(matrix, rhs)]
    for column in range(n):
        pivot = next((row for row in range(column, n) if augmented[row][column]), None)
        if pivot is None:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        factor = augmented[column][column]
        for j in range(n):
            augmented[column][j] /= factor
        augmented[column][-1] = augmented[column][-1].scale(1 / factor)
        for row in range(n):
            if row == column or not augmented[row][column]:
                continue
            factor = augmented[row][column]
            for j in range(n):
                augmented[row][j] -= factor * augmented[column][j]
            augmented[row][-1] = augmented[row][-1] - augmented[column][-1].scale(factor)
    return [row[-1] for row in augmented]


def exact_kkt(weights: tuple[int, ...], x: tuple[Surd, ...]) -> dict:
    products = tuple(x[i] * x[j] for i, j in EDGES)
    active = [
        edge
        for edge, (product, demand) in enumerate(zip(products, weights))
        if product == Surd.rational(demand)
    ]
    for size in range(1, min(4, len(active)) + 1):
        for chosen in combinations(active, size):
            incidence = [
                [Fraction(int(vertex in EDGES[edge])) for edge in chosen] for vertex in range(4)
            ]
            for rows in combinations(range(4), size):
                square = [[incidence[row][column] for column in range(size)] for row in rows]
                lambdas = solve_linear_square(square, [x[row] for row in rows])
                if lambdas is None or any(value.sign() < 0 for value in lambdas):
                    continue
                if all(
                    sum((lambdas[column] for column in range(size) if incidence[row][column]), ZERO)
                    == x[row]
                    for row in range(4)
                ):
                    return {
                        "active_edge_indices": list(chosen),
                        "positive_edge_multipliers": [value.text() for value in lambdas],
                        "stationarity_exact": True,
                        "primal_products": [product.text() for product in products],
                    }
    raise AssertionError((weights, [value.text() for value in x], active))


def matrix_from_weights(weights: tuple[int, ...]) -> list[list[int]]:
    matrix = [[0] * 4 for _ in range(4)]
    for weight, (i, j) in zip(weights, EDGES):
        matrix[i][j] = matrix[j][i] = weight
    return matrix


def infer_single_radical_vector(
    weights: tuple[int, ...], target: Surd, compact_x_float: list[float]
) -> tuple[Surd, ...] | None:
    """Reconstruct a low-support equality vector in the target square class.

    The numerical solver deletes isolated vertices.  At small M that makes the
    four-positive-variable symmetric reduction inapplicable, even though the
    exact equality vectors are especially simple.  This routine only proposes
    rational multiples of the sole radical in ``target`` and accepts a proposal
    after exact sum, primal, and KKT checks below.
    """
    if len(target.terms) != 1:
        return None
    radicand, _ = target.terms[0]
    vertices = sorted({v for demand, edge in zip(weights, EDGES) if demand for v in edge})
    if len(vertices) != len(compact_x_float):
        return None
    root = math.sqrt(radicand)
    x = [ZERO] * 4
    for vertex, numerical in zip(vertices, compact_x_float):
        coefficient = Fraction(numerical / root).limit_denominator(1_000_000)
        x[vertex] = Surd.from_terms({radicand: coefficient})
    exact_x = tuple(x)
    if sum(exact_x, ZERO) != target:
        return None
    if any(
        (exact_x[i] * exact_x[j] - Surd.rational(demand)).sign() < 0
        for demand, (i, j) in zip(weights, EDGES)
    ):
        return None
    return exact_x


def equality_certificate(
    M: int,
    weights: tuple[int, ...],
    target: Surd,
    compact_x_float: list[float] | None = None,
) -> dict:
    options = []
    matrix = matrix_from_weights(weights)
    for vertices, parameters in symmetric_reductions(matrix):
        exact = exact_minimizer(parameters, target)
        if exact is None:
            continue
        R, A, C, D, cost, face = exact
        u, v, k, ell = vertices
        x = [ZERO] * 4
        x[u] = x[v] = A
        x[k], x[ell] = C, D
        kkt = exact_kkt(weights, tuple(x))
        products = [x[i] * x[j] for i, j in EDGES]
        actual_score = sum(product.floor() for product in products)
        options.append(
            {
                "swap_symmetric_vertices": [u, v],
                "reduced_parameters_a_b_e_c": list(parameters),
                "face": face,
                "A_squared": (
                    f"{R.numerator}/{R.denominator}" if R.denominator != 1 else str(R.numerator)
                ),
                "x": [value.text() for value in x],
                "cost_exact": cost.text(),
                "actual_floor_score_of_minimizer": actual_score,
                "score_slack": actual_score - M,
                "kkt": kkt,
            }
        )
    if not options and compact_x_float is not None:
        x = infer_single_radical_vector(weights, target, compact_x_float)
        if x is not None:
            kkt = exact_kkt(weights, x)
            products = [x[i] * x[j] for i, j in EDGES]
            actual_score = sum(product.floor() for product in products)
            options.append(
                {
                    "swap_symmetric_vertices": [],
                    "reduced_parameters_a_b_e_c": [],
                    "face": "single_radical_exact_reconstruction",
                    "A_squared": None,
                    "x": [value.text() for value in x],
                    "cost_exact": sum(x, ZERO).text(),
                    "actual_floor_score_of_minimizer": actual_score,
                    "score_slack": actual_score - M,
                    "kkt": kkt,
                }
            )
    if not options:
        raise AssertionError((M, weights, target.text()))
    return min(
        options, key=lambda item: (len(item["cost_exact"]), item["reduced_parameters_a_b_e_c"])
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=55)
    parser.add_argument("--max", type=int, default=100)
    args = parser.parse_args()
    prune_path = HERE / f"fixed_n4_cut_prune_{args.min}_{args.max}.json"
    solve_path = HERE / f"fixed_n4_cut_survivor_solve_{args.min}_{args.max}.json"
    prune = json.loads(_ws.read_text(prune_path, encoding="utf-8"))["rows"]
    solved = json.loads(_ws.read_text(solve_path, encoding="utf-8"))["rows"]
    prune_by_m = {int(row["M"]): row for row in prune}
    rows = []
    mechanism_counts = Counter()
    score_slacks = Counter()
    for row in solved:
        M = int(row["M"])
        target, branch = closed_surd(M)
        decimal_target, decimal_branch = closed_cost(M, precision=120)
        assert branch == decimal_branch or branch.startswith("r4_branch_")
        assert abs(target.decimal(130) - decimal_target) < Decimal("1e-110")
        certificates = []
        for candidate in row["equal_cost_candidates"]:
            weights = tuple(candidate["weights"])
            certificate = equality_certificate(M, weights, target, candidate.get("x_float"))
            certificate["weights"] = list(weights)
            certificate["vector_orbit_key"] = sorted(certificate["x"])
            certificates.append(certificate)
            mechanism_counts[certificate["face"]] += 1
            score_slacks[certificate["score_slack"]] += 1
        p = prune_by_m[M]
        rows.append(
            {
                "M": M,
                "branch": branch,
                "closed_cost_exact": target.text(),
                "labeled_compositions": p["labeled"],
                "labeled_cut_survivors": p["labeled_cut_survivors"],
                "canonical_cut_survivors": p["canonical_cut_survivors"],
                "canonical_strict_graphs": p["canonical_cut_survivors"] - len(certificates),
                "minimum_interval_dual_margin_for_strict_graph": row[
                    "minimum_certified_dual_margin_among_non_equal_graphs"
                ],
                "equality_graph_multiplicity_up_to_isomorphism": len(certificates),
                "essential_vector_multiplicity_up_to_permutation": len(
                    {tuple(certificate["vector_orbit_key"]) for certificate in certificates}
                ),
                "equality_vector_actual_floor_scores": sorted(
                    {certificate["actual_floor_score_of_minimizer"] for certificate in certificates}
                ),
                "exact_score_optimal_vector_exists": any(
                    certificate["actual_floor_score_of_minimizer"] == M
                    for certificate in certificates
                ),
                "equality_certificates": certificates,
            }
        )

    all_margins = [
        (Decimal(row["minimum_interval_dual_margin_for_strict_graph"]), row["M"])
        for row in rows
        if row["minimum_interval_dual_margin_for_strict_graph"] is not None
    ]
    weakest_margin, weakest_M = min(all_margins)
    digest = hashlib.sha256(
        "\n".join(
            f'{row["M"]}:{row["closed_cost_exact"]}:'
            + ";".join(",".join(map(str, cert["weights"])) for cert in row["equality_certificates"])
            for row in rows
        ).encode()
    ).hexdigest()
    output = {
        "range": [args.min, args.max],
        "proof_scope": "all weak integer compositions of M over the six labeled K4 edges, modulo S4",
        "exact_pruning_lemma": "if fixed-graph optimum <= U, every 1|3 and 2|2 demand cut is <= floor(U^2/4)",
        "strict_graph_certificate": "100-digit Lagrange-dual lower evaluation from exact binary64 multipliers, padded downward by 1e-70",
        "equality_graph_certificate": "exact quadratic-surd primal vector plus nonnegative exact KKT multipliers",
        "M_count": len(rows),
        "total_labeled_compositions": sum(row["labeled_compositions"] for row in rows),
        "total_labeled_cut_survivors": sum(row["labeled_cut_survivors"] for row in rows),
        "total_canonical_cut_survivors": sum(row["canonical_cut_survivors"] for row in rows),
        "total_equality_graphs_up_to_isomorphism": sum(
            row["equality_graph_multiplicity_up_to_isomorphism"] for row in rows
        ),
        "total_essential_vector_orbits": sum(
            row["essential_vector_multiplicity_up_to_permutation"] for row in rows
        ),
        "equality_face_counts": dict(mechanism_counts),
        "equality_minimizer_score_slack_counts": {
            str(k): v for k, v in sorted(score_slacks.items())
        },
        "weakest_strict_dual_margin": str(weakest_margin),
        "weakest_strict_dual_margin_M": weakest_M,
        "certificate_digest_sha256": digest,
        "rows": rows,
        "status": f"complete fixed-n=4 integer-demand graph audit on M={args.min}..{args.max}",
    }
    out_path = HERE / f"fixed_n4_full_enum_{args.min}_{args.max}_audit.json"
    _ws.output_path(out_path).write_text(
        json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {key: value for key, value in output.items() if key != "rows"},
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
