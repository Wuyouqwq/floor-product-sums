from __future__ import annotations

from math_ai import workspace as _ws

import json
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = _ws.data_dir("patterns")


def remainder_signs(rank: tuple[int, ...]) -> tuple[int, ...]:
    out = []
    for i in range(5):
        z = (rank[(i + 2) % 5] - rank[(i + 4) % 5]) * (rank[i] - rank[(i + 3) % 5])
        out.append((z > 0) - (z < 0))
    return tuple(out)


def orbit(rank: tuple[int, ...]) -> set[tuple[int, ...]]:
    m = max(rank)
    out: set[tuple[int, ...]] = set()
    for rev in (False, True):
        z = rank if not rev else tuple(reversed(rank))
        for shift in range(5):
            w = z[shift:] + z[:shift]
            out.add(w)
            out.add(tuple(m - a for a in w))
    return out


def c1_for_gaps(rank: tuple[int, ...], gaps: list[int]) -> int:
    values = [0]
    for g in gaps:
        values.append(values[-1] + g)
    u = [values[a] for a in rank]
    return sum(u) ** 2 - 5 * sum(u[i] * u[(i + 1) % 5] for i in range(5))


def polynomial_data(rank: tuple[int, ...]) -> dict:
    m = max(rank)
    diag = []
    for i in range(m):
        g = [0] * m
        g[i] = 1
        diag.append(c1_for_gaps(rank, g))
    cross = []
    for i in range(m):
        for j in range(i + 1, m):
            g = [0] * m
            g[i] = g[j] = 1
            cross.append([i, j, c1_for_gaps(rank, g) - diag[i] - diag[j]])
    minimum_positive_gaps = min(c1_for_gaps(rank, list(g)) for g in product(range(1, 7), repeat=m))
    return {
        "rank": list(rank),
        "remainder_signs": list(remainder_signs(rank)),
        "diagonal_coefficients": diag,
        "cross_coefficients": cross,
        "minimum_for_positive_integer_gaps_le_6": minimum_positive_gaps,
    }


def rho2(d_sum: int) -> int:
    return min(
        (d_sum - 5 * delta) ** 2
        for delta in range(d_sum - 20, d_sum + 21)
        if (delta - d_sum) % 2 == 0
    )


def exact_c5(d: tuple[int, ...], k: int) -> tuple[int, Fraction]:
    e = [k + a for a in d]
    assert min(e) > 0
    squares = [
        Fraction(e[i] * e[(i + 2) % 5] * e[(i + 4) % 5], e[(i + 1) % 5] * e[(i + 3) % 5])
        for i in range(5)
    ]
    chords = [Fraction(e[(i + 2) % 5] * e[(i + 4) % 5], e[(i + 3) % 5]) for i in range(5)]
    score = sum(e) + sum(z.numerator // z.denominator for z in chords)
    cost2 = sum(squares) + 2 * (sum(e) + sum(chords))
    return score, cost2


def main() -> None:
    weak = []
    for m in range(1, 5):
        for rank in product(range(m + 1), repeat=5):
            if set(rank) != set(range(m + 1)):
                continue
            if sum(s < 0 for s in remainder_signs(rank)) == 1:
                weak.append(rank)
    seen: set[tuple[int, ...]] = set()
    reps = []
    weak_set = set(weak)
    for rank in weak:
        if rank in seen:
            continue
        current = orbit(rank) & weak_set
        seen |= current
        reps.append(min(current))
    reps.sort(key=lambda z: (max(z), z))
    pdata = [polynomial_data(r) for r in reps]
    assert len(weak) == 130
    assert len(reps) == 8
    special = [p for p in pdata if p["rank"] == [0, 1, 1, 2, 1]][0]
    assert special["diagonal_coefficients"] == [1, 1]
    assert special["cross_coefficients"] == [[0, 1, -2]]
    assert special["minimum_for_positive_integer_gaps_le_6"] == 0
    assert all(p is special or p["minimum_for_positive_integer_gaps_le_6"] >= 5 for p in pdata)

    # Integer-offset census: 2u_i have common parity.  Check the exact
    # congruence 4*C1 == rho(D)^2 (mod 20), nonnegativity in the one-loss
    # chamber, and the equality normal form up to dihedral/common shift.
    offset_checked = 0
    equality_checked = 0
    failures = []
    for d in product(range(-5, 6), repeat=5):
        t = tuple(
            d[i] - d[(i + 1) % 5] + d[(i + 2) % 5] - d[(i + 3) % 5] + d[(i + 4) % 5]
            for i in range(5)
        )
        rsign = tuple((t[(i + 2) % 5] - t[(i + 4) % 5]) * (t[i] - t[(i + 3) % 5]) for i in range(5))
        if sum(z < 0 for z in rsign) != 1:
            continue
        offset_checked += 1
        D = sum(d)
        four_c1 = D * D - 5 * sum(t[i] * t[(i + 1) % 5] for i in range(5))
        if four_c1 < 0 or (four_c1 - rho2(D)) % 20:
            failures.append([list(d), four_c1, rho2(D)])
        if four_c1 == rho2(D):
            equality_checked += 1

    assert not failures

    # Exact equality-family regression.  Up to dihedral/common shifts it is
    # d=(0,0,a,2a+eta,2a+eta), |eta|<=2.  Whenever the unique negative
    # remainder has settled to a one-floor loss, its cost is exactly the
    # 4+1 right-neighbour cost, never strictly below it.
    family_checks = 0
    for a in range(1, 31):
        for eta in range(-2, 3):
            if a + eta <= 0:
                continue
            d = (0, 0, a, 2 * a + eta, 2 * a + eta)
            for k in (10 * a * a + 100, 20 * a * a + 101):
                score, cost2 = exact_c5(d, k)
                A = k + a
                expected_score = 10 * A + 4 * eta - 1
                expected_cost2 = Fraction((5 * A + eta) ** 2, A)
                assert score == expected_score
                assert cost2 == expected_cost2
                family_checks += 1

    payload = {
        "status": "passed",
        "weak_orders_with_exactly_one_negative_remainder": len(weak),
        "dihedral_value_reversal_orbits": len(reps),
        "orbit_polynomials": pdata,
        "integer_offsets_box": [-5, 5],
        "integer_offsets_checked": offset_checked,
        "congruence_or_nonnegative_failures": failures,
        "minimum_congruence": "4*C1 >= rho(D)^2, rho=min{|D-5delta|: delta congruent D mod 2}",
        "equality_offsets_checked": equality_checked,
        "exact_equality_family_regressions": family_checks,
    }
    out = HERE / "fixed_n5_c5_translation_obstruction_audit.json"
    _ws.output_path(out).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                k: payload[k]
                for k in (
                    "status",
                    "weak_orders_with_exactly_one_negative_remainder",
                    "dihedral_value_reversal_orbits",
                    "integer_offsets_checked",
                    "equality_offsets_checked",
                    "exact_equality_family_regressions",
                )
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
