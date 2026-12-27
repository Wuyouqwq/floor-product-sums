from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report
import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


def score(q, d):
    return integer_floor_pair_score(q, d)


def main():
    actual = [
        (161, (20, 20, 20, 13, 17), 20, Fraction(405), None),
        (151, (165, 154, 210, 198, 210), 2310, Fraction(877969, 2310), 152),
        (141, (70, 65, 91, 85, 91), 455, Fraction(161604, 455), 142),
        (137, (165, 154, 210, 154, 210), 2310, Fraction(797449, 2310), 138),
    ]
    arows = []
    for m, q, d, u, right in actual:
        assert score(q, d) == m and Fraction(sum(q) ** 2, d) == u
        row = {"M": m, "q": list(q), "D": d, "cost_square": [u.numerator, u.denominator]}
        if right:
            c = json.loads(
                _ws.read_text(HERE / f"fixed_n5_m{right}_stability_connected_exact.json")
            )
            z = json.loads(
                _ws.read_text(HERE / f"fixed_n5_m{right}_stability_disconnected_exact.json")
            )
            best = Fraction(*map(int, c["best_cost_square"].split("/")))
            assert best > u and z["k3_plus_k2_below_upper"] == z["p3_plus_k2_below_upper"] == 0
            row["right_basic_min_square"] = [best.numerator, best.denominator]
            row["strict_gap"] = [(best - u).numerator, (best - u).denominator]
        else:
            row["strict_reason"] = (
                "g5(162)^2>405: continuous equality would force five equal coordinates, whose floor score is 160"
            )
        arows.append(row)
    platforms = []
    for m, a, s, k, un, ud in [
        (153, 15, 1, -1, 5776, 15),
        (143, 14, 1, -1, 5041, 14),
        (133, 13, 1, -1, 4356, 13),
        (131, 14, -2, -1, 2312, 7),
    ]:
        tails = set()
        for u in range(-a + 1, 2 * a):
            v = s - u
            if a + v > 0 and (u * v) // a == k:
                tails.add(tuple(sorted((a + u, a + v))))
        vecs = [(a, a, a, *t) for t in sorted(tails)]
        U = Fraction(un, ud)
        assert all(score(q, a) == m and Fraction(sum(q) ** 2, a) == U for q in vecs)
        c = json.loads(_ws.read_text(HERE / f"fixed_n5_m{m}_left_connected_exact.json"))
        z = json.loads(_ws.read_text(HERE / f"fixed_n5_m{m}_left_disconnected_exact.json"))
        assert (
            c["best_cost_square"] == f"{un}/{ud}"
            and not c["below_upper"]
            and z["k3_plus_k2_below_upper"] == z["p3_plus_k2_below_upper"] == 0
        )
        platforms.append(
            {
                "M": m,
                "with": m + 1,
                "cost_square": [un, ud],
                "exact_vector_orbits": [list(q) for q in vecs],
                "exact_orbit_count": len(vecs),
                "essential_orbit_lower_bound_including_overscore": len(vecs) + 1,
            }
        )
    out = {"actual_steps": arows, "platforms": platforms, "next_highest_unclassified": 127}
    write_json_report(HERE.joinpath("fixed_n5_m131_161_classification_audit.json"), out)
    print(
        json.dumps(
            {
                "actual": [r["M"] for r in arows],
                "platforms": [r["M"] for r in platforms],
                "next": 127,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
