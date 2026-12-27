from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")
CASES = [(23, 13, 36), (22, 12, 35), (21, 11, 34), (20, 11, 32), (19, 10, 31)]


def pair(x: Fraction) -> list[int]:
    return [x.numerator, x.denominator]


def main() -> None:
    rows = []
    for a, lo, hi in CASES:
        m = 10 * a - 1
        u = Fraction(25 * a)
        connected = json.loads(_ws.read_text(HERE / f"fixed_n5_m{m}_platform_connected_exact.json"))
        disconnected = json.loads(
            _ws.read_text(HERE / f"fixed_n5_m{m}_platform_disconnected_exact.json")
        )
        assert connected["best_cost_square"] == f"{25*a}/1" and not connected["below_upper"]
        assert disconnected["k3_plus_k2_below_upper"] == 0
        assert disconnected["p3_plus_k2_below_upper"] == 0
        witnesses = []
        h = 1
        while h * h < a:
            q = (a, a, a, a - h, a + h)
            score = integer_floor_pair_score(q, a)
            assert score == m and Fraction(sum(q) ** 2, a) == u
            witnesses.append({"h": h, "numerators": list(q), "D": a})
            h += 1
        rows.append(
            {
                "M": m,
                "a": a,
                "platform_cost_square": pair(u),
                "active_weight_range": [lo, hi],
                "explicit_exact_vector_orbits": witnesses,
                "explicit_exact_orbit_count": len(witnesses),
                "additional_overscore_orbit": {"vector": "(sqrt(a))^5", "score": 10 * a},
                "essential_optimal_orbit_lower_bound": len(witnesses) + 1,
            }
        )
    m179_q = (285, 285, 285, 361, 345)
    m179_d = 5415
    m179_score = integer_floor_pair_score(m179_q, m179_d)
    m179_cost = Fraction(sum(m179_q) ** 2, m179_d)
    assert m179_score == 179 and m179_cost < 450
    result = {
        "platform_rows": rows,
        "M179_strict_step": {
            "numerators": list(m179_q),
            "D": m179_d,
            "score": m179_score,
            "cost_square": pair(m179_cost),
            "strict_gap_below_continuous_right_bound_450": pair(Fraction(450) - m179_cost),
        },
        "next_highest_unclassified": 215,
        "multiplicity_scope": "explicit global-optimal vector-orbit lower bounds; not a complete equality-orbit census",
    }
    write_json_report(HERE.joinpath("fixed_n5_m189_229_platform_block_audit.json"), result)
    print(
        json.dumps(
            {
                "platforms": [r["M"] for r in rows],
                "orbit_lower_bounds": {
                    str(r["M"]): r["essential_optimal_orbit_lower_bound"] for r in rows
                },
                "M179_actual": True,
                "next": 215,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
