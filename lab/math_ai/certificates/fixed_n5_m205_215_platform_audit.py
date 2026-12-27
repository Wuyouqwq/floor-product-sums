from __future__ import annotations

from fractions import Fraction
import json

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

HERE = _ws.data_dir("verify")
CASES = ((215, 22, 11881, 22, 12, 35), (205, 21, 10816, 21, 11, 33))


def main() -> None:
    rows = []
    for m, a, un, ud, lo, hi in CASES:
        upper = Fraction(un, ud)
        q0 = (a, a, a)
        exact = []
        h = 1
        while h * (h + 1) <= a:
            q = q0 + (a - h - 1, a + h)
            score = integer_floor_pair_score(q, a)
            assert score == m and Fraction(sum(q) ** 2, a) == upper
            exact.append(list(q))
            h += 1

        connected = json.loads(_ws.read_text(HERE / f"fixed_n5_m{m}_left_connected_exact.json"))
        disconnected = json.loads(
            _ws.read_text(HERE / f"fixed_n5_m{m}_left_disconnected_exact.json")
        )
        assert connected["best_cost_square"] == f"{un}/{ud}" and not connected["below_upper"]
        assert disconnected["k3_plus_k2_below_upper"] == disconnected["p3_plus_k2_below_upper"] == 0
        rows.append(
            {
                "M": m,
                "platform_with": m + 1,
                "cost_square": [un, ud],
                "active_weight_range": [lo, hi],
                "explicit_exact_vector_orbits": exact,
                "explicit_exact_orbit_count": len(exact),
                "essential_optimal_orbit_lower_bound": len(exact) + 1,
            }
        )

    output = {
        "rows": rows,
        "conclusion": "M215 and M205 are exact-score platform predecessors, not actual steps",
        "next_highest_unclassified": 161,
    }
    write_json_report(HERE / "fixed_n5_m205_215_platform_audit.json", output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
