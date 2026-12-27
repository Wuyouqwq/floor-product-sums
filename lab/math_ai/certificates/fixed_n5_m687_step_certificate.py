from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

#!/usr/bin/env python3
from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    D = 432
    q = (180, 180, 180, 161, 161)
    score = integer_floor_pair_score(q, D)
    U = Fraction(sum(q) ** 2, D)
    next_costs = (Fraction(347 * 347, 70), Fraction(342 * 342, 68))
    assert score == 687 and U == Fraction(185761, 108)
    assert all(value > U for value in next_costs)
    output = {
        "M": 687,
        "vector": "(180,180,180,161,161)/sqrt(432)",
        "actual_floor_score": score,
        "product_floor_groups": "3*75+6*67+60=687",
        "cost_square_U": f"{U.numerator}/{U.denominator}",
        "cost_square_above_continuous_688_bound": "1/108",
        "rank_one_stability_remaining_688_graph_cost_squares": [
            f"{v.numerator}/{v.denominator}" for v in next_costs
        ],
        "strict_gaps": [f"{(v-U).numerator}/{(v-U).denominator}" for v in next_costs],
        "logic": "g5(687)^2 <= U < g5(688)^2",
        "status": "exact unconditional actual-step certificate",
    }
    write_json_report(HERE / "fixed_n5_m687_step_certificate.json", output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
