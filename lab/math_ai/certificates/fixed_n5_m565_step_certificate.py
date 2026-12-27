from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
from fractions import Fraction

HERE = _ws.data_dir("verify")


def main() -> None:
    # A 5-cycle with exact tight products 51,51,57,66,58.
    D = 6061
    q = (551, 561, 551, 627, 638)
    target = 565
    right = target + 1
    edges = []
    score = 0
    for i in range(5):
        for j in range(i + 1, 5):
            prod = q[i] * q[j]
            w, rem = divmod(prod, D)
            score += w
            edges.append({"edge": [i, j], "floor": w, "remainder": rem})
    S = sum(q)
    cost2 = Fraction(S * S, D)
    right_continuous_lower2 = Fraction(5 * right, 2)
    assert score == target
    assert cost2 < right_continuous_lower2
    assert 2 * S * S < 5 * right * D
    result = {
        "M": target,
        "D": D,
        "numerators": list(q),
        "vector": "(551,561,551,627,638)/sqrt(6061)",
        "sum_numerators": S,
        "actual_floor_score": score,
        "edge_floor_remainders": edges,
        "cost_square": f"{cost2.numerator}/{cost2.denominator}",
        "right_continuous_lower_square": str(right_continuous_lower2),
        "strict_square_gap": str(right_continuous_lower2 - cost2),
        "integer_comparison": {
            "left_2S2": 2 * S * S,
            "right_5_Mplus1_D": 5 * right * D,
            "positive_margin": 5 * right * D - 2 * S * S,
        },
        "conclusion": "g_5(565)^2 < 5*566/2 <= g_5(566)^2, hence M=565 is an actual step",
        "discovery_scope": "found in the C5 active-tight topology scan; the certificate itself is exact and independent of search completeness",
    }
    out = HERE / "fixed_n5_m565_step_certificate.json"
    write_json_report(out, result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
