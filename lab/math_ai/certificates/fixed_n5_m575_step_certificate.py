from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

#!/usr/bin/env python3
from fractions import Fraction
import json
from pathlib import Path

HERE = _ws.data_dir("verify")


def main():
    D = 3080
    q = (385, 385, 448, 448, 440)
    score = integer_floor_pair_score(q, D)
    U = Fraction(sum(q) ** 2, D)
    nxt = Fraction(289 * 289, 58)
    assert score == 575 and U == Fraction(1108809, 770) and nxt > U
    out = {
        "M": 575,
        "vector": "(385,385,448,448,440)/sqrt(3080)",
        "actual_floor_score": score,
        "product_floor_groups": "48+65+4*56+2*55+2*64=575",
        "cost_square_U": str(U),
        "next_rank_one_cost_square": str(nxt),
        "strict_gap": str(nxt - U),
        "logic": "g5(575)^2 <= U < g5(576)^2",
        "status": "exact unconditional actual-step certificate",
    }
    write_json_report(HERE / "fixed_n5_m575_step_certificate.json", out)
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
