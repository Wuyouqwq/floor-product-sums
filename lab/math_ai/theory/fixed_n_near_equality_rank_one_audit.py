from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

from fractions import Fraction
import json


def main() -> None:
    c = Fraction(5, 2)
    cases = [
        {"left": 717, "M": 718, "U": Fraction(3667225, 2043), "E": Fraction(16, 2043), "B": 73},
        {"left": 687, "M": 688, "U": Fraction(185761, 108), "E": Fraction(1, 270), "B": 70},
        {
            "left": 575,
            "M": 576,
            "U": Fraction(1440) + Fraction(9, 770),
            "E": Fraction(9, 1925),
            "B": 58,
        },
    ]
    failures: list[dict[str, object]] = []
    output = []
    for row in cases:
        delta = row["U"] - c * row["M"]
        E = delta / c
        rank_bound = row["B"] * E + E * E / 4
        ok = E == row["E"] and 0 <= delta < c and rank_bound < 1
        if not ok:
            failures.append({"left": row["left"], "reason": "budget identity or rank bound"})
        output.append(
            {
                "left": row["left"],
                "right": row["M"],
                "delta": [delta.numerator, delta.denominator],
                "E": [E.numerator, E.denominator],
                "rank_bound": [rank_bound.numerator, rank_bound.denominator],
                "rank_bound_decimal": float(rank_bound),
                "pass": ok,
            }
        )
    result = {"cases": output, "failures": failures}
    write_json(
        _ws.data_dir("results") / "fixed_n_near_equality_rank_one_audit.json",
        result,
        ensure_ascii=False,
        indent=2,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
