from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

from fractions import Fraction
import itertools
import json
from pathlib import Path
import random


def floor_frac(x: Fraction) -> int:
    return x.numerator // x.denominator


def evaluate(e: tuple[int, int, int, int, int]) -> dict[str, object]:
    r0 = Fraction(e[0] * e[2] * e[4], e[1] * e[3])
    t = [
        Fraction(1),
        Fraction(e[0], 1) / r0,
        Fraction(e[1], e[0]),
        Fraction(e[2] * e[0], e[1]) / r0,
        Fraction(e[4], 1) / r0,
    ]
    chords = [Fraction(e[(i + 2) % 5] * e[(i + 4) % 5], e[(i + 3) % 5]) for i in range(5)]
    score = sum(e) + sum(floor_frac(z) for z in chords)
    cost2 = r0 * sum(t) ** 2

    ell = [Fraction(0)] * 5
    ell[4] = (t[4] - t[3] + t[2] - t[1] + t[0]) / 2
    ell[0] = t[0] - ell[4]
    for i in range(1, 4):
        ell[i] = t[i] - ell[i - 1]
    stationarity = all(ell[i - 1] + ell[i] == t[i] for i in range(5))

    # Pair products reconstructed from t_i * t_j * r0.
    direct_score = sum(floor_frac(r0 * t[i] * t[j]) for i in range(5) for j in range(i + 1, 5))
    return {
        "score": score,
        "direct_score": direct_score,
        "cost2": cost2,
        "r0": r0,
        "t": t,
        "chords": chords,
        "ell": ell,
        "stationarity": stationarity,
    }


def pair(v: Fraction) -> list[int]:
    return [v.numerator, v.denominator]


def main() -> None:
    rng = random.Random(20260819)
    failures: list[dict[str, object]] = []
    checked = 0
    for _ in range(200_000):
        e = tuple(rng.randint(1, 200) for _ in range(5))
        row = evaluate(e)  # type: ignore[arg-type]
        checked += 1
        if row["score"] != row["direct_score"] or not row["stationarity"]:
            failures.append({"e": e, "reason": "formula mismatch"})

    witness = evaluate((51, 51, 57, 66, 58))
    if witness["score"] != 565 or witness["cost2"] != Fraction(8573184, 6061):
        failures.append({"reason": "M565 witness mismatch"})
    if not all(z >= 0 for z in witness["ell"]):
        failures.append({"reason": "M565 KKT multiplier negative"})
    if not witness["cost2"] < Fraction(5 * 566, 2):
        failures.append({"reason": "M565 continuous-bound comparison failed"})

    result = {
        "random_formula_checks": checked,
        "failures": failures,
        "M565": {
            "edges": [51, 51, 57, 66, 58],
            "score": witness["score"],
            "cost2": pair(witness["cost2"]),
            "r0": pair(witness["r0"]),
            "chords": [pair(z) for z in witness["chords"]],
            "ell": [pair(z) for z in witness["ell"]],
            "strict_gap_to_next_continuous_bound": pair(Fraction(5 * 566, 2) - witness["cost2"]),
        },
    }
    write_json_report(_ws.data_dir("results") / "fixed_n5_odd_cycle_template_audit.json", result)
    print(
        json.dumps(
            {"random_formula_checks": checked, "failures": len(failures), "M565": result["M565"]},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
