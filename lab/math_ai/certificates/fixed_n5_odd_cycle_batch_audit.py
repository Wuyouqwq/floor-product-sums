from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")
RESULTS = _ws.data_dir("results")


def evaluate(e: tuple[int, int, int, int, int]) -> tuple[int, Fraction, list[Fraction]]:
    r = Fraction(e[0] * e[2] * e[4], e[1] * e[3])
    t = [
        Fraction(1),
        Fraction(e[0], 1) / r,
        Fraction(e[1], e[0]),
        Fraction(e[2] * e[0], e[1]) / r,
        Fraction(e[4], 1) / r,
    ]
    products = [r * t[i] * t[j] for i in range(5) for j in range(i + 1, 5)]
    return sum(z.numerator // z.denominator for z in products), r * sum(t) ** 2, products


def old_open_set(bound: int = 1_000_000) -> set[int]:
    covered: set[int] = set()
    for a in range(1, bound // 10 + 2_000):
        lo = math.isqrt(4 * a) + (math.isqrt(4 * a) ** 2 < 4 * a)
        hi = math.isqrt(5 * a) - (math.isqrt(5 * a) ** 2 == 5 * a)
        for z in range(lo, hi + 1):
            for s in (-z, z):
                u, v = s // 2, s - s // 2
                m = 10 * a + 4 * s + 1
                if a + u >= 0 and a + v >= 0 and 1 <= m <= bound:
                    covered.add(m)
    open_set = {m for m in range(1, bound + 1, 2) if m not in covered}
    for name in ("fixed_n5_tail_common3_D5000.json", "fixed_n5_tail_common221_D5000.json"):
        data = json.loads(_ws.read_text(HERE / name, encoding="utf-8"))
        open_set -= {int(row["M"]) for row in data["rows"] if row["found"]}
    open_set -= {717, 687, 575, 565}
    return open_set


def pair(x: Fraction) -> list[int]:
    return [x.numerator, x.denominator]


def main() -> None:
    source = HERE / (sys.argv[1] if len(sys.argv) > 1 else "fixed_n5_odd_cycle_batch_w35_75.json")
    raw = json.loads(_ws.read_text(source, encoding="utf-8"))
    audited = []
    for row in raw["hits"]:
        e = tuple(map(int, row["edges"]))
        score, cost2, products = evaluate(e)  # type: ignore[arg-type]
        m = int(row["M"])
        gap = Fraction(5 * (m + 1), 2) - cost2
        assert score == m
        if gap <= 0:
            # Discovery uses long double; discard exact-boundary roundoff hits.
            continue
        audited.append(
            {
                "M": m,
                "cycle_edges": list(e),
                "actual_score": score,
                "cost_square": pair(cost2),
                "strict_gap_to_next_continuous_bound": pair(gap),
                "ten_pair_products": [pair(z) for z in products],
            }
        )
    old_open = old_open_set()
    new = [row for row in audited if row["M"] in old_open]
    remaining = sorted(old_open - {int(row["M"]) for row in new})
    result = {
        "source": source.name,
        "edge_range": raw["edge_range"],
        "assignments_checked": raw["assignments_checked"],
        "all_strict_cycle_scores": len(audited),
        "old_open_scores_filled": len(new),
        "old_open_filled_rows": new,
        "remaining_open_count": len(remaining),
        "remaining_open_max": max(remaining),
        "remaining_open_descending": list(reversed(remaining)),
        "proof_scope": "each listed row is an independent exact actual-step certificate; the finite edge box is only discovery scope",
    }
    write_json_report(source.with_name(source.stem + "_audit.json"), result)
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "assignments_checked",
                    "all_strict_cycle_scores",
                    "old_open_scores_filled",
                    "remaining_open_count",
                    "remaining_open_max",
                    "remaining_open_descending",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
