from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

import json
import sys
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.fixed_n5_odd_cycle_batch_audit import old_open_set, pair

HERE = _ws.data_dir("verify")


def evaluate(weights: tuple[int, ...], topo: int) -> tuple[int, Fraction, list[Fraction]]:
    a, b, c, d, e = weights
    r = Fraction(a * c, b)
    base = [Fraction(1), Fraction(a, 1) / r, Fraction(c, 1) / r, Fraction(d, 1) / r]
    if topo == 0:
        t = base + [Fraction(e, 1) / r]
    elif topo == 1:
        t = base + [Fraction(e, a)]
    elif topo == 2:
        t = base + [Fraction(e, d)]
    else:
        raise ValueError(topo)
    products = [r * t[i] * t[j] for i in range(5) for j in range(i + 1, 5)]
    return sum(z.numerator // z.denominator for z in products), r * sum(t) ** 2, products


def main() -> None:
    source = HERE / (
        sys.argv[1] if len(sys.argv) > 1 else "fixed_n5_triangle_tail_batch_w30_70.json"
    )
    raw = json.loads(_ws.read_text(source, encoding="utf-8"))
    audited = []
    for row in raw["hits"]:
        m = int(row["M"])
        w = tuple(map(int, row["weights"]))
        score, cost2, products = evaluate(w, int(row["topology"]))
        gap = Fraction(5 * (m + 1), 2) - cost2
        assert score == m
        if gap <= 0:
            continue
        audited.append(
            {
                "M": m,
                "topology": row["topology"],
                "weights": list(w),
                "score": score,
                "cost_square": pair(cost2),
                "strict_gap": pair(gap),
                "ten_pair_products": [pair(z) for z in products],
            }
        )
    cycle = json.loads(
        _ws.read_text(HERE / "fixed_n5_odd_cycle_batch_w20_90_audit.json", encoding="utf-8")
    )
    open_set = old_open_set() - {int(r["M"]) for r in cycle["old_open_filled_rows"]}
    new = [r for r in audited if r["M"] in open_set]
    remaining = sorted(open_set - {int(r["M"]) for r in new})
    result = {
        "source": source.name,
        "topology_codes": {
            "0": "triangle+two leaves same vertex",
            "1": "triangle+leaves at distinct vertices",
            "2": "triangle+length-two tail",
        },
        "assignments_checked_each_topology": raw["assignments_checked_each_topology"],
        "exact_strict_scores": len(audited),
        "new_open_filled_count": len(new),
        "new_open_filled_rows": new,
        "remaining_open_count": len(remaining),
        "remaining_open_max": max(remaining),
        "remaining_open_descending": list(reversed(remaining)),
        "proof_scope": "each row exact; search box only discovery scope",
    }
    write_json_report(source.with_name(source.stem + "_audit.json"), result)
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "exact_strict_scores",
                    "new_open_filled_count",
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
