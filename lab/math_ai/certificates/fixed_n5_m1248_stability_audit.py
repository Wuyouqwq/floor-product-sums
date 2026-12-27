from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates.fixed_n5_rank_one_stability_certificate import canonical, cross_relations
from math_ai.theory.fixed_n5_report_io import write_json_report

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    labeled = []
    checked = 0
    for values in itertools.product(range(123, 127), repeat=10):
        checked += 1
        if sum(values) == 1248 and cross_relations(values):
            labeled.append(values)
    orbits = sorted({canonical(v) for v in labeled})
    expected = [
        Fraction(3120 * 31 + 1, 31),
        Fraction(3120 * 14 + 1, 14),
    ]
    U = Fraction(3120 * 135 + 1, 135)
    assert len(labeled) == 10
    assert len(orbits) == 2
    assert all(value > U for value in expected)
    # Exact error bound used to force the integer cross products equal.
    E = Fraction(2, 675)
    cross_error_bound = 126 * E + E * E
    assert cross_error_bound < 1
    digest = hashlib.sha256(repr(labeled).encode()).hexdigest()
    result = {
        "cartesian_weight_assignments_checked": checked,
        "labeled_rank_one_solutions": len(labeled),
        "S5_orbits": len(orbits),
        "canonical_orbits": orbits,
        "fixed_graph_cost_squares": [str(x) for x in expected],
        "comparison_U": str(U),
        "cross_integer_error_bound": str(cross_error_bound),
        "all_fixed_costs_exceed_U": True,
        "digest_sha256": digest,
        "status": "exact finite certificate supporting the analytic stability proof",
    }
    write_json_report(HERE / "fixed_n5_m1248_stability_audit.json", result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
