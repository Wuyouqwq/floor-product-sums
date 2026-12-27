from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import hashlib
import json
import math
from itertools import combinations


def score_even_family(n: int, a: int, h: int) -> int:
    core_core = math.comb(n - 2, 2) * a
    tail_core = (n - 2) * ((a - h) + (a + h))
    tail_pair = ((a - h) * (a + h)) // a
    return core_core + tail_core + tail_pair


def balanced_cut_ratio_exhaustion(n: int) -> tuple[int, int, int]:
    m = n // 2
    if n > 12:
        # Formula audit at large n; direct orbit exhaustion is kept for n<=12.
        cut_count = math.comb(n, m) // 2
        edge_cross_count = math.comb(n - 2, m - 1)
        return cut_count, edge_cross_count, math.comb(n, 2)
    vertices = range(n)
    cuts = []
    for u_tuple in combinations(vertices, m):
        u = frozenset(u_tuple)
        if 0 not in u:  # one representative of U|V
            continue
        cuts.append(u)
    counts = []
    for i in range(n):
        for j in range(i + 1, n):
            counts.append(sum((i in u) != (j in u) for u in cuts))
    assert min(counts) == max(counts)
    return len(cuts), counts[0], math.comb(n, 2)


def main() -> None:
    rows = 0
    failures: list[dict[str, int | str]] = []
    digest = hashlib.sha256()
    cut_checks = []
    for n in range(4, 102, 2):
        m = n // 2
        cut_count, edge_cross_count, edge_count = balanced_cut_ratio_exhaustion(n)
        assert edge_cross_count * (2 * m - 1) == cut_count * m
        cut_checks.append(
            {
                "n": n,
                "balanced_unordered_cuts": cut_count,
                "crossings_per_edge": edge_cross_count,
                "edge_count": edge_count,
            }
        )
        cn = n * (n - 1) // 2
        for a in range(1, 1001):
            lower_integer = math.ceil(m * (cn * a - 1) / (2 * m - 1))
            if lower_integer != m * m * a:
                failures.append({"n": n, "a": a, "type": "rounded_lower"})
            for h in range(1, math.isqrt(a) + 1):
                rows += 1
                score = score_even_family(n, a, h)
                if score != cn * a - 1:
                    failures.append({"n": n, "a": a, "h": h, "type": "score"})
                digest.update(f"{n},{a},{h},{score};".encode())
    result = {
        "even_dimensions": [4, 100],
        "a_range": [1, 1000],
        "family_rows_checked": rows,
        "balanced_cut_combinatorics": cut_checks,
        "failures": failures,
        "all_pass": not failures,
        "digest_sha256": digest.hexdigest(),
        "proof_role": "exact integer regression; the analytic proof is in FIXED_EVEN_N_BALANCED_CUT_BOUND.md",
    }
    write_json(
        _ws.data_dir("results") / "fixed_even_n_balanced_cut_audit.json",
        result,
        indent=2,
        ensure_ascii=False,
        trailing_newline=True,
    )
    print(
        json.dumps(
            {
                k: result[k]
                for k in (
                    "even_dimensions",
                    "a_range",
                    "family_rows_checked",
                    "failures",
                    "all_pass",
                    "digest_sha256",
                )
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
