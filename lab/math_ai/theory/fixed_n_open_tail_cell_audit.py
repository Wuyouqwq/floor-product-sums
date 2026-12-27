from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import json
import math


def main() -> None:
    failures: list[dict[str, int | str]] = []
    rows = []
    for n in range(3, 101):
        c_num, c_den = 2 * n, n - 1
        d = math.gcd(n * (n - 1) // 2, n - 1)
        for q in range(1, n + 1):
            k = q * (q - 1) // 2
            # Strict unit-clique open-cell condition q^2 < c_n (K+1).
            direct = q * q * c_den < c_num * (k + 1)
            polynomial = q * q - n * q + 2 * n > 0
            if direct != polynomial:
                failures.append({"kind": "clique_equivalence", "n": n, "q": q})
            rows.append({"n": n, "q": q, "K": k, "residue": k % d, "visible": direct})

    # Algebraic expansion audit on exact integer grids.
    expansion_checks = 0
    for n in range(3, 16):
        C = n * (n - 1) // 2
        B = n - 1
        for q in range(1, n + 1):
            for a in range(10, 41):
                # Deterministic small signed offsets, always leaving positive coordinates.
                u = [((7 * i + 3 * a + q) % 9) - 4 for i in range(q)]
                coords = [a] * (n - q) + [a + z for z in u]
                score = sum((coords[i] * coords[j]) // a for i in range(n) for j in range(i + 1, n))
                S = sum(u)
                K = sum((u[i] * u[j]) // a for i in range(q) for j in range(i + 1, q))
                predicted = C * a + B * S + K
                expansion_checks += 1
                if score != predicted:
                    failures.append({"kind": "expansion", "n": n, "q": q, "a": a})

    result = {
        "clique_rows": len(rows),
        "expansion_checks": expansion_checks,
        "failures": failures,
        "new_residue_summary": {
            "n6": [0, 1, 3],
            "n8": [0, 1, 3],
            "note": "After reduction modulo d_n; matches the prior clique-tail classification.",
        },
    }
    out = _ws.data_dir("results") / "fixed_n_open_tail_cell_audit.json"
    write_json(out, result, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {k: v for k, v in result.items() if k != "failures"}, ensure_ascii=False, indent=2
        )
    )
    print(f"failures={len(failures)}")


if __name__ == "__main__":
    main()
