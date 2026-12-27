"""Exact regression and finite classification audit for integer variance steps."""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

from itertools import combinations_with_replacement
import hashlib
import json

OUTPUT = _ws.data_dir("results") / "fixed_n_variance_steps_audit.json"


def main() -> None:
    failures = []
    sequence_rows = 0
    admissible_r = {}
    digest = []
    for n in range(2, 101):
        cn = n * (n - 1) // 2
        rs = [r for r in range(1, n) if r * (n - r) < 2 * n]
        admissible_r[str(n)] = rs
        for r in rs:
            for k in range(0, 10001):
                m = cn * k * k + (n - 1) * r * k + r * (r - 1) // 2
                cost = n * k + r
                if m <= 0:
                    continue
                sequence_rows += 1
                # Clear n-1 from T^2 < [2n/(n-1)](M+1).
                if (n - 1) * cost * cost >= 2 * n * (m + 1):
                    failures.append({"n": n, "r": r, "k": k, "error": "strict comparison"})
        digest.append(f"{n}|{','.join(map(str, rs))}")

    classification = []
    for n in range(2, 21):
        found = []
        for tail in combinations_with_replacement(range(4), n - 1):
            d = (0,) + tail
            if d[-1] == 0:
                continue
            total = sum(d)
            variance = n * sum(value * value for value in d) - total * total
            if variance < 2 * n:
                found.append(d)
                if d[-1] != 1 or any(value not in (0, 1) for value in d):
                    failures.append({"n": n, "pattern": d, "error": "nonbinary admissible pattern"})
                r = sum(d)
                if r * (n - r) != variance or r not in admissible_r[str(n)]:
                    failures.append({"n": n, "pattern": d, "error": "binary variance mismatch"})
        classification.append({"n": n, "normalized_orbits": len(found)})

    result = {
        "dimensions": [2, 100],
        "k_range": [0, 10000],
        "sequence_rows_checked": sequence_rows,
        "admissible_r": admissible_r,
        "normalized_pattern_exhaustion_n2_to_n20": classification,
        "failures": failures,
        "all_rows_pass": not failures,
        "digest_sha256": hashlib.sha256("\n".join(digest).encode()).hexdigest(),
        "proof_role": "exact integer regression; FIXED_N_QUADRATIC_STEPS.md contains the proof and classification",
    }
    write_json(OUTPUT, result, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {key: value for key, value in result.items() if key != "admissible_r"},
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
