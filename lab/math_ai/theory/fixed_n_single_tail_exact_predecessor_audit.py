from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import json


def score(parts: list[int], a: int) -> int:
    return sum(
        (parts[i] * parts[j]) // a for i in range(len(parts)) for j in range(i + 1, len(parts))
    )


def main() -> None:
    checked = 0
    failures: list[dict[str, object]] = []
    deeper_checked = 0
    contiguous_checks = 0
    for n in range(3, 21):
        cn = n * (n - 1) // 2
        for a in range(1, 201):
            for s in range(-(a - 1), a):
                if s >= 0:
                    p, q = s + 1, 1
                else:
                    p, q = 1, 1 - s
                top = [a] * (n - 1) + [a + s]
                pred = [a + p, a - q] + [a] * (n - 2)
                target = cn * a + (n - 1) * s
                ok = (
                    sum(top) == sum(pred) == n * a + s
                    and score(top, a) == target
                    and score(pred, a) == target - 1
                )
                checked += 1
                if not ok:
                    failures.append({"n": n, "a": a, "s": s, "p": p, "q": q})

                # Exhaustive direct-score audit of the deeper formula on a broad
                # but deliberately bounded subgrid.  The symbolic formula itself
                # is independent of this cutoff.
                if n <= 10 and a <= 60:
                    for q2 in range(max(1, 1 - s), a + 1):
                        p2 = q2 + s
                        if p2 <= 0:
                            continue
                        pred2 = [a + p2, a - q2] + [a] * (n - 2)
                        r = (p2 * q2 + a - 1) // a
                        deeper_checked += 1
                        if sum(pred2) != n * a + s or score(pred2, a) != target - r:
                            failures.append(
                                {"kind": "deeper", "n": n, "a": a, "s": s, "p": p2, "q": q2, "r": r}
                            )

                q0 = max(1, 1 - s)
                Q = (a - s + 1) // 2
                values = [((q * (q + s) + a - 1) // a) for q in range(q0, Q + 1)]
                rmax = values[-1]
                contiguous_checks += 1
                if q0 > Q or values[0] != 1 or set(values) != set(range(1, rmax + 1)):
                    failures.append(
                        {
                            "kind": "contiguous",
                            "n": n,
                            "a": a,
                            "s": s,
                            "q0": q0,
                            "Q": Q,
                            "values": values,
                        }
                    )

    m717 = [74, 70, 71, 71, 71]
    result = {
        "checked_predecessors": checked,
        "checked_deeper_perturbations": deeper_checked,
        "checked_contiguous_ranges": contiguous_checks,
        "failures": failures,
        "m717": {
            "denominator": 71,
            "parts": m717,
            "sum_numerator": sum(m717),
            "score": score(m717, 71),
            "cost_squared": [sum(m717) ** 2, 71],
        },
    }
    out = _ws.data_dir("results") / "fixed_n_single_tail_exact_predecessor_audit.json"
    write_json(out, result, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {k: v for k, v in result.items() if k != "failures"}, ensure_ascii=False, indent=2
        )
    )
    print(f"failures={len(failures)}")


if __name__ == "__main__":
    main()
