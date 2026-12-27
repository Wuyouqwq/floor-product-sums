from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import hashlib
import json


def parameters(n: int) -> tuple[int, int, int]:
    c = n * (n - 1) // 2
    d = __import__("math").gcd(c, n - 1)
    return d, c // d, (n - 1) // d


def first_positive_window_witness(n: int, m: int) -> tuple[int, int, int, int] | None:
    """Return (a,s,u,v) for target score m, using exact integer inequalities."""
    d, A, B = parameters(n)
    if (m - 1) % d:
        return None
    N = (m - 1) // d
    # A*a == N (mod B); B is only 1 or 2.
    residue = 0 if B == 1 else N % 2  # A is odd when B=2.
    first = 1 if B == 1 else (1 if residue else 2)
    last = (N - B) // A  # ensures s>=1
    if last < first:
        return None
    last -= (last - first) % B
    count = (last - first) // B + 1

    def at(index: int) -> tuple[int, int]:
        a = first + B * index
        s = (N - A * a) // B
        return a, s

    # q=s^2/a strictly decreases along this positive branch. Find first q<R.
    lo, hi = 0, count
    while lo < hi:
        mid = (lo + hi) // 2
        a, s = at(mid)
        if (n - 1) * s * s < 4 * n * a:
            hi = mid
        else:
            lo = mid + 1
    if lo == count:
        return None
    a, s = at(lo)
    if s * s < 4 * a:
        return None
    u, v = s // 2, s - s // 2
    if not (a <= u * v < 2 * a):
        return None
    return a, s, u, v


def exact_score(n: int, a: int, u: int, v: int) -> int:
    return n * (n - 1) // 2 * a + (n - 1) * (u + v) + (u * v) // a


def main() -> None:
    max_m = 200_000
    failures: list[dict[str, int | str]] = []
    summaries = []
    digest = hashlib.sha256()
    for n in range(3, 51):
        d, A, B = parameters(n)
        missing = []
        witnessed = 0
        for m in range(1, max_m + 1):
            if (m - 1) % d:
                continue
            w = first_positive_window_witness(n, m)
            if w is None:
                missing.append(m)
                continue
            a, s, u, v = w
            witnessed += 1
            score = exact_score(n, a, u, v)
            if score != m or not ((n - 1) * s * s < 4 * n * a):
                failures.append({"n": n, "M": m, "type": "witness", "score": score})
            digest.update(f"{n},{m},{a},{s},{u},{v};".encode())
        summaries.append(
            {
                "n": n,
                "d_n": d,
                "A": A,
                "B": B,
                "positive_window_witnesses_through_bound": witnessed,
                "last_missing_in_target_residue": max(missing, default=None),
            }
        )
    result = {
        "n_range": [3, 50],
        "M_bound": max_m,
        "summaries": summaries,
        "failures": failures,
        "all_witnesses_pass": not failures,
        "digest_sha256": digest.hexdigest(),
        "proof_role": "exact regression of the positive-window constructor; eventual coverage is analytic",
    }
    write_json(
        _ws.data_dir("results") / "fixed_n_two_tail_arithmetic_audit.json",
        result,
        indent=2,
        ensure_ascii=False,
        trailing_newline=True,
    )
    print(
        json.dumps(
            {
                "n_range": result["n_range"],
                "M_bound": max_m,
                "failures": failures,
                "all_witnesses_pass": not failures,
                "sample": summaries[:5] + summaries[-3:],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
