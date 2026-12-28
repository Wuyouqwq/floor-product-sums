"""Finite checks in infinitesimal-small.md. Run with python -B, assertions on."""
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lab" / "math_ai" / "theory"))
from counts import count
from prices import grid, query


def partitions(d, p, start):
    """All partitions of p with score at least start, in descending order."""
    def visit(x, rem, score):
        if not rem:
            yield score, x
            return
        for i in range(1, 1 + min(rem, x[-1] if x else p)):
            v = score + sum(i * j // d for j in x)
            u = rem - i
            # The remaining cross and internal scores are at most
            # (u*(p-u) + u*(u-1)/2) / d, before flooring.
            if 2*d*(start-v) <= u*(2*p-u-1):
                yield from visit(x + (i,), u, v)
    return list(visit((), p, 0))


def verify():
    totals, ties, singletons = Counter(), Counter(), {}
    first = 37
    while first <= 380:
        info = query(first)
        left, right, cost, _ = info
        assert first == left <= right <= 380
        first = right + 1
        unit = grid(cost)
        if unit is None:
            assert left == right
            singletons[left] = count(left, info)
            continue
        d, p = unit
        if d == 1:
            continue
        assert d in (2, 3, 5) or (left, right, d, p) == (38, 38, 6, 24)
        rows = partitions(d, p, left)
        totals[d] += len(rows)
        scores = Counter(s for s, x in rows)
        assert max(scores) == right
        for m in range(left, right + 1):
            assert scores[m] == count(m, info)
            n = max(len(x) for s, x in rows if s >= m)
            winners = [(s, x) for s, x in rows if s >= m and len(x) == n]
            ties[len(winners)] += 1
            for s, x in winners:
                r = x.count(d) - (s - m)
                assert x[0] == d and r >= 2
                assert 2*d*r > p or (2*d*r == p and 2*r < n)
            if m == 38:
                assert rows == [(38, (6, 6, 4, 3, 3, 2))]
            elif m == 331:
                assert winners == [(331, (5,)*11 + (3, 2))]
            else:
                assert any(set(x) <= {1, d} for s, x in winners)
    assert singletons == {m: 1 + (m == 212) for m in
                          (37, 58, 67, 93, 137, 157, 211, 212, 213, 261, 277)}
    assert totals == {2: 486, 3: 205, 5: 40, 6: 1}
    assert ties == {1: 147, 2: 13, 3: 3}
    print("Old vectors by d", dict(sorted(totals.items())))
    print("Targets by number of longest vectors", dict(sorted(ties.items())))


if __name__ == "__main__":
    verify()
