"""Given a nonnegative integer r, find all positive integer targets M with N(M)=r exact optimizers.

From lab run python -B -X utf8 -m math_ai.theory.inverse 13 29 54 1024
With no arguments summarize which values 1≤r≤5000 occur. All computations run in memory.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import accumulate
from math import isqrt, prod, sqrt

from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.counts import count, half_series, sqrt2_count, stable, triangular
from math_ai.theory.prices import FAMILIES, H, grid, query

MAX_GROUPS = 5000
# Each column ends above MAX_GROUPS and beyond the range where a single step can decrease the count.
DEPTH = {3: 60, 5: 32, 6: 25, 7: 21}


@dataclass(frozen=True)
class Answer:
    recurring: bool
    # List all targets for finite sets. For infinite sets list only the first target and a recurring example if different.
    targets: tuple[int, ...]
    # Recurring parameters (d,j,h), where j=p mod d and h=H(d,p)−M. Empty for r=0 or a finite set of targets.
    pattern: tuple[int, int, int] | None = None
    # Limit of the number of targets M≤X with N(M)=r divided by √X. For display only.
    rate: float = 0.0


def _check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def _triangles():
    # First exclude parts of size 2 to meet the partition sum bound. Adding a 3 increases the loss by 3.
    n = 300
    q = [1]+[0]*n
    for j in range(3, 2+isqrt(2*n)):
        w = j*(j-1)//2
        for i in range(w, n+1):
            q[i] += q[i-w]
    end = next(h for h in range(n-1) if min(q[h:h+3]) > MAX_GROUPS)
    return list(accumulate(q[:end]))


def sequences(layers=None):
    """Return a short table for each (d,j). No lookup is needed beyond the largest tabulated h."""
    rows = {(1, 0): dict(enumerate(_triangles()))}
    for j in (0, 1):
        row = {h: sqrt2_count(j, h) for h in range(62)}
        _check(min(row[60], row[61]) > MAX_GROUPS, ("Two-step bound", j))
        rows[2, j] = row
    for d, n in DEPTH.items():
        for j in range(d):
            lo = 0 if d == 3 or (d == 5 and j) else (-1 if j or d == 5 else -2)
            row = {h: stable(d,j,h) if layers is None else int(layers[d][j][h+2])
                   for h in range(lo, n+1)}
            _check(row[n] > MAX_GROUPS, ("Last-entry bound", d, j))
            rows[d, j] = row
    return rows


def _exceptions(rows):
    # The positive counts N(M) on positive-offset plateaus range from 1 to 6. The following range includes the first target for each value.
    hits = defaultdict(set)
    for m in range(1, 786):
        hits[count(m)].add(m)
    _check(all(hits[r] for r in range(1,7)), "Missing small target at a plateau's right endpoint")
    for h, v in rows[2,0].items():
        p = 2*h+8
        if p >= 20 and p % 4 == 0:
            m = H(2,p)-h
            if grid(query(m)[2]) == (2,p):
                hits[v+2].add(m)
    cutoff = len(rows[1,0])
    J = half_series(cutoff)
    # For 2h-k >= -1 the integer partitions may be constrained or additional nonintegral solutions may occur.
    for k in range(12, 2*cutoff):
        top = H(1,k)
        info = query(top)
        _check(grid(info[2]) == (1,k), ("Integral minimum sum", k))
        for h in range(k//2, min(cutoff, 1+top-info[0])):
            v = triangular(k,h)+J[2*h-k+1]
            if v <= MAX_GROUPS:
                hits[v].add(top-h)
    return hits


def _witnesses(rows):
    """Find first occurrences in increasing order of g(M). The proof of nonexistence is independent of the search bound."""
    wanted = {v for row in rows.values() for v in row.values() if v <= MAX_GROUPS}
    wanted.add(0)
    found = {}
    prev = 0
    # Use the bound only to find first occurrences. Raise an error if a recurring count in the table is missing.
    for _, _, i, n, end in records(10**12):
        start, prev = prev+1, end
        cost = FAMILIES[i].cost(n)
        unit = grid(cost)
        if unit is None:
            if start < end and 0 in wanted:
                _check(start+1 == end and len(cost) == 2, ("Mixed-radical plateau", start, end))
                found[0] = (start, None)
                wanted.remove(0)
        else:
            d, p = unit
            j, top = p % d, H(d,p)
            row = rows[d,j]
            for h in range(min(top-start, max(row)), top-end-1, -1):
                v = row[h]
                if v not in wanted:
                    continue
                m = top-h
                if d == 1 and (p < 12 or p < 2*h+2):
                    continue
                if d == 2 and p >= 20 and p % 4 == 0 and p == 2*h+8:
                    continue
                if m in (17,31):
                    continue
                found[v] = (m, (d,j,h))
                wanted.remove(v)
        if not wanted:
            break
    _check(not wanted, ("Missing first occurrences", sorted(wanted)[:10]))
    return found


def _rates(rows):
    """Compute the leading asymptotic coefficient for the number of targets 1≤M≤X with N(M)=r. Classification and first occurrences require no floating point."""
    def w(d, x=0):
        v = sqrt(d)/2+x/sqrt(d)
        return sqrt(2/d)*prod(min(1, max(0, 1+e/2-sqrt(e)*v))
                              for e in (1,2,3,5,6,7) if e != d)

    rates = Counter()
    for (d, _), row in rows.items():
        for r in row.values():
            rates[r] += w(d)
    # A mixed-radical plateau has N(R)=1 at its right endpoint R. If it also contains R−1, then N(R−1)=0.
    a, b = sqrt(10)-3, 7*sqrt(2)-9
    rates[0] = w(2,6*a)
    rates[1] += (w(2,(17*a+1)/5) + w(2,6*a) + w(2,5*a) + w(2,(22*a+1)/5)
                 + w(3,b) + 2*w(5,3*a) + 2*w(5,4*a))
    # For the other positive offsets see the classification of exact optimizers at right endpoints.
    rates[1] += w(1,2/3)+2*w(3,1/2)+4*w(5,1/4)
    rates[2] += w(1,5/6)+w(3,1/2)+2*w(5,1/2)+5*w(6,2/5)
    rates[4] += w(5,1/2)
    return rates


def catalogue(layers=None):
    rows = sequences(layers)
    hits = _exceptions(rows)
    examples = _witnesses(rows)
    rates = _rates(rows)
    result = {}
    for r in range(MAX_GROUPS+1):
        extra = hits.get(r, set())
        if r in examples:
            m, pattern = examples[r]
            first = min(extra | {m})
            result[r] = Answer(True, (first,) if first == m else (first,m), pattern, rates[r])
        elif extra:
            result[r] = Answer(False, tuple(sorted(extra)))
    return result


def frequencies(limit, layers=None):
    """Count occurrences of each N(M)≤MAX_GROUPS for 1≤M≤limit by accumulating over plateaus."""
    if not 1 <= limit <= 10**12:
        raise ValueError("The upper bound must be between 1 and 10^12")
    rows = sequences(layers)
    hist = Counter()
    marks = {k: Counter() for k in rows}
    peaks = {k: max(row) for k, row in rows.items()}
    prev = 0
    for _, _, i, n, end in records(limit):
        start, stop, prev = prev+1, min(limit, end), end
        family = FAMILIES[i]
        cost = family.cost(n)
        unit = grid(cost)
        info = (start, end, cost, [(family, n)])
        if unit is None:
            _check(end-start in (0,1) and (start == end or len(cost) == 2),
                   ("Positive-offset plateau", start, end))
            hist[0] += end-start
            if stop == end:
                hist[count(end, info)] += 1
            continue
        d, p = unit
        t = H(d,p)
        key = d, p%d
        a, b = t-stop, min(t-start, peaks[key])
        if a > b:
            continue
        # Compute the short intervals requiring corrections near plateau boundaries separately.
        if ((d == 1 and (p < 12 or p < 2*b+2)) or
                (d == 2 and p <= 2*b+8) or start <= 31):
            for h in range(a, b+1):
                hist[count(t-h, info)] += 1
            continue
        # Mark just the two ends of an interval, then take prefix sums along each column.
        _check(a in rows[key] and b in rows[key], (d,p,t,a,b))
        marks[key][a] += 1
        marks[key][b+1] -= 1
    for key, row in rows.items():
        n = 0
        for h, r in row.items():
            n += marks[key][h]
            hist[r] += n
    return {r: n for r, n in hist.items() if r <= MAX_GROUPS and n}


def main():
    ap = argparse.ArgumentParser(description="Find the positive integer targets M with N(M)=r exact optimizers (0≤r≤5000). Omit r to summarize which values from 1 to 5000 occur.")
    ap.add_argument("groups", type=int, nargs="*")
    ap.add_argument("--through", type=int, help="also count targets 1≤M≤X with N(M)=r, for X up to 10^12")
    args = ap.parse_args()
    if args.through is not None and not 1 <= args.through <= 10**12:
        ap.error("The upper bound must be between 1 and 10^12")
    if any(r < 0 or r > MAX_GROUPS for r in args.groups):
        ap.error(f"Enter integers between 0 and {MAX_GROUPS}.")
    result = catalogue()
    observed = frequencies(args.through) if args.through else None
    if not args.groups:
        sums = Counter("infinite" if result[r].recurring else "finite" for r in result if r)
        print(f"Among the values of N(M) from 1 to {MAX_GROUPS}, {sums['infinite']} occur infinitely often, {sums['finite']} occur a positive finite number of times, "
              f"and {MAX_GROUPS-sum(sums.values())} never occur.")
        if observed is not None:
            print(f"For 1≤M≤{args.through}, N(M) takes {sum(r > 0 for r in observed)} distinct positive integer values up to 5000.")
    for r in args.groups:
        item = result.get(r)
        if item is None:
            print(f"No positive integer M satisfies N(M)={r}.")
        elif item.recurring:
            print(f"Infinitely many targets have N(M)={r}, the least being M={item.targets[0]}. As X→∞ their count up to X is asymptotic to {item.rate:.9f}√X.")
        else:
            print(f"All targets with N(M)={r} are M=" + ", ".join(map(str,item.targets)) + ".")
        if observed is not None:
            print(f"For 1≤M≤{args.through}, the number of such targets is {observed.get(r, 0)}.")


if __name__ == "__main__":
    main()
