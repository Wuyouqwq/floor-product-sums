"""Exact jump tables for shifted floors, Python 3.9+.

    python -B jumps.py 62 6/23765 --list
    python -B jumps.py 1000000000000 1/1000000000000 --at 123
    python -B jumps.py 58614 1/3435600996 --hits
    python -B jumps.py verify

The two counts J and B, the largest jump, and indexed price queries use
only the forward files. --hits also uses the adjacent inverse directory.
All prices are normalized. Only strict increases inside the row count.
"""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import total_ordering
from math import isqrt
from pathlib import Path
import sys

import shifted as sh

STAGES = {2: (0,), 3: (0,), 5: (0, 3), 6: (0, 3, 4), 7: (0, 4, 5)}
D = tuple(STAGES)


def bisect(lo, hi, pred):
    """First true in [lo,hi), or hi for a false prefix with no true suffix."""
    while lo < hi:
        mid = (lo + hi) // 2
        if pred(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


def sign(x):
    return (x > 0) - (x < 0)


def radical_sign(a, b, r):
    """Sign of a + b sqrt(r), r positive and all inputs exact."""
    if not a or not b or (a > 0) == (b > 0):
        return sign(a or b)
    return sign(a) * sign(a*a - b*b*r)


@total_ordering
@dataclass(frozen=True)
class Mass:
    """A sum sqrt(x)+sqrt(y). Use ordered, incommensurable nonzero groups."""
    x: F
    y: F = F(0)

    @staticmethod
    def of(witness):
        z = sorted(sh.roots(witness), reverse=True)
        if len(z) > 2:
            raise ArithmeticError("Too many radical groups")
        return Mass(*(z or [F(0)]))

    def __lt__(self, other):
        if not self.y and not other.y:
            return self.x < other.x
        if self == other:
            return False
        # Compare squared prices by moving their rational parts across.
        return sh.shift_le(4*self.x*self.y, other.x+other.y,
                           4*other.x*other.y, self.x+self.y)

    def __str__(self):
        def root(v):
            h = isqrt(v.numerator*v.denominator)
            if h*h == v.numerator*v.denominator:
                return str(F(h, v.denominator))
            return f"sqrt({v})"
        return root(self.x) + ("+"+root(self.y) if self.y else "")


@dataclass(frozen=True)
class Event:
    price: Mass
    score: int
    offer: str


class Stream:
    """Blocks of n>=13. Index increases with price and with score."""

    def __init__(self, d, p, a, delta, k):
        self.d, self.p, self.a, self.delta = d, p, a, delta
        self.slacks = STAGES[d]
        self.m = len(self.slacks)
        end = max(0, 1+(p-13)//d)*self.m
        self.lo = bisect(0, end, lambda i: self.value(i) > sh.C(k)
                         and self.square(i) > k*k)
        self.hi = bisect(self.lo, end, lambda i: self.square(i) >= (k+1)**2)

    def low(self, i):
        return self.p-self.d*(i//self.m)

    def value(self, i):
        r, j = divmod(i, self.m)
        return self.d*sh.C(r) + r*(self.p-self.d*r) + j

    def times_root(self, i):
        n, s = self.low(i), self.slacks[i % self.m]
        return (self.p*self.a-self.delta*((self.d-1)*n-self.d*s))/self.d

    def square(self, i):
        return self.times_root(i)**2/self.a

    def price(self, i):
        return Mass(self.square(i))

    def event(self, i):
        s = self.slacks[i % self.m]
        return Event(self.price(i), self.value(i),
                     f"d={self.d} P={self.p} n={self.low(i)} s={s}")

    def after(self, price):
        return bisect(self.lo, self.hi, lambda i: self.price(i) > price)

    def at_least(self, price):
        return bisect(self.lo, self.hi, lambda i: self.price(i) >= price)

    def split_against(self, other, cut):
        """Mark first/last events on strict comparisons and all ambiguous ones."""
        l = self.at_least(other.price(other.lo))
        h = self.after(other.price(other.hi-1))
        if l >= h:
            return
        d, e = self.d, other.d
        assert d != e
        r = other.a/self.a
        # In the coordinate t=T*z_d, v_d and v_e are affine in t.
        # Compare Q_d-Q_e-v_d-2 and Q_e-Q_d-v_e-2 in Q(sqrt(r)).
        A = other.p*other.a/((e-1)*self.delta)
        B = -e/((e-1)*self.delta)
        k0 = F(other.p*(other.p-e), 2*e)+A/2-A*A/(2*e)
        k1 = B*(F(1, 2)-A/e)
        k2 = -r*B*B/(2*e)

        def diff(i, side):
            n = self.low(i)
            s = self.slacks[i % self.m]
            t = self.times_root(i)
            v = n-F(d*s, d-1)
            q = (self.p*(self.p-d)+v*(d-v))/(2*d)
            a = q-k0-k2*t*t
            b = -k1*t
            if side == 1:
                return a-v-2, b
            return -a-A-2, -b-B*t

        def state(i, side):
            a, b = diff(i, side)
            return radical_sign(a, b, r) > 0

        breaks = {l, h}
        for side in (1, -1):
            # A sampled quadratic has at most one extremum. Its consecutive
            # slope changes sign at most once, also on a nonuniform mesh.
            convex = (d > e) == (side == 1)

            def turned(i):
                a, b = diff(i, side)
                x, y = diff(i+1, side)
                v = radical_sign(x-a, y-b, r)
                return v >= 0 if convex else v <= 0

            vertex = bisect(l, h-1, turned)
            for u, v in ((l, vertex+1), (vertex+1, h)):
                if u >= v:
                    continue
                start = state(u, side)
                breaks.add(u)
                breaks.add(bisect(u, v, lambda i: state(i, side) != start))

        edges = sorted(breaks)
        for a, b in zip(edges, edges[1:]):
            if state(a, 1) or state(a, -1):
                cut(self.event(a))
                cut(self.event(b-1))
            else:
                # The two ambiguous intervals together have width <257 delta.
                if b-a > 774:
                    raise ArithmeticError("Unexpected overlap size")
                for i in range(a, b):
                    cut(self.event(i))


@dataclass(frozen=True)
class Run:
    """An isolated jump or the half-open index range [lo, hi) of a stream."""
    previous: int
    initial: Event
    stream: object = None
    lo: int = 0
    hi: int = 1

    @property
    def size(self):
        return self.hi-self.lo

    def jump(self, j):
        if not 0 <= j < self.size:
            raise IndexError(j)
        if not j:
            return self.previous, self.initial
        i = self.lo+j
        return self.stream.value(i-1), self.stream.event(i)

    def inner_starts(self):
        if self.size == 1:
            return 0, 0
        m = self.stream.m
        first = (self.lo//m+1)*m
        if first >= self.hi:
            return 0, 0
        return 1+(self.hi-1-first)//m, self.stream.low(first)-m+1


class Table:
    def __init__(self, k, c, runs):
        self.k, self.c, self.runs = k, c, tuple(runs)
        self.J = sum(t.size for t in runs)
        self.B = self.H = 0
        self.last = sh.C(k)
        for run in runs:
            count, largest = run.inner_starts()
            h = run.initial.score-run.previous
            assert self.last == run.previous and h > 0
            self.B += count+(h >= 2)
            self.H = max(self.H, h, largest)
            self.last = run.jump(run.size-1)[1].score

    def jump(self, index):
        """Return (previous, Event) for a positive one-based index."""
        if not 1 <= index <= self.J:
            raise IndexError(f"Jump number must be in [1, {self.J}]")
        for run in self.runs:
            if index <= run.size:
                return run.jump(index-1)
            index -= run.size
        raise ArithmeticError("Missing jump")

    def exact_hits(self, inv):
        """A counts distinct interior target scores, including endpoint ties."""
        if not self.c:
            raise ValueError("--hits requires c > 0")

        def new_at(prev):
            if prev+1 >= sh.C(self.k+1):
                return 0
            complete, lists = inv.tie_lists(prev+1, self.c)
            assert complete
            scores = {inv.score(self.c, v) for v in lists}
            assert scores and min(scores) > prev
            return len(scores-{sh.C(self.k+1)})

        result = new_at(self.last)
        for run in self.runs:
            result += new_at(run.previous)
            if run.size > 1:
                # No competitor can beat the preceding event of this stream
                # at an interior price in a strict comparison interval.
                result += run.size-1
                if run.stream.d != 2:
                    result += run.inner_starts()[0]
        return result


def stable(k, c):
    # ck >= 6-2*sqrt(2) with no rounding.
    return k >= 5 and (c*k >= 6 or (6-c*k)**2 <= 8)


def small(k, c, a, add):
    """All statics, all ordinary whole-label choices, and every tested slack."""
    for name, w in sh.candidates(k, (k+1)**2, c):
        add(name, w)
    for d in D:
        low = sh.floor_sqrt(d*d*k*k/a[d])
        high = sh.floor_sqrt(d*d*(k+1)**2/a[d])
        for p in range(low, high+2):
            r = p % d
            basic = (r,) if r else ()
            bonus = tuple(map(int, sh.BASES[d][r])) if d in sh.BASES else basic
            for word in {basic, bonus}:
                if sum(word) <= p:
                    w = sh.pack(((p-sum(word))//d, a[d]),
                                *((1, a[i]**2/a[d]) for i in word))
                    add(f"d={d} ordinary", w)
            for n in range(r or d, p+1, d):
                for s in range(min(n-1, d-2)+1):
                    q, w = sh.correction(d, s, n, p)
                    for total, labels in ((n, ()), (n+d*q, w)):
                        tail = ((1, a[i]**2/a[d]) for i in labels)
                        add(f"d={d} P={p} n={n} s={s}",
                            sh.pack(((p-total)//d, a[d]),
                                    (total-sum(labels), 1/a[d]), *tail))
    if k >= 6:
        for v in (2*k*(k-1)+4, F((2*k-1)**2, 2)):
            j = sh.floor_sqrt(v)
            p = j + (j*j < v) + 1
            for n in range(p % 2 or 2, p+1, 2):
                add("two-value", sh.paired((p-n)//2, n, a[2]))


def build(k, c, *, expand=False):
    """Return a Table. expand=True is for tests on modest row indices only."""
    c = sh.budget_shift(c)
    if type(k) is not int or k < 0:
        raise ValueError("Require a nonnegative integer row")
    if k < 2:
        return Table(k, c, [])
    points, streams = {}, []
    left, right = Mass(F(k*k)), Mass(F((k+1)**2))
    baseline = sh.C(k)

    def cut(event):
        t = event.price
        if event.score <= baseline or not left < t < right:
            return
        if t not in points or event.score > points[t].score:
            points[t] = event

    def add(name, w):
        if w is not None:
            mass = Mass.of(w)
            if left < mass < right:
                cut(Event(mass, sh.score(w, c), name))

    a = [F(0)]+[(d-c)/(1-c) for d in range(1, 8)]
    delta = c/(1-c)
    if not c:
        for w in sh.ordinary_candidates((k+1)**2):
            add("ordinary c=0", w)
    elif stable(k, c):
        # At these rows thresholds involving more than k labels are inactive.
        for n, tail in (
                (2, ((2, a[2]),)),
                (5, ((2, a[5]), (1, a[3]**2/a[5]))),
                (4, ((2, a[2]), (1, a[3]**2/a[2]))),
                (8, ((4, a[5]),))):
            if k >= n:
                add("stable", sh.pack((k-n, 1), *tail))
    elif k < 45:
        small(k, c, a, add)
    else:
        for name, w in sh.candidates(k, (k+1)**2, c):
            if name.startswith("stable") or "padded" in name:
                add(name, w)

        for d in D:
            low = sh.floor_sqrt(d*d*k*k/a[d])
            high = sh.floor_sqrt(d*d*(k+1)**2/a[d])
            for p in range(low+1, high+2):
                r = p % d
                H = (p*(p-d)+r*(d-r))//(2*d)
                if H+3 <= baseline:
                    continue
                bonus = (d >= 6)+((d >= 5) and r == 0)
                cut(Event(Mass(F(p*p, d*d)*a[d]), H+bonus, f"d={d} ordinary"))
                seq = Stream(d, p, a[d], delta, k)

                # Short blocks, including all exceptional corrections.
                for n in range(r or d, min(p, 12)+1, d):
                    value = d*sh.C((p-n)//d)+n*((p-n)//d)
                    for slack in range(min(n-1, d-2)+1):
                        q, _ = sh.correction(d, slack, n, p)
                        w = (d-1)*n-d*slack
                        price = Mass((p*a[d]-delta*w)**2/(d*d*a[d]))
                        height = value+sh.base(d, slack, n)+int(q > 0)
                        cut(Event(price, height, f"d={d} P={p} n={n} s={slack}"))

                if seq.lo == seq.hi:
                    continue
                if expand or k < 128:
                    for i in range(seq.lo, seq.hi):
                        cut(seq.event(i))
                else:
                    cut(seq.event(seq.lo))
                    cut(seq.event(seq.hi-1))
                    streams.append(seq)

    for i, seq in enumerate(streams):
        for other in streams[i+1:]:
            if seq.price(seq.lo) > other.price(other.hi-1):
                continue
            if other.price(other.lo) > seq.price(seq.hi-1):
                continue
            seq.split_against(other, cut)
            other.split_against(seq, cut)

    current, last_price, runs = baseline, left, []
    for price in sorted(points):
        # In a gap all competing events of two streams have one strict order.
        # The sequence with highest end score supplies all new records.
        end_score, winner = current, None
        for seq in streams:
            if seq.price(seq.lo) >= price or seq.price(seq.hi-1) <= last_price:
                continue
            stop = seq.at_least(price)
            if (stop > seq.lo and seq.value(stop-1) > end_score
                    and seq.price(stop-1) > last_price):
                end_score = seq.value(stop-1)
                winner = (seq, stop)
        if winner is not None:
            seq, end = winner
            start = bisect(seq.after(last_price), end, lambda i: seq.value(i) > current)
            assert start < end
            runs.append(Run(current, seq.event(start), seq, start, end))
            current = end_score

        event = points[price]
        for seq in streams:
            if not seq.price(seq.lo) <= price <= seq.price(seq.hi-1):
                continue
            i = seq.at_least(price)
            if seq.price(i) == price and seq.value(i) > event.score:
                event = seq.event(i)
        if event.score > current:
            runs.append(Run(current, event))
            current = event.score
        last_price = price
    return Table(k, c, runs)


def companion(root):
    """Load the local inverse classifier only for --hits or --inverse."""
    path = (root / "inverse").resolve()
    if not (path / "inverse.py").is_file():
        raise FileNotFoundError("Use --root to point to the parent of inverse/")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(path))
    try:
        import inverse
    finally:
        sys.path.pop(0)
    if Path(inverse.__file__).resolve().parent != path:
        raise ImportError("Wrong inverse module")
    return inverse


def jump_list(table):
    return [(prev, e.price, e.score) for run in table.runs
            for prev, e in (run.jump(i) for i in range(run.size))]


def inverse_check(table, inv):
    k, c = table.k, table.c
    prev, end, hits, expected = sh.C(k), sh.C(k+1), 0, []
    while prev < end:
        ok, vectors = inv.tie_lists(prev+1, c)
        assert ok and vectors
        prices = {Mass.of(sh.pack(*((n, x) for x, n in v))) for v in vectors}
        assert len(prices) == 1
        scores = {inv.score(c, v) for v in vectors}
        best = max(scores)
        assert prev < best <= end
        if best < end:
            expected.append((prev, prices.pop(), best))
        hits += len(scores-{end})
        prev = best
    assert expected == jump_list(table), (k, c, expected, jump_list(table))
    assert hits == table.exact_hits(inv), (k, c, hits, table.exact_hits(inv))
    return len(expected)


def verify(inv=None):
    if not __debug__:
        raise RuntimeError("Run without -O")
    coincident = F(6, 23765)
    T = build(62, coincident)
    target = [s for p, t, s in jump_list(T) if t > Mass(F("62.935")**2)
              and t <= Mass(F(94109401, 23759))]
    assert target == [1904, 1911, 1914, 1920, 1921, 1927, 1932, 1935, 1936]
    assert build(45, F(1, 5)).J == 0
    assert build(203, F(1, 65)).J == 2
    assert build(62, 0).last == sh.ordinary(F("62.99999999999")**2)
    count = jumps = checked = 0
    rows = [(k, F(1, k*k)) for k in (45, 62, 99, 128, 152, 199, 413, 925,
                                      3542, 11891, 58614, 90389)]
    collisions = [(6402, F(690, 9839393)), (6424, F(2130, 61917257)),
                  (7616, F(390, 36261323)), (12199, F(3, 1476097)),
                  (9984, F(5655, 747743336)), (10322, F(5334, 1118918905))]
    rows += collisions
    rows += [(k, F(a, 100*k)) for a in (7, 38, 101, 198, 317)
             for k in (191, 672, 3851, 71543, 1000003)]
    # Equality of two different neutral prices gives genuine collisions.
    for d, e in ((2, 3), (3, 5), (5, 6), (6, 7)):
        for p in (351, 2047, 32531, 1048571, 3000023):
            q = isqrt(p*p*e//d)
            c = F(d*e*(e*p*p-d*q*q), e*e*p*p-d*d*q*q)
            k = sh.floor_sqrt(F(p*p, d*d)*(d-c)/(1-c))
            if 0 < c < 1:
                rows.append((k, c))
    for k, c in rows:
        t = build(k, c)
        raw = build(k, c, expand=True)
        assert jump_list(t) == jump_list(raw), (k, c)
        assert (t.J, t.B, t.H, t.last) == (raw.J, raw.B, raw.H, raw.last)
        jumps += t.J
        count += 1
        if t.J:
            for j in {1, (t.J+1)//2, t.J}:
                p, e = t.jump(j)
                assert (p, e.price, e.score) == jump_list(raw)[j-1]
    if inv:
        small_cases = [(k, F(1, 65)) for k in range(2, 46)]
        small_cases += [(k, F(1, 5)) for k in (2, 4, 8, 9, 10, 13, 14, 16, 46)]
        small_cases += [(k, F(7, 16)) for k in (3, 4, 5, 6, 11, 12)]
        small_cases += [(k, F(1, 1000000)) for k in (3, 4, 9, 21, 22, 23, 45, 93)]
        small_cases += [(62, coincident), (202, F(1, 65)), (413, F(1, 413**3)),
                        (58614, F(1, 58614**2))]
        small_cases += collisions[:3]
        for k, c in small_cases:
            checked += inverse_check(build(k, c), inv)
        print(f"Inverse comparison: {len(small_cases)} rows, {checked} jumps")
        assert build(58614, F(1, 58614**2)).exact_hits(inv) == 389
    # A long stream must stay compressed even with arbitrary precision inputs.
    big = 10**50
    table = max((build(big+i, F(1, big)) for i in range(4)), key=lambda t: t.J)
    assert table.J > 10**22 and len(table.runs) < 200
    assert table.jump(table.J)[1].score == table.last
    print(f"Expanded comparison: {count} rows, {jumps} jumps")
    print(f"Large row: k={table.k}, J={table.J}, runs={len(table.runs)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", help="nonnegative integer row or verify")
    parser.add_argument("c", nargs="?", type=F)
    parser.add_argument("--at", type=int, help="one-based jump number")
    parser.add_argument("--list", action="store_true", help="print every jump")
    parser.add_argument("--hits", action="store_true", help="also count exact targets")
    parser.add_argument("--inverse", action="store_true", help="enable inverse verification")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    if args.row == "verify":
        verify(companion(args.root) if args.inverse else None)
        return
    if args.c is None:
        parser.error("supply c as a rational number")
    if args.hits and not args.c:
        parser.error("--hits requires c > 0")
    if args.inverse:
        parser.error("--inverse applies only to verify")
    if args.at is not None and args.list:
        parser.error("choose --at or --list")
    try:
        t = build(int(args.row), args.c)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"k={t.k} c={t.c} J={t.J} B={t.B} H={t.H} last={t.last} runs={len(t.runs)}")
    if args.hits:
        print(f"A={t.exact_hits(companion(args.root))}")

    def show(i, pair):
        prev, e = pair
        print(f"#{i} T={e.price}  {prev} -> {e.score}  (+{e.score-prev})  {e.offer}")
    if args.at is not None:
        if not 1 <= args.at <= t.J:
            parser.error(f"jump number outside 1..{t.J}")
        show(args.at, t.jump(args.at))
    if args.list:
        i = 0
        for run in t.runs:
            for j in range(run.size):
                i += 1
                show(i, run.jump(j))


if __name__ == "__main__":
    main()
