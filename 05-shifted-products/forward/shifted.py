"""Exact rational calculations for the shifted-floor problem (Python 3.9+).

    python -B shifted.py row 202 999/1000 1/65
    python -B shifted.py original 50 1/65
    python -B shifted.py onset 1/65
    python -B shifted.py first 2/1683
    python -B shifted.py verify

A witness is a tuple of (multiplicity, square of normalized coordinate).
Every score and every budget comparison uses integer or rational arithmetic.
For every shift in [0, 1) the forward value uses the full-coverage theorem
in Part VIII, Section 8. Earlier analytic bounds are independent checks.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import sys
from math import isqrt

import two_value


def rational(v):
    if isinstance(v, float):
        raise TypeError("Use an exact string, integer or Fraction.")
    return F(v)


def budget_shift(c):
    c = rational(c)
    if not 0 <= c < 1:
        raise ValueError("Require 0 <= c < 1.")
    return c


def shift(c):
    c = rational(c)
    if not 0 < c < 1:
        raise ValueError("Require 0 < c < 1.")
    return c


def C(k):
    return k * (k - 1) // 2


def floor_sqrt(x):
    return isqrt(x.numerator // x.denominator)


def ceil_diff(x, y):
    """Ceiling of x - sqrt(y), rational x,y and y >= 0."""
    a = x.numerator // x.denominator
    b = floor_sqrt(y)
    return a - b + int((b + (x - a))**2 > y)


def shift_le(x, i, y, j):
    """sqrt(x)-i <= sqrt(y)-j, including ties."""
    d = i - j
    if d >= 0:
        w = x - y - d*d
        return w <= 0 or w*w <= 4*d*d*y
    w = y - x - d*d
    return w >= 0 and w*w >= 4*d*d*x


def pack(*items):
    counts = Counter()
    for count, square in items:
        if count < 0 or square < 0:
            raise ValueError("Negative count or squared value")
        if count and square:
            counts[F(square)] += count
    return tuple((n, x) for x, n in sorted(counts.items(), reverse=True))


def paired(n, l, square):
    return pack((n, square), (l, 1 / F(square)))


def roots(witness):
    """Squared sums of groups of commensurable radicals."""
    groups = []
    for n, x in witness:
        for i, y in enumerate(groups):
            z = x / y
            p, q = isqrt(z.numerator), isqrt(z.denominator)
            if p*p == z.numerator and q*q == z.denominator:
                groups[i] = y * (1 + F(n*p, q))**2
                break
        else:
            groups.append(x*n*n)
    return groups


def fits(witness, t2):
    groups = roots(witness)
    if len(groups) <= 1:
        return sum(groups) <= t2
    if len(groups) != 2:
        raise ArithmeticError("Unexpected number of radical classes")
    x, y = groups
    w = t2 - x - y
    return w >= 0 and w*w >= 4*x*y


def score(witness, c):
    def points(x):
        v = (1-c)**2 * x
        j = floor_sqrt(v)
        return j + int(v >= (j+1-c)**2)

    same = sum(C(n)*points(x*x) for n, x in witness if n > 1)
    return same + sum(n*m*points(x*y)
                      for (n, x), (m, y) in combinations(witness, 2))


def first(c):
    """Every globally cheapest (k, squared total mass, witness), Part IX."""
    c = shift(c)
    a = (2-c)/(1-c)
    winners = [(2, F(8), paired(1, 2, 2))]
    for x, m, l in [(1, 2, 1), (5, 4, 1), (3, 3, 2)]:
        while True:
            k = (x+1)//2
            n = (m+1-l)//2
            total = (n*a+l)**2/a
            j, best, _ = winners[0]
            if k > 1 and shift_le(total, k, best, j):
                if not shift_le(best, j, total, k):
                    winners.clear()
                winners.append((k, total, paired(n, l, a)))
            # omega^2 >= c/8. Beyond omega*Y >= 3 each orbit price
            # increases since D is 7 or 9 and the small count is fixed.
            if c*x*x >= 72:
                break
            x, m = 3*x+4*m, 2*x+3*m
    return sorted(winners)


# Part II, Section 4. The lists contain only non-unit labels.
T = {
    6: ((0, 1), (1, 2), (1, 2, 3), (2, 3), (3, 4)),
    7: ((0, 1), (1,), (1, 2), (1, 3), (2, 3), (3,)),
}
SIX = (("34", "233"), ("234", "2233"), ("334", "2333", "22233"),
       ("2334", "22333"), ("22334", "222333"))


def base(d, s, n):
    e = max(3, d - 3)
    return int(s >= e and n >= e+2) + int(s >= e+1 and n >= e+4)


def correction(d, s, n, P):
    """Return q and non-unit labels for the best feasible extra level."""
    f = base(d, s, n)
    if d in T:
        for q in (1, 2):
            if n+d*q > P:
                break
            for a in range(s+1):
                t = n-q-a
                if t not in T[d][a] or base(d, a, n) != f:
                    continue
                if d == 6:
                    word = SIX[a][T[6][a].index(t)] + "34"*(q-1)
                    return q, tuple(map(int, word))
                count = 2*q+t
                b = 2 if a % 2 else 3
                h = (6*q+a-(b-1)*count)//2
                return q, (b,)*(count-h) + (b+2,)*h
    return 0, (2,)*f + ((max(3, d-3),) if f else ())


def levels(d, t2, a, delta):
    """Ordinary p, extra P=p+1, smallest low count n, slack s."""
    p = floor_sqrt(d*d*t2/a)
    P = p+1
    need = ceil_diff(P*a/delta, d*d*t2*a/delta**2)
    n = (need+d-2)//(d-1)
    n += (P-n) % d
    return p, P, n, ((d-1)*n-need)//d


def one_numerator(p, t2, a, delta):
    """Least positive number of small entries at a two-value numerator."""
    l = max(1, ceil_diff(p*a/delta, 4*t2*a/delta**2))
    l += (p-l) % 2
    if l <= p:
        return paired((p-l)//2, l, a)


BASES = {
    5: ("23", "1", "2", "3", "4"),
    6: ("2334", "34", "233", "234", "334", "23"),
    7: ("3335", "35", "333", "244", "335", "444", "33"),
}
MIX = {(2, 0): ((3, 1), (6, 0)), (2, 1): ((5, 0), (4, 1)),
       (5, 1): ((3, 1),), (5, 4): ((3, 0), (4, 1)), (5, 2): ((4, 0),)}


def special(d, j, a):
    """Yield (name, label sum, tail) at the ordinary numerator."""
    options = []
    if d == 3:
        options.append((4-j, 1))
        if j == 0:
            u, v = a[2], a[3]
            yield "X", 9, pack((1, u/v), (2, v/u), (1, u*v))
    if d == 5:
        if j:
            options.append((6-j, 1))
        if j in (0, 2, 3):
            options.append((7-j, 2))
    if d == 6 and j:
        options.append((8-j, 2))
    for n, l in options:
        h2 = a[d-1]**2/a[d]
        yield "A", (d-1)*n+l, paired(n, l, h2)
    for n, l in MIX.get((d, j), ()):
        e, b = (5, 1) if d == 2 else (2, 2)
        yield "M", 3*n+b*l, pack((n, a[e]), (l, a[2]**2/a[5]))


def candidates(k, t2, c):
    """Generate constructions. We reprice all pairs even at small k."""
    delta = c/(1-c)
    a = [F(0)] + [(i-c)/(1-c) for i in range(1, 8)]
    yield "baseline", pack((k, 1))
    for name, A, tail in [
            ("stable J", 5, ((1, a[3]**2/a[5]), (2, a[5]))),
            ("stable r", 2, ((2, a[2]),)),
            ("stable V", 8, ((4, a[5]),)),
            ("stable U", 4, ((2, a[2]), (1, a[3]**2/a[2])))]:
        if k >= A:
            yield name, pack((k-A, 1), *tail)

    if k == 2:
        yield "binary 2", paired(1, 2, 2)
    if k == 4:
        yield "binary 4", paired(2, 3, F(3, 2))
    # Small rows, including the moderate-shift offers cited in README.
    offers = {
        3: [(2, 2, 1)],
        4: [(3, 2, 2), (2, 2, 3), (2, 3, 1)],
        5: [(2, 3, 2)], 6: [(2, 4, 1), (3, 3, 3)], 8: [(2, 5, 2)],
        9: [(3, 4, 5), (3, 5, 2), (2, 5, 4), (2, 6, 2)],
        10: [(2, 6, 3), (2, 7, 1), (3, 5, 4), (3, 6, 1)],
        11: [(2, 7, 2), (3, 6, 2)], 12: [(2, 7, 4)],
        13: [(2, 8, 3), (2, 9, 1)], 15: [(2, 9, 4)], 16: [(2, 11, 1)],
        18: [(2, 11, 4), (2, 12, 2)], 20: [(2, 12, 5)],
    }
    for d, n, l in offers.get(k, ()):
        yield "small pair", paired(n, l, a[d])
    if k == 9:
        yield "row 9 U", pack((3, a[4]), *paired(2, 1, a[3]**2/a[4]))
        yield "row 9 V", pack((2, a[6]), (1, a[4]**2/a[6]),
                              (2, a[3]**2/a[6]), (1, a[2]**2/a[6]))
    if k == 11:
        yield "row 11 H", pack((5, a[3]), *paired(2, 1, a[2]**2/a[3]))
    if 21 <= k <= 23:
        yield "continuation 213", pack((7, a[3]*a[5]/a[7]),
                                       (4, a[3]*a[7]/a[5]),
                                       (1, a[5]*a[7]/a[3]))
    if k == 7:
        for d, n, l in [(3, 4, 1), (2, 4, 3), (2, 5, 1)]:
            yield "small pair", paired(n, l, a[d])
    if k == 8:
        v = (2*a[2]+1)/4
        yield "asymmetric", pack((2, a[2]**2/v), (4, v), (1, 1/v))
    if k in (4, 5, 6):
        r, l = {4: (2, 1), 5: (2, 2), 6: (3, 2)}[k]
        v = (a[2]+l)/r
        yield "asymmetric", pack((1, a[2]**2/v), (r, v), (l, 1/v))

    # Both single-numerator theorems, Parts IV and IX.
    if k >= 6:
        for v in (2*k*(k-1)+4, F((2*k-1)**2, 2)):
            j = floor_sqrt(v)
            p = j + (j*j < v) + 1
            w = one_numerator(p, t2, a[2], delta)
            if w is not None:
                yield "two-value", w

    for d in (2, 3, 5, 6, 7):
        p, P, n, s = levels(d, t2, a[d], delta)
        j = p % d
        simple = (j,) if j else ()
        bonus = tuple(map(int, BASES[d][j])) if d in BASES else simple
        for labels in (simple, bonus):
            if sum(labels) <= p:
                tail = ((1, a[i]**2/a[d]) for i in labels)
                yield f"d={d} ordinary", pack(((p-sum(labels))//d, a[d]), *tail)
        for name, S, tail in special(d, j, a):
            if S <= p and (p-S) % d == 0:
                yield f"d={d} {name}", pack(((p-S)//d, a[d]), *tail)
        if n <= P:
            q, labels = correction(d, s, n, P)
            S = n+d*q
            for total, word in ((n, ()), (S, labels)):
                tail = ((1, a[i]**2/a[d]) for i in word)
                yield f"d={d} extra", pack(((P-total)//d, a[d]),
                                          (total-sum(word), 1/a[d]), *tail)
    for gain in (1, 2):
        m = (1 if k % 2 else 3) + gain
        rest = 2*k-(gain-1)-3*m
        if rest >= 0 and rest % 4 == 0:
            yield "d=4", pack((rest//4, a[4]), *paired(m, gain, a[3]**2/a[4]))

    # Allow each of the 28 fixed tails to take its own maximal padding.
    # This also covers a favorable residue at small k.
    for d in (2, 3, 5, 6):
        for j in range(d):
            for tag, _, tail in special(d, j, a):
                w = padded(a[d], tail, t2)
                if w is not None:
                    yield f"d={d} padded {tag}", w
    for n in (2, 3, 4, 5):
        tail = paired(n, 1 + n % 2, a[3]**2/a[4])
        w = padded(a[4], tail, t2)
        if w is not None:
            yield "d=4 padded", w


def ordinary_families():
    """The 52 unshifted families. See the repository theorem in README."""
    for d, words in [(1, ("",)), (2, ("", "1")), (3, ("", "1", "2")),
                     (5, BASES[5]), (6, BASES[6]), (7, ("4442", "44", *BASES[7][2:]))]:
        for word in words:
            yield d, pack(*((1, F(int(i)**2, d)) for i in word))
    for d, a, b, l, counts in [
            (12, 6, 4, 3, (1, 2, 3)), (36, 12, 9, 4, (2, 4)),
            (36, 12, 9, 8, (3, 5)), (80, 20, 16, 5, (2, 3, 4, 5)),
            (80, 20, 16, 10, (2, 4, 5)), (150, 30, 25, 12, (3, 4, 5, 6, 7))]:
        for count in counts:
            yield F(a*a, d), pack((count, F(b*b, d)), (1, F(l*l, d)))
    for n, l in ((3, 1), (4, 1), (5, 0), (6, 0)):
        yield 2, pack((n, 5), (l, F(4, 5)))
    for n, l in ((3, 0), (3, 1), (4, 0), (4, 1)):
        yield 5, pack((n, 2), (l, F(4, 5)))
    yield 3, pack((1, F(2, 3)), (2, F(3, 2)), (1, 6))


def padded(a, tail, t2):
    """Largest feasible count of sqrt(a) appended to a fixed tail."""
    a = F(a)
    n = floor_sqrt(t2/a) - sum(floor_sqrt(y/a) for y in roots(tail))
    while n >= 0:
        w = pack((n, a), *tail)
        if fits(w, t2):
            return w
        n -= 1
    return None


def ordinary_candidates(t2):
    for a, tail in ordinary_families():
        w = padded(a, tail, t2)
        if w is not None:
            yield w
    fixed = pack((7, F(15, 7)), (4, F(21, 5)), (1, F(35, 3)))
    if fits(fixed, t2):
        yield fixed


def ordinary(t2):
    return max(score(w, F(0)) for w in ordinary_candidates(t2))


def ordinary_lower(target, lower):
    """Lower enclosure of the ordinary minimum from the 52 families and 213."""
    best = None
    for d, tail in ordinary_families():
        # With n new main entries the score is d*C(n)+A*n+tail_score.
        d = int(d)
        tail_score = score(tail, F(0))
        A = sum(n*floor_sqrt(d*x) for n, x in tail)
        need = target - tail_score
        n = 0
        if need > 0:
            n = (isqrt((2*A-d)**2+8*d*need)+d-2*A)//(2*d)
            n += int(d*C(n)+A*n < need)
        price = n*lower(d) + sum(m*lower(x) for m, x in tail)
        if best is None or price < best:
            best = price
    if target <= 213:
        best = min(best, lower(F(224**2, 105)))
    return best


def rounding_bound(k, target, T, c, lower, upper):
    """Part XVII. True excludes the target, given the cap test and both base candidates."""
    a, A = lower(2), upper(2)
    h, H = lower(3), upper(3)
    t = lower((2-c)/(2-2*c))
    z = lower((3-c)/(3-3*c))
    if z <= 1:
        return False
    low = max(k+F(1, 2) if k >= 200 else F(k), ordinary_lower(target, lower))
    high = T
    for _ in range(8):
        if high < low:
            return True
        # The multiplier t charges all mass except at most n+2S.
        rad = high*high-2*target-a*(high+1)+F(9, 4)
        if rad < 0:
            return True
        support = 2*A-1+2*upper(rad)
        high = min(high, (T+(t-1)*support)/t)
    if high < low:
        return True
    # The first possible integer part at E >= 1 is two from row 200.
    top = (A*high)//1
    err = (2 if k >= 200 else 1)+max(0, a*low-top)
    for p in range((a*low)//1, top+1):
        gap = target - (p-1)**2//4
        if gap <= 0:
            e = F(17, 5)*lower(10)-10 if k >= 200 else F(1, 2)
        elif gap > 3-(p % 2):
            continue
        elif p % 2:
            e = 5*lower(10)-15 if gap == 1 else F(22, 5)*lower(10)-13
        else:
            e = F(17, 5)*lower(10)-10 if gap == 1 else 6*lower(10)-18
        e = max(e, a*low-p)
        if p+e <= A*high:
            err = min(err, e)

    d = A*(H-a)
    ell = H-a+F(3, 8)
    if err < A-1:
        return False
    # Round down the largest allowed slope, round up the cost.
    w = 4*(2*err-d)/A
    if w <= 0:
        return False
    # Use the true parameter err/(sqrt(2)-1), rounding it up in the cost.
    alpha = H-F(3, 4)+err/(4*(a-1))
    # Choose one slope by maximizing the margin at the lower endpoint.
    req = low-(T-low)/(z-1)
    r = min(w, F(2, 5)*(req-2*alpha-2*ell))
    if r <= 0:
        return False
    cost = (alpha+r)**2+(2*ell+r/2)**2
    # The margin is concave, so the two endpoint tests suffice.
    return all(r*(y-(T-y)/(z-1)) > y*y-2*target-h*y+cost
               for y in (low, high))


def within_line(k, t2, c, padding=F(0)):
    """sqrt(t2) <= k + (sqrt(3)-1)/2 + ck/3 + padding, k >= 1."""
    x = k - F(1, 2) + k*c/3 + padding
    y = t2 - x*x - F(3, 4)
    return y <= 0 or y*y <= 3*x*x


def within_sharp_line(k, t2, c):
    """Part XIV, the exact 1/k coefficient, with k >= 5."""
    v = 1 - F(5, k)
    x = k + k*c/3 + F(20, 9*k) - v/2
    y = t2 - x*x - 3*v*v/4
    return y <= 0 or y*y <= 3*x*x*v*v


def certified_lattice(k, c, target):
    """Next-target test of Part VIII, Section 6, including the direct variant."""
    if k < 50 or 4*c*k > 1 or not C(k)+3 <= target <= C(k+1):
        return False
    indices = []
    for d in (2, 3, 5, 6, 7):
        n = (1+isqrt(1+8*(target//d)))//2
        p = d*n + (target-d*C(n)+n-1)//n
        m, j = divmod(p-1, d)
        if target - d*C(m) - m*j <= 3:
            return False
        indices.append((d, p))
    y2 = min([F((k+1)**2)] + [(d-c)*p*p/((1-c)*d*d) for d, p in indices])
    D = y2 - 2*target
    if (D+F(151, 10))**2 >= 8*y2 or 16*c*c*y2 > 1:
        return False
    if 10000*c*c*y2 <= 1:
        return True
    for d, p in indices:
        if p*p > d*y2:
            continue
        a = (d-1)*c/(d*(1-c))
        L = 1+2*d*(d-1)
        K2 = sum(F(i*i, i*i % d) for i in range(1, d))
        if a*L >= 1 or (a*d*D)**2*K2 > (F(19, 10)*(1-a*L))**2:
            return False
    return True


def independent_bounds(k, t2, c, value):
    """Prove optimality or return rigorous upper bounds for the rest."""
    if k <= 11:
        return value, "small-row theorem"
    if c >= F(1, 8):
        return value, "shift at least 1/8"
    if k >= two_value.onset(c)-1:
        return value, "IV–V, last exceptional row and stable range"
    if within_line(k, t2, F(0)):
        return value, "IX, sharp bound for the two-value formula"
    if k >= 35 and c <= F(1, 10) and 100*k*c >= 259:
        return value, "IV, quantitative two-value lemma"
    if within_sharp_line(k, t2, c):
        return value, "XIV, sharp moving range for two values"
    if k >= 200:
        j = value+1-C(k)
        if t2 <= (k+F(14, 25)+3*c*k/8+(j-F(75, 8))/k)**2:
            return value, "XVIII, finite range for two reciprocal constructions"
    if k >= 10**100:
        return value, "II and VIII, joint formula"
    if k >= 10**12:
        return value, "VIII, finite catalogue and integer labels"
    if k >= 1000:
        return value, "VIII supplement, reduction to 1,000 rows"
    if c >= F(1, 20):
        return value, "VIII supplement, shift at least 1/20"
    if c*10**42*(k+2)**8 <= 1:
        return value, "VIII, continuation at small shifts"
    if c <= F(1, 1000) and value+1 in (213, 381):
        return value, "VIII, continuation at 213 or 381"
    if certified_lattice(k, c, value+1):
        return value, "VIII, lattice test for one more point"

    # At this point k < k0(c)-1, so ck < 6-2*sqrt(2) by Part IV.
    if 6-k*c <= 0 or (6-k*c)**2 < 8:
        raise ArithmeticError("Inconsistent stabilization index")
    scale = 1 << (k.bit_length()+56)
    unit = F(1, scale)

    def lower(x):
        return F(floor_sqrt(x*scale*scale), scale)

    def upper(x):
        v = lower(x)
        return v if v*v == x else v + unit

    t_lo, t_hi = lower(t2), upper(t2)
    # Part XIII A. Substitute an upper endpoint for the increasing quadratic.
    beta = c/2
    a2 = (2-c)/(1-c)
    astar = 1+1/a2-beta
    g = (astar+beta*t_hi)*t_hi-(astar-F(1, 2)+beta*t_hi)**2
    diag = (t_hi**2-g+F(3, 10))//2
    if diag <= value:
        return value, "XIII, weighted diagonal bound"

    # The ordinary and graph-transfer bounds are both target sensitive.
    a, h = lower(2), lower(3)
    s = upper(2)-F(1, 2)
    t = lower(a2/2)
    t3 = lower((3-c)/(3*(1-c)))
    ratio = upper(2/a2)
    slope_cap = 2*s+2*upper(upper(2)*k+4)
    hi = min(diag, C(k+1))
    if hi <= value:
        return value, "bound for the whole row"

    if k >= 200 and 3*c*k <= 4:
        # Part XVIII (6). Round R up and p down.
        R = upper(5*(1-c)*t2/(5-c))
        w5 = 2*k*(1-lower(5*(1-c)/(5-c)))
        gamma = F(17, 5)*lower(10)-10
        p = min(lower(5), a+2*gamma/upper(2)-3*w5/8,
                h+1/upper(3)-w5/6, F(7, 3)-w5/16)
        hi = min(hi, (R*R-p*R+36)//2)
        if hi <= value:
            return value, "XVIII, row bounds for three competing lines"

    # Part XIV A, (16). All radical rounding here enlarges the upper bound.
    R0 = upper(3*(1-c)*t2/(3-c))
    w = (1 - 1/upper((3-c)/(3*(1-c))))*(t_hi+R0-h)
    cap = C(k)+2
    if w <= F(136, 100):
        if w <= F(1085, 1000):
            defect = max(F(1715, 1000)+F(366, 1000)*w+F(5, 4)*w*w,
                         (upper(3)/2+w)**2)
        else:
            defect = F(381, 100)+F(531, 100)*(w-F(1085, 1000))
        cap = C(k)
        for j, offset, v in ((1, F(813, 1000), F(928, 1000)), (2, F(944, 1000), F(1))):
            rad = (k+v)**2-2*(C(k)+j)-a*(k+v+1)+F(9, 4)
            cost = k+offset
            penalty = 2*s+2*upper(max(F(0), rad))
            if t_hi >= cost + (t-1)*max(F(0), cost-penalty):
                cap = C(k)+j
        hi = min(hi, max(cap, (R0*R0-h*R0+defect)//2))
        if hi <= value:
            return value, "XIV, row bound for the third main value"

    def excluded(target):
        # Parts XIII B and XIV. Round R down, h up and t down.
        v = upper(3)-a
        rad = 8*target-F(34, 5)
        R = (h+lower(rad))/2
        Rhi = (upper(3)+upper(rad))/2
        penalty = 2*s+2*upper(v*Rhi+s*s-F(49, 20))
        if R+(R-penalty)*(t-1) > t_hi:
            return "XIII, demand graph transfer"
        if k >= 40 and R+(R-8)*(t3-1) > t_hi:
            return "XIV, lower bound for the third main value"
        if k < 14:
            return ""
        # Part XIII. (3) and the shift-zero inequality with an upper
        # rounding of the ordinary budget. Never round a cost down here.
        rad = t2-a*(t_lo+1)+F(9, 4)-2*target
        if rad < 0:
            return "XIII, supporting inequality"
        j = target-C(k)
        loss = min(slope_cap, 2*s+2*upper(rad))
        if j <= 2 and k >= 32:
            x = k + (F(2, 3) if j == 1 else F(5, 6))
            rr = x*x-a*(x+1)+F(9, 4)-2*target
            loss = min(loss, 2*s+2*upper(max(F(0), rr)))
        arg = loss+(t_hi-loss)*ratio if loss < t_hi else t_hi
        if arg < t_lo and ordinary(arg*arg) < target:
            return "XIII, lower bound on growth in the shift"
        if (target > cap or k >= 32) and rounding_bound(k, target, t_hi, c, lower, upper):
            return "XVII, comparison by unshifted rounding loss"
        return ""

    reason = excluded(value+1)
    if reason:
        return value, reason
    original_upper = ordinary(t2)
    if original_upper < value:
        raise ArithmeticError("Contradiction with the ordinary-floor theorem")
    if original_upper == value:
        return value, "unshifted upper bound attained"
    hi = min(hi, original_upper)
    # 'lo' is a trial target. No feasibility inference is made from
    # the failure of a sufficient exclusion test.
    lo = value+1
    while hi > lo:
        mid = (lo+hi+1)//2
        if excluded(mid):
            hi = mid-1
        else:
            lo = mid
    return hi, ""


def upper_bounds(k, t2, c, value):
    """Here value must be the maximum of all feasible generated candidates."""
    if k <= 11:
        return value, "small-row theorem"
    if c >= F(1, 8):
        return value, "shift at least 1/8"
    if k >= 10**100:
        return value, "II and VIII, joint formula"
    if within_sharp_line(k, t2, c):
        return value, "XIV, sharp moving range for two values"
    return value, "VIII §8, all-parameter theorem"


def complete(k, t2, c, value):
    """Compatibility wrapper returning the exactness reason alone."""
    return upper_bounds(k, t2, c, value)[1]


def evaluate(t2, c):
    """Return best score, witness, branch, reason for exactness, upper bound."""
    c, t2 = budget_shift(c), rational(t2)
    if t2 < 0:
        raise ValueError("Negative squared budget")
    if not c:
        w = max(ordinary_candidates(t2), key=lambda item: score(item, c))
        v = score(w, c)
        return v, w, "ordinary", "unshifted case, 52 families and the exception at 213", v
    k = floor_sqrt(t2)
    best, witness, branch = -1, (), ""
    for name, w in candidates(k, t2, c):
        if fits(w, t2):
            v = score(w, c)
            if v > best:
                best, witness, branch = v, w, name
    upper, reason = upper_bounds(k, t2, c, best)
    return best, witness, branch, reason, upper


def row(k, u, c):
    u = rational(u)
    if not isinstance(k, int) or k < 0 or not 0 <= u < 1:
        raise ValueError("Require an integer k >= 0 and 0 <= u < 1.")
    return evaluate((k+u)**2, c)


def original(t, c):
    t, c = rational(t), budget_shift(c)
    if t < 0:
        raise ValueError("Negative budget")
    return evaluate(t*t/(1-c), c)


def show(t2, c):
    k = floor_sqrt(t2)
    val, witness, name, reason, upper = evaluate(t2, c)
    print("Normalized row", k, "  c =", c)
    if reason:
        print("Maximum", val, "  gain", val-C(k), "  proof", reason)
    else:
        print("Attained lower bound", val, "  proved upper bound", upper, "  optimality undecided")
    print("Construction", name)
    print("Normalized entries (multiplicity, square)", [(n, str(x)) for n, x in witness])


def nonunits(d, allowance, length):
    """Yield (S, B, F, labels) for every eligible sorted non-unit list."""
    labels = []

    def visit(first, S, B, F):
        yield S, B, F, tuple(labels)
        if len(labels) < length:
            for b in range(first, min(d, allowance - S + 2)):
                increase = sum(b * a // d for a in labels)
                labels.append(b)
                yield from visit(b, S + b - 1, B + b, F + increase)
                labels.pop()

    yield from visit(2, 0, 0, 0)


def verify_levels():
    """Recompute all improvements without using the table to prune."""
    visits = 0
    improvements = {}
    for d in (2, 3, 5, 6, 7):
        for s in range(d-1):
            for q in range(2*d-1):
                cap = s+(d-1)*q
                length = cap if q <= s else 2*d-1
                for S, B, L, labels in nonunits(d, cap, length):
                    visits += 1
                    n = max(s+1, B-d*q)
                    if q > s and n+d*q-S >= 2*d:
                        continue
                    gain = L-n*q-d*C(q)-base(d, s, n)
                    assert gain <= int(q > 0), (d, s, q, n, labels)
                    if gain == 1:
                        key = d, s, n
                        improvements[key] = min(improvements.get(key, q), q)
    expected = {}
    for d in (2, 3, 5, 6, 7):
        for s in range(d-1):
            for n in range(s+1, 20):
                for cap in range(3):
                    q, labels = correction(d, s, n, n+cap*d)
                    if q:
                        expected.setdefault((d, s, n), q)
                    assert q <= cap and sum(labels) <= n+q*d
                    assert all(1 < b < d for b in labels)
                    assert sum(b-1 for b in labels) <= s+(d-1)*q
                    I = int(improvements.get((d, s, n), 3) <= cap)
                    L = sum(b*a//d for a, b in combinations(labels, 2))
                    assert L-n*q-d*C(q) == base(d, s, n)+I <= 3
    assert visits == 448139 and improvements == expected and len(expected) == 42
    print("Next-index rounding check passed. Visited", visits, "cases, improved", len(expected), "cases")


def verify_catalogue():
    """Bridge to the local 10^12 catalogue. Check all ordinary profiles."""
    words = {2: ("",), 3: ("",), 5: ("", "23"),
             6: ("", *("23 223 233 234 2233 2234 22233 2334 22333 22334 "
                        "222333 23334 223334 2223334 2233334 22233334").split()),
             7: ("", *("24 224 333 244 335 2244 22244 2444 33333 22444 "
                        "33335 24444 224444 2224444 3333335 2244444").split())}
    assert sum(map(len, words.values())) == 38
    count = 0
    for d, menu in words.items():
        for j in range(d):
            p = 100*d+j

            def bonus(word):
                labels = tuple(map(int, word))
                ones = (p-sum(labels)) % d
                assert not ones or ones <= d-1
                n = (p-sum(labels)-ones)//d
                assert n > 0
                internal = sum(i*h//d for i, h in combinations(labels, 2))
                return d*C(n)+n*(p-d*n)+internal-(d*C(100)+100*j)

            ordinary_word = BASES[d][j] if d in BASES else str(j) if j else ""
            assert max(map(bonus, menu)) <= bonus(ordinary_word)
            count += len(menu)
    a = [F(0)] + [F(i) for i in range(1, 8)]
    assert sum(1 for d in (2, 3, 5, 6) for j in range(d)
               for _ in special(d, j, a)) + 4 == 28
    print("The large-row formulas agree for 28 fixed tails, 38 templates and", count, "residue classes")


def verify_rows():
    """All pure two-value improvements in Part XVII C, by integer squares."""
    for k, c, expected in [
            (224, F(143, 22600), ()),
            (233, F(16, 5875), (2, 12, 20, 26, 30, 32)),
            (306, F(27, 7700), (18, 33, 45, 54, 60, 63))]:
        steps = []
        for d in (2, 3):
            a = (d-c)/(1-c)
            for n in range(1, k+1):
                # For a positive gain start at the first relevant l.
                l = max(0, (C(k)-d*C(n))//n+1)
                while (n*a+l)**2 < (k+1)**2*a:
                    steps.append(((n*a+l)**2/a, d*C(n)+n*l-C(k), d, n, l))
                    l += 1
        best = 0
        data = []
        for price, gain, d, n, l in sorted(steps):
            if gain > best:
                i = len(data)
                assert (d, n, l) == ((2, 159+i, 12-2*i) if k == 233
                                     else (3, 171+i, 18-3*i))
                data.append(gain)
                best = gain
        assert tuple(data) == expected
    assert ordinary(F("306.769")**2) == 46728
    assert ordinary(F("233.82685")**2) == 27060
    assert ordinary(135**2*F(3)) == 27135
    unit = F(1, 10**12)
    def lower(x):
        return unit*floor_sqrt(x/(unit*unit))
    def upper(x):
        return lower(x)+unit
    assert rounding_bound(233, 27061, F(234), F(16, 5875), lower, upper)
    # Part XVIII B. Exactly one more point than the two pure branches.
    c = F(1, 500)
    a = [F(0)]+[(i-c)/(1-c) for i in range(1, 4)]
    pair = paired(4, 1, a[2]**2/a[3])
    witness = pack((227, a[3]), *pair)
    assert score(witness, c) == 79006 and fits(witness, F("398.93")**2)
    assert score(pack((230, a[3])), c) == 79005
    assert 230**2*a[3] <= F("398.93")**2
    for d in (2, 3):
        for n in range(1, 399):
            l = max(0, (79005-d*C(n))//n+1)
            assert (n*a[d]+l)**2 > F("398.93")**2*a[d]
    print("Verified three staircases and the counterexample in row 398")


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the proof checks.")
    verify_levels()
    verify_rows()
    verify_catalogue()
    assert len(list(ordinary_families())) == 52
    assert ordinary(F(224**2, 105)) == 213
    assert ordinary(F(224**2, 105)-F(1, 10**8)) < 213
    assert first("2/1683")[0][0] == 62
    assert [k for k, _, _ in first("1/5")] == [3, 6]
    assert first("1/2")[0][0] == 2
    assert two_value.onset("1/65") == 203
    for c, k, checks in [
            ("16/5875", 233, [(".9977", 32)]),
            ("27/7700", 306, [(".8178", 0)]),
            ("143/22600", 224, [(".9784", 2)]),
            ("1/65", 202, [("0.99", 2), ("0.999", 3)]),
            ("1/65", 203, [("0.97", 1), ("0.98", 2)]),
            (".081", 30, [("0.89", 0), ("0.9", 1), ("0.92", 2), ("0.98", 5)]),
            ("1/65", 8, [("0.99", 3)]),
            ("1/65", 7, [("0.99", 4)]),
            ("1/5", 3, [("2/3", 1)]),
            ("1/2", 4, [(".9", 1)]),
            ("1/20", 40, [(".99", 4)]),
            ("1/66", 132, [(".80", 3), (".99", 3)]),
            ("1/150", 300, [(".99", 45)]),
            ("1/40", 100, [(".99", 8)]),
            ("1/400", 1000, [(".90", 1)]),
            (F(1, 413**3), 413, [(".383", 7)])]:
        for u, gain in checks:
            v, w, branch, reason, high = row(k, u, c)
            assert reason and v == C(k)+gain == high, (k, u, c, v-C(k))
            assert fits(w, (k+F(u))**2) and score(w, F(c)) == v
    for c in (F(1, 65), F(1, 5), F(4, 5), F(1, 10**42)):
        for k, mass, w in first(c):
            assert fits(w, mass) and score(w, c) == C(k)+1
            assert evaluate(mass, c)[0] == C(k)+1
            assert evaluate(mass-F(1, 10**50), c)[0] == C(k)
    assert evaluate(F(224**2, 105), 0)[0] == 213
    assert certified_lattice(100, F(1, 500), 4966)
    for k, target in [(21, 213), (28, 381)]:
        for c in (F(1, 1000), F(1, 10**73)):
            if k == 28:
                a, b = (2-c)/(1-c), (5-c)/(1-c)
                w = pack((15, a), (3, b), (1, a*a/b))
            else:
                w = next(w for label, w in candidates(k, F((k+1)**2), c)
                         if label == "continuation 213")
            rts, scale = roots(w), 10**92
            if len(rts) == 1:
                hi = rts[0]
                lo = hi - F(1, scale)
            else:
                x, y = rts
                lo = x+y+F(2*floor_sqrt(scale*scale*x*y), scale)
                hi = lo + F(2, scale)
            assert score(w, c) == target and not fits(w, lo) and fits(w, hi)
            for d2, feasible in ((lo, False), (hi, True)):
                v, _, _, reason, high = evaluate(d2, c)
                assert (v == target) == feasible and high <= target-1+feasible
                if feasible:
                    assert reason
    k = 10**12
    assert row(k, ".9", F(1, k))[0] == C(k)+432790347782
    v, _, _, reason, high = row(12, ".83", ".09")
    assert reason and v == high == C(12)
    assert row(398, ".93", "1/500")[4] == 79006
    # Inverse-table replacements at 93, 213 and 1894-1895.
    # Check the entire jump, including an overshoot of the requested score.
    for c, t2, left, right, u, v in [
            (F(1, 16), F(104329, 465), 92, 96, 8, 5),
            (F(1, 50), F(2343961, 4851), 212, 216, 12, 7),
            (F(3, 500), F(1966656409, 495509), 1893, 1900, 38, 13)]:
        w = paired(u, v, (2-c)/(1-c))
        assert fits(w, t2) and score(w, c) == right
        for x, y in [(t2-F(1, 10**50), left), (t2, right)]:
            val, offer, _, proof, bound = evaluate(x, c)
            assert proof and val == bound == y and fits(offer, x)
        assert not fits(w, t2-F(1, 10**50))
    k = 10**102+19
    c = F(1, k)
    for u in (F(0), F(1, 3), F(99, 100)):
        v, w, _, reason, high = row(k, u, c)
        assert fits(w, (k+u)**2) and score(w, c) == v == high
        assert reason and C(k) <= v <= ordinary((k+u)**2)
    for m in range(2, 40):
        for c in (F(1, 5), F(1, 71), F(1, 2*m*m)):
            assert row(m, 0, c)[0] == C(m)
            assert original(m, c)[0] >= C(m)
    print("Verified first gains, final rows, unshifted bounds and large inputs")


def main():
    if not sys.stdout.isatty() and hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parser = ArgumentParser(description="Compute the maximum of a sum of shifted floor products for rational inputs")
    subs = parser.add_subparsers(dest="mode", required=True)
    p = subs.add_parser("row", help="normalized sum k+u")
    p.add_argument("k", type=int)
    p.add_argument("u", type=F)
    p.add_argument("c", type=budget_shift)
    p = subs.add_parser("original", help="original sum t")
    p.add_argument("t", type=F)
    p.add_argument("c", type=budget_shift)
    for mode in ("first", "onset"):
        p = subs.add_parser(mode, help="first gain over all rows" if mode == "first" else "First stable row")
        p.add_argument("c", type=shift)
    subs.add_parser("verify", help="run integer checks and regression cases")
    args = parser.parse_args()
    if args.mode == "verify":
        verify()
    elif args.mode == "row":
        if args.k < 0 or not 0 <= args.u < 1:
            parser.error("Use k ≥ 0 and 0 ≤ u < 1.")
        show((args.k+args.u)**2, args.c)
    elif args.mode == "original":
        if args.t < 0:
            parser.error("Use t ≥ 0.")
        show(args.t**2/(1-args.c), args.c)
    elif args.mode == "first":
        for k, mass, w in first(args.c):
            print(f"Row {k}, least u = sqrt({mass}) - {k}")
            print("(multiplicity, normalized square)", [(n, str(x)) for n, x in w])
    else:
        from graph_last import graph_onset
        k0 = two_value.onset(args.c)
        hit = two_value.first_win(args.c)
        print("First stable row", k0, "  last exceptional row", k0-1)
        print("First stable row for all maximizing graphs", graph_onset(args.c))
        if hit is None:
            print("First strict improvement at u = 2*sqrt(6) - 4, gain 1")
        else:
            k, n, l = hit
            a = (2-args.c)/(1-args.c)
            print(f"First strict improvement at u = sqrt({(n*a+l)**2/a}) - {k}")
            print("Multiplicities of r and 1/r", (n, l), "  gain", two_value.score(k, n, l))


if __name__ == "__main__":
    main()
