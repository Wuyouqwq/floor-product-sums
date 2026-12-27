"""F criterion for two unit roots modulo 3. Python 3.9+, no third-party packages."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
E = ((1, -1, -1), (1, -1, 1), (1, 1, 1), (1, 1, -1))
T = (((2, 1, 2), (1, 2, -2), (-2, 2, 1)),
     ((-2, 2, 1), (-1, -2, 2), (2, 1, 2)),
     ((2, 1, 2), (-2, 2, 1), (1, 2, -2)))


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1] + x[2]*y[2]


def scale(x, k):
    return (x[0]*k, x[1]*k, x[2]*k)


def act(A, x):
    return tuple(dot(r, x) for r in A)


def transpose(A):
    return tuple(zip(*A))


def mul(A, B):
    C = transpose(B)
    return tuple(act(C, r) for r in A)


def line(v, p):
    a = next(x for x in v if x % p)
    h = pow(a, -1, p)
    return tuple(x*h % p for x in v)


def rowline(A, p):
    return line(next(r for r in A if any(v % p for v in r)), p)


def normalized(H):
    return all(line(act(H, e), 3) == line(e, 3) for e in E[:2])


def rotations(p):
    # Use one integral rotation numerator for each isotropic row line.
    r = isqrt(p)
    found = {}
    for a, b, c, d in product(range(-r, r+1), repeat=4):
        if a*a+b*b+c*c+d*d != p:
            continue
        M = ((p-2*c*c-2*d*d, 2*(b*c-a*d), 2*(b*d+a*c)),
             (2*(b*c+a*d), p-2*b*b-2*d*d, 2*(c*d-a*b)),
             (2*(b*d-a*c), 2*(c*d+a*b), p-2*b*b-2*c*c))
        found[rowline(M, p)] = M
    assert len(found) == p+1
    signs = [tuple(scale(x, s) for x, s in zip(axes, sign))
             for sign in product((1, -1), repeat=3) for axes in permutations(I)]
    result = []
    for e, M in found.items():
        H = next(A for G in signs if normalized(A := mul(G, M)))
        assert rowline(H, p) == e and dot(e, e) % p == 0
        assert mul(H, transpose(H)) == tuple(scale(r, p*p) for r in I)
        result.append(H)
    return tuple(found), result


@lru_cache(None)
def cross_step(H, i):
    # Exchange a p-step with a 3-step after normalizing the incident lines.
    valid = []
    for j in range(3):
        B = mul(mul(T[j], H), transpose(T[i]))
        if any(x % 9 for r in B for x in r):
            continue
        A = tuple(tuple(x//9 for x in r) for r in B)
        if normalized(A):
            valid.append((j, A))
    assert len(valid) == 1
    return valid[0]


def clip(P, d):
    # Intersect a polygon of rays with d.x >= 0.
    prev = P[-1]
    a = dot(prev, d)
    result = []
    for x in P:
        b = dot(x, d)
        if a*b < 0:
            u, v = abs(a), abs(b)
            i = u*x[0]+v*prev[0]
            j = u*x[1]+v*prev[1]
            k = u*x[2]+v*prev[2]
            g = gcd(i, j, k)
            result.append((i//g, j//g, k//g))
        if b >= 0:
            result.append(x)
        prev, a = x, b
    return result


def same_sign(polys, X, Y):
    result = []
    for P in polys:
        for A, B in ((X, Y), (scale(X, -1), scale(Y, -1))):
            Q = clip(P, A)
            if len(Q) >= 3:
                Q = clip(Q, B)
                if len(Q) >= 3:
                    result.append(Q)
    return result


def count_axes(edges):
    axes = set()
    while edges:
        start = state = next(iter(edges))
        A = I
        while True:
            state, i = edges.pop(state)
            A = mul(T[i], A)
            if state == start:
                break
        assert sum(A[i][i] for i in range(3)) % 3
        v = tuple(A[i-2][i-1]-A[i-1][i-2] for i in range(3))
        axes.add(dot(v, v)//gcd(*v)**2)
    return sorted(axes)


def solve(p):
    cross_step.cache_clear()
    lines, H = rotations(p)
    index = {e: j for j, e in enumerate(lines)}
    reverse = [index[rowline(transpose(A), p)] for A in H]
    image = [[index[line(act(A, e), p)] for e in lines] for A in T]
    pairs = list(combinations(range(p+1), 2))
    follow = {(a, i): tuple(sorted((image[i][a[0]], image[i][a[1]])))
              for a in pairs for i in range(3)}

    def suffix(t):
        a, w = t
        return follow[a, w[0]], w[1:]

    def cross(e, w):
        A = H[e]
        out = []
        for i in w:
            j, A = cross_step(A, i)
            out.append(j)
        return reverse[e], tuple(out)

    def restrict(P, a):
        # H maps the ordered 3-lines to themselves, so its first two
        # output coordinates are again the equally oriented unit roots.
        for e in a:
            P = same_sign(P, H[e][0], H[e][1])
        return P

    old = {}
    for a in pairs:
        P = restrict([I, (I[0], I[1], (0, 0, -1))], a)
        if P:
            old[a, ()] = a, P
    peak = 0
    for n in range(1, 18):
        new = {}
        for (a, w), (b, P) in old.items():
            for i in range(3):
                t = a, w+(i,)
                if suffix(t) not in old:
                    continue
                c = follow[b, i]
                Q = [[act(T[i], v) for v in poly] for poly in P]
                Q = restrict(same_sign(Q, I[0], I[1]), c)
                if Q:
                    new[t] = c, Q
        peak = max(peak, len(new))
        assert peak < 60000
        needs = {t: (cross(t[0][0], t[1]), cross(t[0][1], t[1])) for t in new}
        while True:
            starts = {(a, w[:-1]) for a, w in new}
            ends = {suffix(t) for t in new}
            support = {(e, w) for a, w in new for e in a}
            remove = [t for t in new if (t[0], t[1][:-1]) not in ends
                      or suffix(t) not in starts
                      or needs[t][0] not in support or needs[t][1] not in support]
            if not remove:
                break
            for t in remove:
                del new[t]
        old = new
        if len(starts) == len(old):
            assert starts == ends
            edges = {(a, w[:-1]): (suffix((a, w)), w[0]) for a, w in old}
            assert len(edges) == len(old)
            axes = count_axes(edges)
            print(p, n, peak, len(old), len(axes), max(axes, default=0), flush=True)
            return axes
    raise AssertionError("Unclosed graph")


def good(N):
    for x in range(1, isqrt(N)+1, 3):
        for y in range(2, isqrt(N-x*x)+1, 3):
            z = isqrt(N-x*x-y*y)
            if z % 3 == 0 and x*x+y*y+z*z == N:
                return True
    return False


def split(N, p):
    return pow(-N, (p-1)//2, p) == 1


def exceptions(p):
    return [N for N in solve(p) if N % 3 == 2 and N % 8 in (1, 2, 3, 5, 6)
            and split(N, p) and not good(N)]

P = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 61)
BAD = (2, 11, 17, 38, 59, 98, 227, 323, 353, 443, 473, 542, 947, 1043, 5273)


def direct(d, j, h):
    # Return positive numerators, checking the defining equation.
    B = (isqrt(8*d*h + 3*d*d)+d)//2
    for x in range(1, B+1):
        for y in range(x, B+1):
            z0 = y + (j-x-2*y) % d
            for z in range(z0, B+1, d):
                n, r = divmod(x+y+z, d)
                assert r == j
                if d*n*(n-1)//2+n*j-x*y//d-x*z//d-y*z//d == h:
                    return x, y, z
    raise AssertionError((d, j, h))


def consequences():
    for d, j, B, c in ((6, 0, 12, 17), (6, 0, 12, 23),
                        (6, 3, 12, 14), (3, 0, 24, 11)):
        for N in BAD:
            h, rem = divmod(N-c, B)
            if h >= 0 and not rem:
                print("direct", d, j, h, direct(d, j, h))
    period = lcm(*(next(j for j in range(1, p) if pow(4, j, p) == 1) for p in P))
    assert period == 13860
    for N in BAD:
        for a in range(period):
            assert any(split(pow(4, a+1, p)*N + 18, p) for p in P)
    print("period", period)
    D = E0 = E3 = Fraction(1)
    for p in P:
        D *= Fraction(p+1, 2*p)
        E0 *= Fraction(sum(not split(t, p) and not split(t+6, p)
                           for t in range(p)), p)
        E3 *= Fraction(sum(not split(t, p) and not split(4*t+18, p)
                           for t in range(p)), p)
    for x in (D, E0, E3, D/6+E0/3, D/9+5*E3/9, 2*D/3):
        print(x, "%.9f%%" % (100*(1-float(x))))


if __name__ == "__main__":
    assert tuple(sorted({N for p in P for N in exceptions(p)})) == BAD
    consequences()
