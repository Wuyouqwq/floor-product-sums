"""All longest partitions for a target sum of floored pair products.

See longest-ties.md. Each query takes a bounded number of integer operations
and returns frequencies without expanding the partitions or scanning lengths.
"""

from itertools import combinations
from math import isqrt


def _profiles(d, words):
    """Group the winning words of Section 5 by their price remainder H."""
    groups = [[] for _ in range(d - 1)]
    for word in ["", *words.split()]:
        digits = tuple(map(int, word))
        q = sum(digits)
        m, H = divmod(q - len(digits), d - 1)
        u = q - d*m
        T = sum(i*j//d for i, j in combinations(digits, 2)) - d*m*(m-1)//2
        middle = tuple(digits.count(i) for i in range(2, d))
        groups[H].append((m, u, T, middle))
    return tuple(tuple(g) for g in groups if g)


# Generated from the 'used' sets in longest-ties.md, Section 5. The empty
# word is included by _profiles. Keeping only score-maximizers loses ties.
_ROWS = {
    2: _profiles(2, ""),
    3: _profiles(3, "22 2222"),
    5: _profiles(5, "23 223"),
    6: _profiles(6, """
        23 223 233 234 2223 2233 2234 2333 2334 22233 22234 22333 22334 23333 23334
        23344 222233 222333 222334 223333 223334 223344 233334 233344 2222333 2223334
        2223344 2233334 2233344 2333334 2333344 22223334 22233333 22233334 22233344
        22333334 23333444 222233333 222233334 222333333 223333344 223333444 233333444
        2222233333 2223333344 2223333444 2233333344 22223333344
    """),
    7: _profiles(7, """
        24 33 224 244 333 335 355 2224 2244 2444 3333 3335 22244 22444 24444 33333 33335
        33355 222244 222444 224444 244444 333333 333335 333355 2224444 2244444 3333335
        3333355 22224444 22244444 24444444 33333333 33333335 33333555 224444444
        333333333 333333355 333333555 2224444444 3333333355
    """),
}


def _four(p, M):
    """Section 6. At price q the maximum occurs at 0 or floor(q/3) fours."""
    q = (3 + isqrt(8*M - 7))//2  # least q with binom(q, 2) >= M
    if q > p//2:
        return ()
    # At q=3a+s the other endpoint scores a(p-2-2a)+binom(s, 2).
    # Remainder 1 cannot improve on 0. Try the first root for 0 and 2.
    for s, need in ((0, M), (2, M-1)):
        disc = (p-2)**2 - 8*need
        if disc >= 0:
            a = (p + 1 - isqrt(disc))//4
            if a*(p-2-2*a) >= need:
                q = min(q, 3*a+s)
    t = q//3
    hits = []
    for a in {0, 1, t-1, t}:
        if 0 <= a <= t:
            twos = q-3*a
            score = a*(p-2-2*a) + twos*(twos-1)//2
            if score >= M:
                hits.append((score, (p-2*q+2*a, twos, 0, a)))
    return tuple(v for _, v in sorted(hits))


def longest(d: int, p: int, M: int) -> tuple[tuple[int, ...], ...]:
    """Return all longest partitions of p scoring at least M, or ().

    Each tuple counts labels 1 through d. A pair of labels i,j scores
    floor(i*j/d). Order by increasing score and then lexicographically.
    Accept 1 <= d <= 7 and nonnegative p,M. Use only integer arithmetic.
    """
    if any(type(x) is not int for x in (d, p, M)) or not 1 <= d <= 7 or min(p, M) < 0:
        raise ValueError("Use integers 1 ≤ d ≤ 7, p ≥ 0 and M ≥ 0.")
    if M == 0:
        return ((p,) + (0,)*(d-1),)
    if d == 1:
        return ((p,),) if p*(p-1)//2 >= M else ()
    if d == 4:
        return _four(p, M)

    # Invert D(R,U) = [p(p-d)-U(U-d)]/(2d), with p=dR+U.
    # Use the least R reaching M by itself, or the last R if none does.
    R, U = divmod(p, d)
    gap = M - R*(p+U-d)//2
    if gap <= 0:
        z = (d + isqrt((2*U-d)**2 - 8*d*gap))//2
        U = z - (z-U) % d
        R = (p-U)//d
        gap = M - R*(p+U-d)//2

    # D(R-1,U+d) = D(R,U)-U. Earlier cells miss by more than
    # their maximum bonus (3, or 0 in row 2). Prices increase with R,H.
    for r, u, need in ((R-1, U+d, gap+U), (R, U, gap)):
        if r < 0 or need > 3:
            continue
        for group in _ROWS[d]:
            hits = []
            for m, low, T, middle in group:
                if m <= r and low <= u:
                    bonus = T-m*u
                    if bonus >= need:
                        hits.append((bonus, (u-low, *middle, r-m)))
            if hits:
                return tuple(v for _, v in sorted(hits))
    return ()
