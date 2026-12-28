"""Find the minimum sum at score at least M for a positive shift c. Uses only the standard library."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt

from sharp.longest import longest
from stability.query_catalogue import (
    INTEGER_ROWS, continuation_213, cost_squares, finite_window, fixed_tails,
    group, line_price, main_index, pair_score, radical, rational, reciprocal_region,
    score, sharp_stable, stable_candidates, triangular,
)


def compare(a, b):
    """Sign of sqrt(a0)+sqrt(a1)-sqrt(b0)-sqrt(b1), exactly."""
    x, y = a
    u, v = b
    delta = x + y - u - v
    if delta < 0:
        return -compare(b, a)
    # Compare delta+2 sqrt(xy) to 2 sqrt(uv), both nonnegative.
    gap = 4 * (u*v - x*y) - delta**2
    if gap < 0:
        return 1
    diff = 16 * delta**2 * x*y - gap**2
    return (diff > 0) - (diff < 0)


def price(v, c=F(0)):
    return tuple((1-c)*t for t in cost_squares(v))


def pad_to_target(c, a, M, d, tail):
    """Least principal multiplicity required with this fixed tail."""
    need = M - score(c, tail)
    n = 0
    if need > 0:
        h = sum(m * pair_score(c, a[d]*x) for x, m in tail)
        b = 2*h-d
        n = (isqrt(b*b+8*d*need) - b)//(2*d)
        if d*triangular(n)+h*n < need:
            n += 1
    return group((a[d], n), *tail)


# Rows indexed by r, columns by min(p//d, 2). Blank means infeasible.
SHORT = {
    6: [("", "23", "22233"), ("", "223", "22333"),
        ("", "233", "22334"), ("", "234", "23334"),
        ("", "2233", "2233"), ("23", "2234", "223334")],
    7: [("", "24", "22244"), ("", "224", "33333"),
        ("", "333", "22444"), ("", "244", "33335"),
        ("", "335", "24444"), ("", "2244", "2244"),
        ("24", "24", "224444")],
}


def inverse_word(d, p, M):
    """Return (digits, count of 1/Q) or None for an infeasible index."""
    R, r = divmod(p, d)
    H = d*R*(R-1)//2 + R*r
    if M > H:
        g = M-H
        if d == 5 and g == 1 and r == 0 and R:
            return "23", 0
        if d not in (6, 7):
            return None
        if g == 2 and r == 0 and R >= 2:
            return ("2334" if d == 6 else "2444"), 0
        if g != 1:
            return None
        word = SHORT[d][r][min(R, 2)]
        return (word, int(r == 0 and R == 1)) if word else None

    z = (d + isqrt((2*p-d)**2 - 8*d*M))//2
    N = z - (z-p) % d
    R = (p-N)//d
    g = M - d*R*(R-1)//2 - (R-1)*N
    if d == 5 and g == 1:
        return "23", N
    if d in (6, 7):
        if R >= 3:
            if N == g == 1:
                return ("2223334" if d == 6 else "2224444"), 0
            if N == g == 2:
                return ("2233334" if d == 6 else "3333335"), 0
            if N == 10-d and g == 3:
                return ("22233334" if d == 6 else "2244444"), 0
        if d == 6 and R >= 2 and N == g == 3:
            return "222333", 0
        if g == 1:
            return ("23" if d == 6 else "24"), N+1
        if g == 2:
            return ("223" if d == 6 else "224"), N-1
        if g == 3 and N > 3:
            return ("233" if d == 6 else "333"), N-2
    return "", N


def word_vector(a, M, d, p):
    """The least-cost integer choice at this index, as in cert/inverse-menu.md."""
    choice = inverse_word(d, p, M)
    if choice is None:
        return None
    word, ell = choice
    letters = tuple(map(int, word))
    n = (p-sum(letters)-ell)//d
    return group((a[d], n), (1/a[d], ell), *((a[i]**2/a[d], 1) for i in letters))


def candidates(c, M, k):
    a = {i: (i-c)/(1-c) for i in range(1, 8)}
    yield 1, group((F(1), k+1))
    for _, vector in stable_candidates(a, k, F(k+1)):
        yield 1, vector
    if c >= F(1, 5) or k < 9:
        for _, vector in finite_window(a, k, F(k+1)):
            yield 0, vector
        return
    if sharp_stable(c, k):
        return
    if reciprocal_region(c, k):
        yield 2, word_vector(a, M, 2, main_index(M, 2))
        return
    if k == 21:
        yield 0, continuation_213(a)
    for d, tail in fixed_tails(a):
        yield d, pad_to_target(c, a, M, d, tail)
    for d in INTEGER_ROWS:
        p = main_index(M, d)
        for m in (p-1, p):
            v = word_vector(a, M, d, m)
            if v is not None:
                yield d, v


def solve(M, c):
    """Return k, proof status, cheapest feasible vector per label, winning labels."""
    c = rational(c)
    if not isinstance(M, int) or isinstance(M, bool) or M < 1 or not 0 < c < 1:
        raise ValueError("Use a positive integer M and 0 < c < 1.")
    k = (1 + isqrt(1+8*(M-1)))//2
    if (sharp_stable(c, k) or reciprocal_region(c, k)
            or k <= 4 or (1+c)**2 >= 8*(1-c)**2 or M == triangular(k+1)):
        status = "hand"
    else:
        status = "finite_check"  # Completeness for every shift, see all-targets.md.
    rows = {}
    for d, v in candidates(c, M, k):
        if score(c, v) < M:
            continue
        cmp = -1 if d not in rows else compare(price(v), price(rows[d]))
        if cmp < 0 or (cmp == 0 and score(c,v) == M):
            rows[d] = v
    winners = [d for d, v in rows.items()
               if all(compare(price(v), price(w)) <= 0 for w in rows.values())]
    if (k >= 12 and c < F(1, 8)
            and compare(price(rows[winners[0]]), line_price(c, k)) <= 0):
        status = "hand"
    return k, status, rows, sorted(winners)


def tie_lists(M, c, solved=None):
    """Return (proved complete, distinct least-cost lists), in normalized units.

    Each list is a tuple of (coordinate squared, multiplicity).  The default
    row query preserves one representative, so recover the other longest
    words *before* deduplicating. See ties.md and closure.md.
    """
    c = rational(c)
    k, _, rows, winners = solve(M, c) if solved is None else solved
    optimum = price(rows[winners[0]])
    a = {i: (i-c)/(1-c) for i in range(1, 8)}

    def alternatives():
        for _, v in candidates(c, M, k):
            yield v
        # Integer endpoints not needed by the value-only formula.
        if M in (4, 11):
            yield group((F(4), 1 if M == 4 else 2), (F(1, 4), 4))
        if c == F(1, 5) and k in (10, 13):
            yield group((a[2], 6 if k == 10 else 8), (1/a[2], 3))
        if k >= 9 and c < F(1, 5) and not sharp_stable(c, k):
            for d in INTEGER_ROWS:
                p = main_index(M, d)
                for index in (p-1, p):
                    for counts in longest(d, index, M):
                        yield group(*((a[i]**2/a[d], n)
                                      for i, n in enumerate(counts, 1) if n))

    lists = {v for v in alternatives()
             if compare(price(v), optimum) == 0 and score(c, v) >= M}
    return True, tuple(sorted(lists, key=lambda v: (score(c, v), v)))


def forward(t, c):
    """Exact maximum at an original sum t and one minimum-mass witness.

    Return the score and a vector in the normalized format used by solve.
    At score zero the vector is empty. See queries.md for using slack.
    """
    t, c = rational(t), rational(c)
    if t < 0 or not 0 < c < 1:
        raise ValueError("Use t ≥ 0 and 0 < c < 1.")
    z = t*t/(1-c)
    k = isqrt(z.numerator//z.denominator)
    if k < 2:
        return 0, ()
    lo, hi = triangular(k), triangular(k+1)
    if sharp_stable(c, k):
        hi = min(hi, lo+3)
    witness = group((F(1), k))
    while lo+1 < hi:
        m = (lo+hi)//2
        _, _, rows, winners = solve(m, c)
        v = rows[winners[0]]
        if compare(price(v), (z, F(0))) <= 0:
            lo, witness = score(c, v), v
        else:
            hi = m
    return lo, witness


def approximate(v, c):
    """Decimal display only. Decisions always use compare."""
    with localcontext() as ctx:
        ctx.prec = 16
        return sum((Decimal(q.numerator)/q.denominator).sqrt() for q in price(v, c))


def describe(v, c):
    """Prefer the short label formula over ratios with hundreds of digits."""
    for d in (1, *INTEGER_ROWS):
        labels = []
        for t, m in v:
            q = (1-c)*t*(d-c)
            i = isqrt(q.numerator // q.denominator) + 1
            if i > d or (i-c)**2 != q:
                break
            labels.append((i, m))
        else:
            p = sum(i*m for i, m in labels)
            n = sum(m for _, m in labels)
            if p == d*n:
                return f"{n} copies of √({d}−c)"
            digits = ", ".join(f"{i} (×{m})" for i, m in labels)
            return f"x = (b−c)/√({d}−c) with b = {digits}"
    # Compact notation for the mixed and reciprocal tails.
    u = {i: i-c for i in range(1, 8)}
    names = {u[i]: f"√({i}−c)" for i in u}
    for d in u:
        for i in range(1, d):
            names.setdefault(u[i]**2/u[d], f"({i}−c)/√({d}−c)")
        if d > 2:
            names.setdefault(u[1]**2*u[d]/u[d-1]**2, f"(1−c)√({d}−c)/({d-1}−c)")
    for i,j,h in ((3,5,7), (3,7,5), (5,7,3), (1,2,3), (1,3,2), (2,3,1)):
        names.setdefault(u[i]*u[j]/u[h], f"√(({i}−c)({j}−c)/({h}−c))")
    return ", ".join(f"{names.get(s) or radical(s)} (×{m})" for t,m in v for s in [(1-c)*t])


def bracket(v, k, digits=10):
    """Outward decimal bounds on normalized sum minus k, computed by integer sqrt."""
    z = 10**digits
    parts = [isqrt(t.numerator*z*z//t.denominator) for t in price(v)]
    lo = sum(parts)-k*z
    return lo, lo+2


def seven():
    k = 10**150 + 14333732705
    M = triangular(k) + 2
    print("k = 10^150 + 14333732705, M = C(k) + 2")
    print("    ck   d   normalized sum minus k    lower bound on gap to runner-up")
    for i, j in enumerate((2, 8, 12, 15, 20, 30, 34)):
        c = F(j, 100*k)
        _, state, rows, winners = solve(M, c)
        d = 7-i
        if state != "finite_check" or winners != [d]:
            raise ArithmeticError("Unexpected winning row")
        lo, hi = bracket(rows[d], k, 12)
        other = min(bracket(v, k, 12)[0] for e, v in rows.items() if e != d)
        if other <= hi or score(c, rows[d]) < M:
            raise ArithmeticError("Comparison or score verification failed")
        print(f"  0.{j:02}   {d}    0.{lo:012}       0.{other-hi:012}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("M", nargs="?", help="positive integer target, or original sum t with --forward")
    parser.add_argument("c", nargs="?", help="shift before rounding, as a fraction or a finite decimal")
    parser.add_argument("--seven", action="store_true", help="show an example with seven winning labels and six switches")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--ties", action="store_true", help="show all minimizing vectors with exact hits and overshoots")
    mode.add_argument("--forward", action="store_true", help="compute the maximum for an original sum t and shift c")
    args = parser.parse_args()
    if args.seven:
        seven()
        return
    if args.M is None or args.c is None:
        parser.error("Provide M and c or use --seven.")
    try:
        c = rational(args.c)
        if args.forward:
            t = rational(args.M)
            best, v = forward(t, c)
            print(f"Original sum t = {args.M}, c = {args.c}, maximum = {best}")
            if v:
                print(f"One minimum-sum vector attaining the maximum    {describe(v, c)}")
                if compare(price(v,c), (t*t, F(0))) < 0:
                    print("To obtain sum t, add the unused amount to any entry.")
            else:
                print("One choice is (t, 0).")
            return
        args.M = int(args.M)
        solved = solve(args.M, c)
        k, status, rows, winners = solved
    except (ValueError, ZeroDivisionError) as e:
        parser.error(str(e))
    print({"hand":"Minimum sum (analytic proof)", "finite_check":"Minimum sum (computer-assisted proof)"}[status])
    print(f"M = {args.M} = C({k}) + {args.M-triangular(k)}, c = {args.c}")
    from curves import tests, minimum, formula
    expression = formula(minimum(tests(args.M), c))
    print(f"S_c(M) = {expression} ≈ {approximate(rows[winners[0]], c)}")
    if args.ties:
        _, vectors = tie_lists(args.M, c, solved)
        exact = sum(score(c, v) == args.M for v in vectors)
        print(f"Minimizers = {len(vectors)}, exact hits = {exact}, overshoots = {len(vectors)-exact}")
        if not exact:
            print("For an exact hit the same sum is the infimum, and it is unattained.")
        elif exact == len(vectors):
            print("Increasing the target by one strictly increases the minimum sum.")
    else:
        vectors = tuple(dict.fromkeys(rows[d] for d in winners))
    for v in vectors:
        print(f"Score {score(c,v)}   {describe(v, c)}")
    if args.ties:
        return
    if all(score(c, rows[d]) > args.M for d in winners):
        _, all_lists = tie_lists(args.M, c, solved)
        exact = sum(score(c, v) == args.M for v in all_lists)
        if exact:
            print(f"At this sum, {exact} more vectors score exactly {args.M}. Use --ties to list them.")
        else:
            print(f"For score exactly {args.M} the infimum is unattained. See tailopt/exact-targets.md.")


if __name__ == "__main__":
    main()
