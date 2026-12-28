"""Largest k certified by the (q,1/q) construction. Bounds on stabilization.

    python -B pair_witness.py 1e-12 1 4000000000000
    python -B pair_witness.py --plateau 1e-12
    python -B pair_witness.py --start 1/65
    python -B pair_witness.py --last 1e-12

Both interval endpoints are inclusive and optional. With no arguments, run
examples. All decisions use integers. Decimal is used only for display.
The basic and plateau searches require 0<c<=1/10. Use --last for
the full final staircase when c<=1/65 and c*J>=3.07. With --start, any
0<c<1 is accepted and a single index is printed only when proved.
See pair_witness.md and ../two-value-cutoff.md.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
from sys import argv


def last(a, b, A, B, M, C, D, N):
    """Last integer x in [a,b] with an integer y in (L(x),U(x)].
    L=(Ax+B)/M, U=(Cx+D)/N, L<=U and A/M>C/N>=0.
    """
    stack = []
    e = 0  # 0 means (L,U], 1 means [L,U). Floors use numerator minus e.
    while a <= b:
        # Subtract an integral slope from both boundaries. Test x=b first.
        q = A//M
        A -= q*M
        C -= q*N
        z = (C*b+D-e)//N
        if (A*b+B-e)//M < z:
            break
        if C < 0:
            # Moving left expands nested intervals. The first integer
            # admitted must be z or z+1, whichever is reached earlier.
            b = max((M*z-B-1+e)//A if A else a-1,
                    (D-N*(z+1)-e)//(-C))
            break
        # Increasing lines. Invert them, swap x and y and reverse the
        # open side. The last possible y gives the largest x. At y<=z
        # the inverse upper bound already gives x<b, since b failed.
        # Both slope fractions follow Euclidean division until they split.
        stack.append((M, B, A, 1-e))
        a, b = (A*a+B-e)//M+1, z
        if C == 0:
            break
        A, B, M, C, D, N = N, -D, C, M, -B, A
        e = 1-e
    if a > b:
        return None
    while stack:
        M, B, A, e = stack.pop()
        b = (M*b-B-e)//A
    return b


def largest(c, lo=1, hi=None):
    """Return (k,n,ell) or None. c is a rational number or a string."""
    c = Fraction(c)
    if not 0 < c <= Fraction(1, 10):
        raise ValueError("The single-candidate bound assumes 0 < c <= 1/10.")
    p, r = c.numerator, c.denominator
    s, m = r-p, 2*r-p  # q^2 = m/s
    # D=2k(k-1)+12. AM-GM gives sqrt(D)+sqrt(1-c)<sqrt(2-c)*(k+1).
    # This excludes k=0. For k>=1 use sqrt(D)>(2k-1)/sqrt(2), so
    # k*c < (sqrt(2-c)+sqrt(2))*(sqrt(2-c)+1/sqrt(2)-sqrt(1-c)) < 4.
    lo = max(1, lo)
    hi = min(hi, 4*r//p) if hi is not None else 4*r//p
    if lo > hi:
        return None

    # Put d=ell-1 and w=2n+d. Then w^2-d^2>=D, and budget is equivalent
    # to w < 2(k+1)/q + (p*d-2*s)/m. At w0=ceil(sqrt(D)), let d0 be
    # the largest allowed d of matching parity. At w=w0+t, t>=1,
    # d-d0 < sqrt(2*w0*t+t^2)+2 <= t*(sqrt(2*w0+1)+2).
    # Since w0<=7/c, this costs more than (w0,d0). Test only (w0,d0).
    wmax = isqrt(2*hi*(hi-1)+11)+1
    assert p*p*(2*wmax+1) < (m-2*p)**2
    dmax = isqrt(2*wmax-1)  # d0^2<=w0^2-D<2*w0-1

    # Rational outer lines for w0. v/M <= 1/sqrt(2), u/M > 2/q.
    # A possible k must admit an integer in (v*(2k-1)/M, (u*k+b)/M].
    M = m*m
    u = isqrt(4*s*m*M)+1
    v = isqrt(M*M//2)
    b = u+m*(p*dmax-2*s)
    assert 2*v > u
    hi = min(hi, (b+v-1)//(2*v-u))
    while (k := last(lo, hi, 2*v, -v, M, u, b, M)) is not None:
        D = 2*k*(k-1)+12
        w = isqrt(D-1)+1
        d = isqrt(w*w-D)
        d -= (w-d) % 2
        n, ell = (w-d)//2, d+1
        if (m*n+s*ell)**2 < m*s*(k+1)**2:
            assert n >= 0 and ell >= 0 and 4*n*(n+ell-1) >= D
            return k, n, ell
        hi = k-1
    return None


def later(row, other):
    """Does row stop being feasible at a larger shift than other?"""
    j, h, f = row
    k, n, ell = other
    # At the larger root Q of n*Q^2-(k+1)*Q+ell=0, test the sign
    # of h*Q^2-(j+1)*Q+f. After scaling this is B + A*sqrt(D).
    D = (k+1)**2-4*n*ell
    A = h*(k+1)-n*(j+1)
    B = A*(k+1)+2*n*(n*f-h*ell)
    if A < 0:
        return B < 0 or B*B < A*A*D
    return B < 0 and B*B > A*A*D


def plateau(c):
    """Return the rows defining the left and right breakpoints.
    The interval is [left root, right root) intersected with (0,1/10].
    """
    c = Fraction(c)
    right = largest(c)
    lo = right[0]+1  # The row (23,16,1) is feasible throughout.
    H = isqrt(c.denominator//c.numerator)
    step = 1
    while True:
        trial = c*H/(H+step)
        left = largest(trial, lo)
        if left is not None:
            break
        step *= 2
    # Every row that could change this plateau above trial occurs here.
    # Ties retain the largest k, the winner just below the left endpoint.
    hi = left[0]-1
    while (row := largest(trial, lo, hi)) is not None:
        if later(row, left):
            left = row
        hi = row[0]-1
    return left, right


def report_plateau(value):
    left, right = plateau(value)
    print(f"largest k = {right[0]} at c = {value}")
    print("c(Q) = (Q^2-2)/(Q^2-1)")
    for label, row in (("left included", left), ("right excluded", right)):
        k, n, ell = row
        if row == right and (19*n+9*ell)**2 < 171*(k+1)**2:
            print("right included  1/10 (domain boundary)")
            continue
        D = (k+1)**2-4*n*ell
        digits = len(str(k))+8
        with localcontext() as ctx:
            ctx.prec = 3*digits
            z = ((k+1+Decimal(D).sqrt())/(2*n))**2
            root = (z-2)/(z-1)
        print(f"{label}  k={k}, n={n}, ell={ell}, "
              f"Q=({k+1}+sqrt({D}))/{2*n}, c(Q) ~ {root:.{digits}g}")


def start_bounds(c):
    """Inclusive bounds for the least stable row. Equal endpoints are exact."""
    c = Fraction(c)
    if not 0 < c < 1:
        raise ValueError("Expected 0 < c < 1.")
    p, r = c.numerator, c.denominator
    if 5*p >= r:
        # The all-shift table for c >= 1/5. Test n*Q + ell/Q < k+1.
        m, s = 2*r-p, r-p
        for k, n, ell in ((11, 7, 2), (8, 5, 2), (6, 4, 1)):
            if (n*m + ell*s)**2 < (k+1)**2*m*s:
                return k+1, k+1
        return 5, 5

    # k0(c) >= k0(1/5) by monotonicity. For small shifts the last
    # two-value witness improves this lower bound, sometimes to equality.
    lower = 12
    if 10*p <= r:
        lower = largest(c)[0]+1
        if 65*p <= r and 100*p*lower >= 307*r:
            return lower, lower
    # ceil((A - B sqrt(2))/D), using the best applicable uniform bound.
    if 65*p <= r:
        A, B, D = 84*r-113*p, 28*r-44*p, 14*p
    else:
        A, B, D = 6*r, 2*r, p
    upper = (A-isqrt(2*B*B)+D-1)//D
    if lower > upper:
        raise ArithmeticError("Inconsistent stabilization bounds.")
    return lower, upper


def report_start(value):
    lo, hi = start_bounds(value)
    print(f"c = {value}")
    print(f"k0 = {lo}" if lo == hi else f"{lo} <= k0 <= {hi} (bounds only)")


def last_staircase(c):
    """Return k, m, largest and smallest ell, number of extra steps, first and last gains."""
    c = Fraction(c)
    if not 0 < c <= Fraction(1, 65):
        raise ValueError("The final staircase test requires 0 < c <= 1/65.")
    k, n, hi = largest(c)
    if 100*k*c < 307:
        raise ValueError("c*J < 3.07. This test does not certify the last staircase.")
    p, r = c.numerator, c.denominator
    h, s, m = 2*r-p, r-p, 2*n+hi
    # Strict cost inequality. If m is even, ell=2 dominates ell=0.
    cap = isqrt(4*h*s*(k+1)**2-1)
    lo = max(1, (h*m-cap+p-1)//p)
    lo += (m-lo) % 2

    def gain(ell):
        return ((m-1)**2-(ell-1)**2)//4-k*(k-1)//2

    if not (lo <= hi and gain(hi) >= 3 > gain(hi+2)
            and h*m-p*lo <= cap and (lo <= 2 or h*m-p*(lo-2) > cap)):
        raise ArithmeticError("Staircase endpoints failed the integer checks.")
    return k, m, hi, lo, (hi-lo)//2+1, gain(hi), gain(lo)


def report_last(value):
    c = Fraction(value)
    k, m, hi, lo, jumps, first, peak = last_staircase(c)
    p, r = c.numerator, c.denominator
    h, s = 2*r-p, r-p
    with localcontext() as ctx:
        digits = len(str(r))
        ctx.prec = 3*digits+24
        scale = Decimal(h*s).sqrt()
        start = Decimal(h*m-p*hi)/(2*scale)-k
        step = Decimal(p)/scale
        print(f"c = {value}, last exceptional k = {k}, k0 = {k+1}")
        print(f"m = {m}, ell = {hi} down to {lo} by 2")
        print(f"extra jumps after +2 = {jumps}, first gain = {first}, peak gain = {peak}")
        print(f"first u ~ {start:.{digits+10}f}, spacing ~ {step:.14g}")
        print("See ../last-staircase.md for the exact formulas and all intermediate gains.")


def report(value, *bounds):
    c = Fraction(value)
    witness = largest(c, *bounds)
    if witness is None:
        print(value, "no witness in range")
        return
    k, n, ell = witness
    with localcontext() as ctx:
        ctx.prec = len(str(c.denominator))+20
        x = Decimal(c.numerator)/c.denominator
        distance = (6-2*Decimal(2).sqrt()-k*x)/x.sqrt()
    print(f"{value}  {k}  {n}  {ell}  {distance:.8f}")


if __name__ == "__main__":
    if argv[1:2] in (["-h"], ["--help"]):
        print(__doc__)
    elif argv[1:2] in (["--start"], ["--last"]):
        if len(argv) != 3:
            raise SystemExit("Use --start c or --last c with a rational shift.")
        try:
            (report_start if argv[1] == "--start" else report_last)(argv[2])
        except (ValueError, ZeroDivisionError) as exc:
            raise SystemExit(str(exc)) from None
    elif argv[1:2] == ["--plateau"]:
        report_plateau(*argv[2:])
    else:
        print("c  k  n  ell  scaled_distance")
        if len(argv) > 1:
            report(argv[1], *map(int, argv[2:]))
        else:
            for exponent in (2, 4, 6, 8, 10, 12, 16, 20):
                report(f"1e-{exponent}")
