"""Reproduce the numerical examples in three-cores.md using the standard library.

The two sums bracket the integral in exact arithmetic. Decimal evaluation is
for numerical reproduction only. The proofs in the paper use no quadrature.
"""

from decimal import Decimal as D, localcontext
from math import factorial


def prices(c):
    delta = c / (1 - c)
    a, b, p, q = (j + (j - 1) * delta for j in (2, 3, 5, 6))
    # Each tuple gives A_J, d_J, sigma_J, min M, left and right (alpha,beta)
    # for the two branches alpha*t + beta/t.
    return {
        "T": (4, 3, 1, (2*a+b)/a.sqrt(), (1,a+b), (2,b)),
        "D": (8, 4, 6, 4*p.sqrt(), (1,3*p), (4,0)),
        "H": (8, 4, 2, 2*(p+q)/q.sqrt(), (1,2*p+q), (2,2*p)),
    }


def crossing():
    lo, hi = D(0), D(1)/65
    for _ in range(160):
        mid = (lo+hi)/2
        rows = prices(mid)
        if rows["D"][3]-rows["T"][3] < 4:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def volume(row, k, n, u, steps=2048):
    """Return numerical lower and upper sums for the ordered n-volume."""
    A, d, sigma, minimum, left, right = row
    ones, zeros = k-A, n-d-(k-A)
    eps = A+u-minimum
    if min(ones, zeros) < 0 or eps <= 0:
        return D(0), D(0)

    def density(v):
        # Inverse derivatives of the two branches, each taken in absolute value.
        m = minimum + v
        def branch(pair, sign):
            alpha, beta = pair
            return (m/(m*m-4*alpha*beta).sqrt() + sign)/(2*alpha)
        return (branch(left,-1) + branch(right,1))/sigma

    lo = hi = D(0)
    last, previous = density(0), D(1)
    for i in range(1, steps+1):
        value = density(eps*i/steps)
        assert value <= last
        remaining = (D(steps-i)/steps)**n
        weight = previous - remaining
        lo += weight*value
        hi += weight*last
        previous, last = remaining, value
    scale = eps**n/(factorial(n)*factorial(ones)*factorial(zeros))
    return lo*scale, hi*scale


def check():
    c = crossing()
    ch = (391-D(152361).sqrt())/130
    rows = prices(c)
    e0 = rows["T"][3]-4
    assert abs(prices(ch)["H"][3]-9) < D("1e-45")
    print(f"c_H = {ch:.15f}, c_0 = {c:.15f}, E_0 = {e0:.15f}")
    for k in (8, 9, 10):
        n, u = k-1, e0 + D("0.0001")
        t0,t1 = volume(rows["T"],k,n,u)
        d0,d1 = volume(rows["D"],k,n,u)
        assert (d1 < t0 if k < 10 else d0 > t1)
        print(f"k={k:2d} n={n}: D/T between {d0/t1:.9f} and {d1/t0:.9f}")

    rows = prices(D(0))
    d0,d1 = volume(rows["D"],8,4,D("0.99999"))
    h0,h1 = volume(rows["H"],8,4,D("0.99999"))
    assert 0 < h1 < d0*16/81
    print(f"c=0 k=8 n=4 u=0.99999: H/D between {h0/d1:.9f} and {h1/d0:.9f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        check()
