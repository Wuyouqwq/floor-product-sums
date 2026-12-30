"""Exact path probabilities in Q(sqrt(2),sqrt(3),sqrt(5),sqrt(7)). See path-law.md."""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod

DIGITS = (7, 6, 5, 3, 2)


@lru_cache(maxsize=128)
def _lower(d, bits):
    return isqrt(d << (2*bits))


class Surd:
    """Rational linear combination of square roots of squarefree integers."""

    def __init__(self, terms):
        self.terms = {d:F(c) for d,c in terms.items() if c}

    def __bool__(self):
        return bool(self.terms)

    def __add__(self, other):
        if not isinstance(other, Surd):
            other = Surd({1:other})
        out = self.terms.copy()
        for d,c in other.terms.items():
            out[d] = out.get(d,0)+c
        return Surd(out)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Surd):
            return Surd({d:c*other for d,c in self.terms.items()})
        out = defaultdict(int)
        for d,x in self.terms.items():
            for e,y in other.terms.items():
                g = gcd(d,e)
                out[(d//g)*(e//g)] += x*y*g
        return Surd(out)

    __rmul__ = __mul__

    def __truediv__(self, q):
        return self*(1/F(q))

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("Use a nonnegative integer exponent.")
        if n == 0:
            return Surd({1:1})
        if n == 1:
            return self
        half = self**(n//2)
        return half*half*(self if n%2 else 1)

    def __lt__(self, other):
        diff = (self-other).terms
        if not diff:
            return False
        bits = 24
        err = sum(abs(c) for c in diff.values())
        while True:
            low = sum(c*_lower(i,bits) for i,c in diff.items())
            if abs(low) > err:
                return low < 0
            bits *= 2

    def __str__(self):
        terms = [str(c) + (f"*sqrt({d})" if d>1 else "")
                 for d,c in sorted(self.terms.items())]
        return " + ".join(terms).replace("+ -", "- ") or "0"

    def decimal(self, digits=16):
        """A decimal display. All path decisions and sums use the exact terms."""
        with localcontext() as ctx:
            ctx.prec = digits+36
            v = sum((Decimal(c.numerator)*Decimal(d).sqrt()/c.denominator
                     for d,c in self.terms.items()), Decimal(0))
            ctx.prec = digits
            return +v


ZERO = Surd({})
ONE = Surd({1:1})
ROOT = {i:Surd({i:1}) for i in (*DIGITS,1)}
ROOT[4] = 2*ONE
LOW = {i:(s-1)/2 for i,s in ROOT.items()}
HIGH = {i:LOW[i]+s/i for i,s in ROOT.items()}
SLOPE = {i:F(i-1,2*i) for i in ROOT}


def _moment(counts, h, q, R, section):
    """Monomial integral by divided differences, repeated nodes included."""
    n = len(counts)+sum(counts)
    nodes = [F(0)] + sorted(x for x,m in zip(q,counts) for _ in range(m+1))
    power = n-int(section)

    def derivative(x,j):
        if not R < h*x or j > power:
            return ZERO
        return (h*x-R)**(power-j)*h**j/(factorial(power-j)*factorial(j))

    col = [derivative(x,0) for x in nodes]
    for j in range(1,n+1):
        col = [(col[i+1]-col[i])/(nodes[i+j]-nodes[i])
               if nodes[i+j] != nodes[i] else derivative(nodes[i],j)
               for i in range(len(col)-1)]
    return col[0]*prod(factorial(x) for x in counts)


def _integrate(h, q, R, section, forms):
    if not ZERO < h or not R < h*max(q):
        return ZERO
    n = len(q)
    terms = {}
    for js in product(range(n+1), repeat=len(forms)):
        coeff = prod((f[j] for f,j in zip(forms,js)), start=ONE)
        if coeff:
            key = tuple(js.count(j+1) for j in range(n))
            terms[key] = terms.get(key,ZERO)+coeff
    return sum((c*_moment(key,h,q,R,section) for key,c in terms.items()), ZERO)


def _probability(path, offset, position):
    top = path[0]
    slopes = [SLOPE[d] for d in path[:-1]]
    special = offset in (1,2)
    random_end = offset is None and position is None
    if special:
        end = 13*ROOT[5]/5-5 if offset==1 else 4*ROOT[5]-8
        cap = ONE*(F(2,3) if offset==1 else F(5,6))
    else:
        end = ONE-(position or 0)
        cap = HIGH[2]
    if not random_end and not slopes:
        if special:
            return ZERO
        return prod((max(ZERO, min(ONE, ROOT[i]*(HIGH[i]-end))) for i in DIGITS),
                    start=ONE)
    if not LOW[top] < end:
        return ZERO

    def weights(i):
        return ([F(1)] if random_end else [])+[min(F(1),SLOPE[i]/g) for g in slopes]

    q = weights(4 if special else 2)
    other = [i for i in DIGITS if i not in path]
    cuts = sorted([LOW[top],end]+[LOW[i] for i in other if LOW[top] < LOW[i] < end])
    total = ZERO
    for L,U in zip(cuts,cuts[1:]):
        forms = [[HIGH[i]-LOW[i]]+[0]*len(q) if L < LOW[i]
                 else [HIGH[i]-end]+weights(i) for i in other]
        for value,sign in ((L,1),(U,-1)):
            total += sign*_integrate(end-value,q,end-cap,4 in path,forms)
    jac = prod((SLOPE[d]-SLOPE[e])/SLOPE[d] for d,e in zip(path,path[1:]))
    return 6*ROOT[5]*ROOT[7]*jac*total


def distribution(*, offset=None, position=None):
    """All targets, fixed offset j, or j>=3 with j/k tending to a given fraction."""
    if offset is not None and (type(offset) is not int or offset < 1 or position is not None):
        raise ValueError("Use a positive integer offset alone.")
    if position is not None:
        position = F(position)
        if not 0 <= position <= 1:
            raise ValueError("The limiting position must lie in [0,1].")
    labels = (7,6,5,4,3,2) if offset in (1,2) else DIGITS
    result = {p+(1,):_probability(p+(1,),offset,position)
              for m in range(len(labels)+1) for p in combinations(labels,m)}
    assert not (sum(result.values(),ZERO)-1)
    assert not any(v < ZERO for v in result.values())
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--offset", type=int)
    group.add_argument("--position", type=F)
    cli.add_argument("--exact", action="store_true")
    args = cli.parse_args()
    values = distribution(offset=args.offset, position=args.position)
    for p,z in values.items():
        if z:
            print("".join(map(str,p)), z if args.exact else z.decimal())
    print("Positive paths", sum(bool(x) for x in values.values()))
    mean = sum(((len(p)-1)*z for p,z in values.items()),ZERO)
    print("Mean number of changes", mean if args.exact else mean.decimal())
