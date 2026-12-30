# How much can a rational shift tie?

Use $A$ for the number of least-sum lists at target $M$ and $E$
for the number of them scoring exactly $M$. As usual we ignore zeros
and permutations. A right endpoint means $A=E$.

**Theorem.** The sharp bounds depend on whether the shift is rational.

| Shift | $A$ | $E$ | $A$ at a right endpoint |
|:---|---:|---:|---:|
| Arbitrary $0\lt c\lt1$ | 11 | 8 | 6 |
| Rational $0\lt c\lt1$ | **9** | **6** | **5** |

For the first line see [the global proof](../ties.md). The second
line is attained at targets $15\,263$, $15\,765$ and $193\,168$,
respectively, for every rational $0\lt c\le10^{-67}$ by the
[single-row examples](../ties.md#examples-that-use-only-rational-shifts).
The distinction already appears at the first of these targets.
As $c$ increases, the nine lists can meet a tenth, but their meeting
requires $19-30264c+5040c^2=0$. The smaller root is irrational.

## 1. A divisibility condition

Write $C(k)=\binom k2$, $`C(k)<M\le C(k+1)`$. First take $k\ge1000$.
Only $ck\lt1.91$ needs consideration. If any proposed bound fails,
there must be two winning labels, with the higher one $d=6$ or 7
using an integer test. Put $W=dn-p$ for index $p$ and length $n$.

| $d$ | Necessary $W$ for a violation |
|---:|:---|
| 6 | 25, 30 |
| 7 | 24, 26, 30, 32, 36 |

Indeed a lower label contributes at most two lists and one exact hit
below 6, or three lists and two exact hits below 7. At a right
endpoint it contributes at most one. In the
[longest-word enumeration](longest-ties.md#5-reproducing-the-enumeration)
use $R=6$ and retain the following cases.

* For 6 require at least eight lists or at least six exact hits.
* For 7 require at least seven lists or at least five exact hits.

The table records $(d-1)U-dH$ in these cases. The range $U\ge13$
is excluded by the same enumeration, so stabilization at $R=6$
suffices.

Write $c=a/B$ in lowest terms and $D_i=iB-a$. Multiply prices in
original units by $\sqrt B$. The higher price is
$(Bp-an)/\sqrt{D_d}$. For the lower label $e$ the
[explicit tests](../all-targets.md#1-the-formula-for-m66) give the
following denominators for the **square** of the scaled price.

| Lower price | Denominator, allowing extra factors |
|:---|:---|
| Integer or pure | $D_e$ |
| Stable $T,V$ or mixed labels 2 and 5 | $D_5$ |
| Reciprocal tail | $D_eD_{e-1}^2$ |
| $G$ | $D_1D_2D_3$ |

For instance the reciprocal list has terms with denominators
$\sqrt{D_e}$ and $D_{e-1}$ after scaling. In every line the numerator
of the square is an integer plus a square root of an integer.
The price squared is rational at this tie, so the whole numerator
is an integer. Also the scaled price is a positive sum of rational
multiples of square roots with a nonzero term in the class of
$\sqrt{D_e}$. For $G$ the main entries supply this term. Independence
of distinct squarefree radicals therefore requires $D_dD_e$ to be
a square.

Write the denominator as $\prod_{i\in I}D_i$, allowing repetitions.
Reduction modulo $D_d$ gives
$Bp-an=nD_d-BW$ and $D_i\equiv(i-d)B$. Since $(B,D_d)=1$,

```math
D_d\mid W^2\prod_{i\in I}(d-i),\qquad
\frac{D_d}d\lt B\le\frac{D_d}{d-191/100000}.
```

These conditions and the square condition already conflict.
The check below uses `A` for the numerator of the shift.

~~~python
from math import gcd, isqrt, prod

for d, weights in [(6,(25,30)), (7,(24,26,30,32,36))]:
    for e in range(1,d):
        terms = [(e,)]
        if e in (1,2):
            terms.append((5,))
        if e == 3:
            terms.append((1,2,3))
        if e >= 3:
            terms.append((e,e-1,e-1))
        for W in weights:
            for I in terms:
                N = W**2*prod(d-i for i in I)
                for D in range(1,N+1):
                    if N % D:
                        continue
                    for B in range(D//d+1,100000*D//(100000*d-191)+1):
                        A = d*B-D
                        t = D*(e*B-A)
                        assert gcd(A,B) != 1 or isqrt(t)**2 != t
~~~

## 2. The finite range

For $k\le11$ there are at most four lists. On $12\le k\le999$
only ten simultaneous lists could violate the rational bounds by
[the middle-range proof](ties-middle.md). There are at most two
winning prices in the relevant range. One of them must supply at
least five lists, hence has label 6 or 7 and $U\le12$. We have
$1-U\le b\le3$ in the notation $M=dC(R)+UR+b$. Also $R\lt420$
since $M\le C(1000)$. This leaves 3,870 targets even before imposing
selection of the index. The [exact curve query](../curves.py) leaves
only seven tenfold switches. The isolated additions at small targets
are all covered by the bound of four.

For a root of a polynomial with integer coefficients the absolute
leading coefficient $n$ bounds the reduced denominator of any
rational root. Distinct rationals with denominators at most $n$
are spaced by at least $1/n^2$. Once the isolating interval has
width at most $1/(4n^2)$, a rational root in it must be the nearest
such fraction to the midpoint. Run the following from [inverse](..)
with assertions enabled.

~~~python
from curves import C, lists_at, pieces, sign, tests
from sharp.longest import longest

targets = set()
for d in (6,7):
    for R in range(420):
        for U in range(13):
            for b in range(1-U,4):
                M = d*C(R)+R*U+b
                if 66 < M <= C(1000) and len(longest(d,d*R+U,M)) >= 5:
                    targets.add(M)

pairs, winners = 0, []
for M in sorted(targets):
    sizes = sorted(len(longest(d,p,M)) if w == 'I' else 1
                   for d,p,w,n in tests(M))
    if sum(sizes[-2:]) < 10:
        continue
    pairs += 1
    W, roots = pieces(M)
    for i, x in enumerate(roots):
        if len(lists_at(M,W[i],W[i+1])) < 10:
            continue
        winners.append(M)
        n = abs(x.poly[-1])
        while 4*n*n*(x.hi-x.lo) > 1:
            x.narrow()
        r = ((x.lo+x.hi)/2).limit_denominator(n)
        assert not (x.lo <= r <= x.hi and sign(x.poly,r) == 0)

assert (len(targets),pairs) == (3870,545)
assert winners == [15263,21334,60774,70531,133983,145638,389518]
~~~
