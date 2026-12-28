# Inverting the reciprocal offers from shift one sixteenth

Let $1/16\le c\le1/8$, $12\le k\le50$,
$C(k)=\binom k2$, $M=C(k)+j$, $1\le j\le k$. Put
```math
a_d=\frac{d-c}{1-c},\qquad Q_d=\sqrt{a_d},\qquad
a=a_2,\qquad b=a_3=2a-1.
```
All costs are normalized. By the [coverage theorem](thirteen.md),
the following candidates contain all lists of least total sum
for score at least $M$, up to zeros and permutation. This note
determines the inverse prices, all ties and the exact stability
cutoff throughout the interval.

* The $k+1$ ones have price $E=k+1$ and gain $k$.
* Two $Q_2$ and $k-2$ ones have price $`P=k-2+2Q_2<E`$ and gain one.
  This is the only jump of the [stable formula](../stable-formula.md)
  in the present range.
* For $d=2,3$, take $h$ copies of $Q_d$ and $t$ copies of $1/Q_d$.
  The price and gain are
  $`\displaystyle L_d(h,t)=hQ_d+t/Q_d,\qquad g=dC(h)+ht-C(k).`$
* In row 14 include a second list at the price $L_3(8,1)$,
  with seven $Q_3$ and two $`a_2/Q_3`$. Both lists score 92.

## 1. Inverse table

The default is $P$ for $j=1$ and $E$ for $j\ge2$.
Within the specified $k$, take the first line with $g\ge j$.
If none exists, retain the default. Otherwise compare that line
with the default using the column for $j$. The pair $(h,t)$ uses
$d=2$ unless explicitly marked $d=3$.

A sign $`<`$ or $`>`$ means the line is always cheaper or always dearer
than the default. A dash marks a column that is never queried.
A number $D$ gives an exact crossing. Define
```math
(H,N)=
\begin{cases}
(h-2,k-2)&j=1,\\
(h,k+1)&j\ge2,
\end{cases}
\qquad
D=N^2-4Ht,\quad
q=\frac{N+\sqrt D}{2H},\quad
\gamma=\frac{q^2-d}{q^2-1}.
```
Use the line for $`c<\gamma`$, the default for $`c>\gamma`$,
and **both** at equality. The symbol $\star$ obeys the same rule
with the special root in §2. Whenever the $d=3$ line in row 14 is
selected, keep both of its lists.

| $k$ | $(h,t)$ | $g$ | $j=1$ | $j\ge2$ |
|---:|:---:|---:|:---:|:---:|
| 12 | $(7,4)$ | 4 | 20 | $`<`$ |
| 12 | $(8,2)$ | 6 | — | 105 |
| 13 | $(8,3)$ | 2 | $`<`$ | $`<`$ |
| 13 | $(9,1)$ | 3 | — | $`<`$ |
| 14 | $(8,1)$, $d=3$ | 1 | $\star$ | — |
| 14 | $(8,5)$ | 5 | — | 65 |
| 15 | $(9,4)$ | 3 | $`<`$ | $`<`$ |
| 15 | $(10,2)$ | 5 | — | 176 |
| 16 | $(11,1)$ | 1 | $`<`$ | — |
| 16 | $(8,5)$, $d=3$ | 4 | — | 129 |
| 17 | $(10,5)$ | 4 | 65 | 124 |
| 17 | $(11,3)$ | 7 | — | 192 |
| 17 | $(12,1)$ | 8 | — | 276 |
| 18 | $(11,4)$ | 1 | $`<`$ | — |
| 18 | $(12,2)$ | 3 | — | $`<`$ |
| 19 | $(10,4)$, $d=3$ | 4 | $`>`$ | 240 |
| 19 | $(11,6)$ | 5 | — | 136 |
| 20 | $(12,5)$ | 2 | 124 | $`<`$ |
| 20 | $(13,3)$ | 5 | — | 285 |
| 20 | $(14,1)$ | 6 | — | 385 |
| 22 | $(13,6)$ | 3 | 136 | 217 |
| 22 | $(14,4)$ | 7 | — | 305 |
| 22 | $(15,2)$ | 9 | — | 409 |
| 23 | $(15,3)$ | 2 | 285 | 396 |
| 23 | $(16,1)$ | 3 | — | 512 |
| 24 | $(14,7)$ | 4 | $`>`$ | 233 |
| 25 | $(16,4)$ | 4 | 305 | 420 |
| 25 | $(17,2)$ | 6 | — | 540 |
| 27 | $(16,7)$ | 1 | 233 | — |
| 27 | $(17,5)$ | 6 | — | 444 |
| 27 | $(18,3)$ | 9 | — | 568 |
| 28 | $(19,2)$ | 2 | 540 | 689 |
| 30 | $(19,5)$ | 2 | 444 | 581 |
| 30 | $(20,3)$ | 5 | — | 721 |
| 30 | $(21,1)$ | 6 | — | 877 |
| 32 | $(20,6)$ | 4 | $`>`$ | 609 |
| 32 | $(21,4)$ | 8 | — | 753 |
| 33 | $(23,1)$ | 1 | 877 | — |
| 35 | $(23,4)$ | 3 | 753 | 928 |
| 35 | $(24,2)$ | 5 | — | 1104 |
| 37 | $(23,7)$ | 1 | $`>`$ | — |
| 37 | $(24,5)$ | 6 | — | 964 |
| 40 | $(27,3)$ | 3 | $`>`$ | 1357 |
| 40 | $(28,1)$ | 4 | — | 1569 |
| 42 | $(27,6)$ | 3 | $`>`$ | 1201 |
| 45 | $(31,2)$ | 2 | $`>`$ | 1868 |

Only the first line of row 37 never wins. The other
45 reciprocal price lines can all win. At every rational shift exactly
one price formula wins for each target in this comparison. For
$M=92$ there are **two winning lists** below $\star$, **three**
at $\star$ (including the common pair with ones), and one above it.
For all other targets each selected formula supplies one list,
up to zeros and permutation.

**Restriction to $1/13\le c\le1/8$.** Of the 59 initial triples
in §2, 35 still have price at most $E$ somewhere. Only 25 of the
45 winning lines above can win on this shorter interval. The 20
new winners below $1/13$ are the lines with the following gains
in their respective rows.
```math
\begin{array}{c|rrrrrrrr}
k&14&16&17&19&22&24&27&30\\ \hline
g&5&4&8&4,5&9&4&1,6,9&6
\end{array}
\quad
\begin{array}{c|rrrrrrr}
k&32&33&35&37&40&42&45\\ \hline
g&4,8&1&5&6&3,4&3&2
\end{array}
```

## 2. Derivation and the exceptional crossing

Write $u=31/15$, $v=15/7$ for the endpoints of $a$ and
$r=2u-1$, $s=2v-1$ for those of $b$.
For fixed $d$ put $A=a_d(1/16)$. A relevant line has $`g>0`$ and
$L_d\le E$ somewhere. If $t\ge hA$, AM–GM gives $ht\le E^2/4$
and $h^2\le E^2/(4A)$. Hence $`dC(h)+ht<3E^2/8<C(k)`$, since
$`A>d`$ and $k\ge12$. Thus $`t<hA`$ and $L_d$ is strictly increasing
in $c$. It suffices to test $L_d\le E$ at the left endpoint.
For $1\le h\le k$ the exact range is
```math
\max\left(0,1+\left\lfloor\frac{C(k)-dC(h)}h\right\rfloor\right)
\le t\le \lfloor E\sqrt A-hA\rfloor .
```

This gives 59 lines. Seven have $t=0$, in rows $12,15,18,25,28,35$
for $d=2$ and row 15 for $d=3$. Replacing one main entry by $d$
reciprocals keeps the score and strictly decreases the price there.
Six more lines lose to a cheaper offer with at least the same gain.
For rows $12,12,15,18,22,25$ respectively, compare $L_3(h,t)$ for
```math
(6,4),(7,1),(8,3),(10,2),(12,3),(14,2)
```
with $L_2(H,T)$ for
```math
(7,4),(7,4),(9,4),(12,2),(13,6),(16,4).
```
Direct substitution gives $`L_3(h,t)>L_2(H,T)`$ at $a=u$ and
```math
\frac{dL_3}{da}\ \ge\ \frac{hr-t}{s^{3/2}}
\ \gt \ \frac{Hv-T}{2u^{3/2}}\ \ge\ \frac{dL_2}{da}.
```

The 46 remaining lines appear in §1. Within each $(k,d)$ the
index $p=dh+t$ is fixed. Replacing $d$ reciprocals by one main
entry raises the price by $`(a_d-d)/Q_d`$ and the score by the
number of reciprocals left. This proves the first-qualifying-line
rule for a single $d$.

**Rows with two values of $d$.** The following endpoint tests
justify the ordering in the three mixed rows. Write $L_d(h,t;c)$
when specifying the shift and $P(c)$ for the common price in
the given row.

* In row 14, $`L_2(8,5;1/16)>P(1/8)`$, so this line can only win
  for $j\ge2$. For $j=1$ compare $L_3(8,1)$ with $P$ below.
* In row 16, $`L_3(8,5;1/16)>L_2(11,1;1/8)`$, so $d=3$ is needed
  only for $2\le j\le4$.
* In row 19, $`L_3(10,4;1/16)>P(1/8)`$. For the comparison of
  $L_3(10,4)$ with $L_2(11,6)$, the derivative inequality above
  again holds. At $c=67/1000$ we have $`L_3<20<L_2`$. Thus $`L_3<L_2`$
  whenever $L_2\le20$. This leaves $P$ for $j=1$, the $d=3$
  comparison with $E$ for $2\le j\le4$ and the $d=2$ comparison
  with $E$ for $j=5$.

Each numerical comparison in §1 reduces to
$`H\sqrt{a_d}+t/\sqrt{a_d}`$ versus $N$. The left side increases
strictly since $`HA>t`$. The signs at the endpoints give the table
and the larger quadratic root gives the crossing. All 45 numerical
discriminants in the table are nonsquares, so a rational $c$ cannot
give equality. Indeed rational $a_d$ would force
$`\sqrt{a_d}=(Ha_d+t)/N`$ rational.

**Row 14.** Since $2a=b+1$, the two lists have identical price
throughout the interval,
```math
8Q_3+1/Q_3=7Q_3+2a/Q_3.
```
In the second list each mixed pair scores two, and the pair of
smaller entries scores one since $`1<a^2/b<a`$. Thus their scores are
```math
3C(8)+8=3C(7)+2\cdot7\cdot2+1=92=C(14)+1.
```
The crossing $\star$ is the unique solution in the interval of
```math
8\sqrt b+1/\sqrt b=12+2\sqrt a.
```
The derivative of the left side with respect to $a$ is at least
$`(8r-1)/s^{3/2}>1/\sqrt u`$, an upper bound for the derivative
on the right. Direct substitution brackets the crossing strictly
between $0.097382$ and $0.097383$. At $c=1/13$ the winning line costs
```math
\frac{79\sqrt{114}}{57}\lt 12+\frac{5\sqrt3}{3}.
```
If $a$ were rational at the crossing, squaring would force
$x=\sqrt a$ rational. But
```math
(16x^2-7)^2-(12+2x)^2(2x^2-1)
=248x^4-96x^3-508x^2+48x+193
```
has no rational root. Its leading coefficient is prime to three
and the reduction $2x^4+2x^2+1$ has no root modulo three.

## 3. Coverage by the query menus

For all 59 lines, direct integer checks below give
```math
H_d(p-1)\le C(k)\lt C(k)+g\le H_d(p),\qquad
d^2(k+1)^2\lt (p+1)^2a_d(1/16),\qquad t\le7,
```
where $H_d(dn+m)=dC(n)+nm$ for $`0\le m<d`$.
Whenever such a line costs at most $E$, we also have $`ck<3`$.
This is immediate for $`k<24`$. For larger $k$ its price already
exceeds $E$ at $c=3/k$. Hence the sharp stability shortcut does
not bypass a relevant line. The small-shift shortcut requires
$c\le1/65$.

In [the inverse query](../inverse.py) every target reached by a
line has main index $p$ for that $d$. At this index the empty word
chooses the largest $t\equiv p\bmod d$ attaining the target.
Indeed $2d(dC(h)+ht)=p^2-dp+dt-t^2$, giving the integer square
root in `inverse_word`. The choice only lowers cost, so each
winning reciprocal line itself is recovered, including ties with
$P$ or $E$. Both defaults are supplied directly.

For the $d=3$ line in row 14 the empty word recovers the common price. The option
`--ties` also recovers the second list whenever this price wins.
Indeed [the longest-word query](../sharp/longest.py) at
$(d,p,M)=(3,25,92)$ returns the two label counts $(1,0,8)$
and $(0,2,7)$ in order of labels $1,2,3$. Both have length nine,
and at this length the deficit from nine threes is two, forcing
$`2n_1+n_2=2`$. For example, `python -B inverse.py 92 1/13 --ties`
prints both lists with original sum $(25-9c)/\sqrt{3-c}$.

In [the forward query](../stability/query_catalogue.py), if the
line is affordable at $`k\le S<k+1`$, then
```math
p-1\lt p-t(a_d-d)/a_d\le dS/Q_d\lt p+1.
```
Here $`(a_d-d)/a_d\le2/23`$ and $t\le7$. Thus the two tested indices
include $p$. At $p$ the empty word chooses the smallest affordable
$t$ in the residue class, maximizing its score by the replacement
rule. This applies to both the full and compact menus. The stable
offer is included directly and the next row starts with $k+1$ ones.
These are statements about menu coverage, independent of the
programs' proof-status flags.

## 4. Exact stability cutoff

For $k=45,40,35,30,28,23$ write $\gamma_k$ for the §1 crossing for
$j=2$ in the first line of the row. In this order the six roots
lie in the open intervals
```math
\begin{aligned}
&(0.06614,0.06615),\quad (0.07212,0.07213),\quad (0.08053,0.08054),\\
&(0.09321,0.09322),\quad (0.10223,0.10224),\quad (0.12382,0.12383).
\end{aligned}
```
These brackets follow by substituting the rational endpoints in
$(ha+t)^2-(k+1)^2a$. In each of these six rows the first line has
gain at least two, so the row improves on stability precisely for
$`c<\gamma_k`$.

All other rows above 20 are either empty or cease to improve on
stability earlier than a larger row. Indeed, the cheapest line of
each of the following rows already exceeds $E$ at the indicated
shift, by the same rational test.
```math
\begin{array}{c|ccccccc}
k&42&37&32&27&25&24&22\\ \hline
c&0.064&0.071&0.074&0.088&0.100&0.064&0.096
\end{array}
```
Row 33 has gain one only and its line costs more than $P$ at $`c=0.077<\gamma_{35}`$.
Row 20 beats $E$ for $j=2$ throughout. For $k\ge51$ the
[uniform bound](sharp-uniform-bound.md) applies since
$`51/16>6-2\sqrt2`$.

Thus the first row from which the stable value always holds is
```math
\boxed{\begin{array}{c|r}
\text{range of }c& k_0(c)\\ \hline
[1/16,\gamma_{45}) &46\\
{}[\gamma_{45},\gamma_{40}) &41\\
{}[\gamma_{40},\gamma_{35}) &36\\
{}[\gamma_{35},\gamma_{30}) &31\\
{}[\gamma_{30},\gamma_{28}) &29\\
{}[\gamma_{28},\gamma_{23}) &24\\
{}[\gamma_{23},1/8] &21
\end{array}}
```
At equality with $E$ the offer cannot improve the forward value
at a budget strictly below $k+1$, which explains the closed left
endpoints. For example $k_0(1/16)=46$ and $k_0(1/13)=36$. The last
improvements there are respectively
```math
31Q_2+2/Q_2=991/\sqrt{465}\lt 46,\qquad
23Q_2+4/Q_2=623\sqrt3/30\lt 36.
```

## 5. Reproducing the finite checks

The following Python code constructs the 59 triples indexed by row,
checks §3 and prints the 46 lines in §1. The floor for the upper
bound on $t$ uses $A=x/y$ and an integer square root, so no rounding
of a crossing enters the table.

```python
from fractions import Fraction as F
from math import isqrt

def C(n):
    return n*(n-1)//2

def H(d, p):
    n, m = divmod(p, d)
    return d*C(n)+n*m

u, v = F(31, 15), F(15, 7)
r, s = 2*u-1, 2*v-1

def mark(h, t, n, u=u, v=v):
    assert h*u > t
    left, right = ((h*a+t)**2-n*n*a for a in (u, v))
    assert left*right != 0
    if left > 0:
        return ">"
    if right < 0:
        return "<"
    D = n*n-4*h*t
    assert isqrt(D)**2 != D
    return D

TABLE = {}
for k in range(12, 51):
    for d, A in ((2, u), (3, r)):
        x, y = A.numerator, A.denominator
        for h in range(1, k+1):
            lo = max(0, 1+(C(k)-d*C(h))//h)
            hi = (isqrt((k+1)**2*x*y)-h*x)//y
            for t in range(lo, hi+1):
                p = d*h+t
                assert H(d, p-1) <= C(k) < d*C(h)+h*t <= H(d, p)
                assert d*d*(k+1)**2 < (p+1)**2*A and t <= 7
                if k >= 24:
                    a = F(d*k-3, k-3)
                    assert (h*a+t)**2 > (k+1)**2*a
                TABLE.setdefault(k, []).append((d, h, t))

assert sum(map(len, TABLE.values())) == 59
for k, row in TABLE.items():
    prev = 0
    ordered = []
    for d, h, t in row:
        g = d*C(h)+h*t-C(k)
        if t == 0:
            assert (d, h-1, d) in row
            continue
        if d == 3 and k not in (14, 16, 19):
            i, z = {12:(7,4), 15:(9,4), 18:(12,2), 22:(13,6), 25:(16,4)}[k]
            assert (2, i, z) in row and 2*C(i)+i*z >= C(k)+g
            assert (h*r+t)**2*u > (i*u+z)**2*r
            assert 4*u**3*(h*r-t)**2 > s**3*(i*v-z)**2
            continue
        ordered.append((g,d,h,t))
    for g,d,h,t in sorted(ordered):
        assert g > prev
        if prev and d == last_d:
            assert d*h+t == index
        last_d, index = d, d*h+t
        first = "-" if prev else (mark(h-2,t,k-2) if d == 2 else
                                  "*" if k == 14 else ">")
        later = "-" if g == 1 else mark(h,t,k+1, u if d == 2 else r,
                                       v if d == 2 else s)
        print(k, d, h, t, g, first, later)
        prev = g
```
