# Four fixed radicals and repeated queries

Let $s_d=\sqrt{d-c}$, with rational $0\le c\lt1$. Use the original
sum $t$ or its normalized value $T=t/s_1$. We count integer square
roots. All other operations below are a bounded number of rational
operations, integer divisions and comparisons per query. The minimum
sum itself is returned in radical form.

**Theorem.** Four fixed radicals suffice to find both the exact
maximum $F_c(t)$ and the [six-pair maximum](../inverse/six-pairs.md)
when either $t$ or $T$ is rational. If only its square is rational,
five roots suffice. The four constants are
```math
 \boxed{\sqrt2,\quad\sqrt3,\quad\sqrt5,\quad\sqrt7 .}
```
For the inverse problem one calculation of at most **ten** roots
at a given target $M$ gives the minimum $S_c(M)$ and **both**
[plateau endpoints](plateau.md) for **every rational shift**.
Additional shifts require no more roots. Five suffice for zero alone.

| Quantity | Calculator | Higher precision |
|:---|---:|---:|
| Maximum, rational $t$ or $T$ | 6 | 4 |
| Maximum, rational $t^2$ or $T^2$ | 6 | 5 |
| $S_c(M)$ and right endpoint, $c\gt0$ | 10 | 10 |
| $S_c(M)$ and both endpoints, $c\gt0$ | 16 | 10 |
| $S_0(M)$ and both endpoints | 5 | 5 |

These are upper bounds. The [calculator](../inverse/compact.py)
uses smaller integers and simpler tests. The last column illustrates
which square roots can be shared. It can cost more in bit operations.

## 1. The range where six rows can matter

Use $C(k)=k(k-1)/2$. In the forward direction $k=\lfloor T\rfloor$.
In reverse choose $C(k)\lt M\le C(k+1)$. Check $k\ge64$ and, for
positive shifts, $k\ge\lceil8/c\rceil$ by squaring or by triangular
comparisons. These checks need no roots.

* If $k\lt64$ all counts in the [forward](six-roots.md) and
  [inverse](../inverse/compact.md) rules are bounded. In particular
  $p=\lfloor dt/s_d\rfloor\le\sqrt d\,T\lt170$ and the next-index
  parameter $W$ matters only for $0\le W\lt(d-1)(p+1)/d$.
  Obtain the indices by boundedly many comparisons. For inverse
  queries the same applies to the strict forward scan at the
  winning price. There its strict normalized floor is $k$.
* If $k\ge64$ and $kc\ge8$, one square root for $k$ suffices.
  The [uniform stability theorem](../inverse/nearcritical/sharp-uniform-bound.md)
  gives the full maximum using just the two stable thresholds.
  They also give both endpoints in reverse by comparison with
  the winner and the next integer threshold. The six-pair maximum
  here is $C(k)$. Indeed with $Q=s_d/s_1$ and $d\ge2$, the pair
  constraint $nQ+u/Q\le T$ gives
  $dC(n)+nu\le nQT-(Q^2-d/2)n^2-dn/2$. Its upper bound after
  dropping the last term and completing the square is
```math
  \frac{(k+1)^2}{2(2-d/Q^2)}
  \le\frac{(k+1)^2}{2(1+c/2)}\le C(k),
```
  since $2-d/Q^2=1+(d-1)c/(d-c)$ and
  $(k+1)^2\le k(k-1)(1+4/k)$.

It remains to handle $k\ge64,\ kc\lt8$. Thus $c\lt1/8$.
Write $K=k+1$, so $Kc\lt9$.

## 2. A rational approximation with exact rounding

Choose an integer $D\ge2^{16}K$ with $Dc\ge2^{16}K$ when $c\gt0$.
For $c=a/b$ one can take $D=2^{16}b(1+\lceil Y\rceil)$ with $Y$
the input square $t^2$ or $T^2$, or the target $M$ in reverse.
Compute $\bar r_d=\lfloor D\sqrt d\rfloor/D$ for $d=2,3,5,7$.
Use $\bar r_1=1,\ \bar r_4=2,\ \bar r_6=\bar r_2\bar r_3$.
Set
```math
 R(x)=\frac{1-x+x^2/8}{1-x/2},\qquad
 \bar s_d=\bar r_d R(c/d),\qquad
 \epsilon=\frac4D+\frac{c^4}{64}.
```
In fact $R(x)^2-(1-x)=x^4/(64(1-x/2)^2)$, so
$1\le R(x)/\sqrt{1-x}\le1+x^4/90$ on $[0,1/8]$.
Each $\bar s_d$ therefore has relative error at most $\epsilon$.

Use the input $t$ directly or put $\bar t=T\bar s_1$.
If the input is a square $Y$, approximate its root by
$\lfloor\sqrt{\lfloor D^2Y\rfloor}\rfloor/D$ first.
We need only $V_d=t s_d$. Then $\bar V_d=\bar t\,\bar s_d$ satisfies
```math
 |\bar V_d-V_d|\le24K\epsilon\lt
 \begin{cases}c/8&c\gt0,\\ 1/8&c=0.\end{cases}                 \tag{1}
```
Indeed $V_d\le\sqrt7 K$. Even four factors with relative error
at most $\epsilon\lt1/100$, including reciprocals, contribute at
most $6\epsilon$ in relative error. For the last inequality use
$Kc\lt9$ and $c\lt1/8$.

Read the three indices as floors of
```math
 \frac{V_1}{1-c},\qquad
 \frac{dV_d}{d-c},\qquad
 \frac{V_d-(1-c)(p+1)}{c}\quad(c\gt0).
```
They give $k,p,W$ in that order. The approximate floors differ
from the true ones by at most one. Correct them by comparing $V_d$
with the two adjacent rational thresholds, handling signs before
squaring. Here $V_d^2=t^2(d-c)$ is rational. Continue with the
[ordinary forward rule](six-roots.md). Exact equality is included.

## 3. The same four radicals in reverse

First fix one shift. In addition to the four constants compute
$\bar u=\lfloor D\sqrt{2M}\rfloor/D$. For $u=\sqrt{2M}$ we have
$k-1\lt u\lt k+1$. Recover $k$ by triangular comparisons within
two places of $\lfloor\bar u\rfloor$. The five starting indices are
```math
 p_d=\left\lceil d/2+\sqrt{du^2-\kappa_d/4}\right\rceil,\qquad
 (\kappa_2,\kappa_3,\kappa_5,\kappa_6,\kappa_7)=(0,0,15,60,63).
```
The arguments differ from $d/2+\bar r_d\bar u$ by less than one.
The product error is at most $6K/D$, and rationalizing the
subtraction costs at most $63/(4u)$. One adjacent comparison
in each direction suffices. The [inverse rule](../inverse/compact.md)
uses up to five further roots, for lengths at positive shifts only.
**None of these ten radicands needs to depend on the shift**
once the precision has been fixed. For a single shift one can
still use the [price filter](../inverse/roots.md) to skip lengths.

It remains to find the left endpoint
$1+F_c(S_c(M)^-)$. Use the same $\bar s_d$ to approximate the
winning price $t$. Each term in the winning sum is a positive
rational multiple of a product or quotient of at most three $s_i$.
For example a reciprocal entry is $(1-c)s_d/(d-1-c)$ and the
triangular correction uses $s_i s_j/s_l$. The exceptional short
lists are absent for $k\ge64$. Thus (1) still holds for the products
$t s_d$. Use the same comparisons with **strict** floors, including
when the approximate floor itself is exact.

For clarity, if $t\sqrt b=(\sqrt A+\sqrt B)/\sqrt E$, then
```math
 V_d^2=\frac{(d-c)(A+B+2\sqrt{AB})}{bE}.
```
Comparison to a rational square takes just one further squaring
after checking the sign. Compare other candidate prices strictly by
[the two-squaring test](../inverse/compact.md#6-how-often-must-the-corrections-be-tried).
This gives the left endpoint with no more roots.

## 4. Arbitrarily many shifts, even with unbounded denominators

For any finite set of shifts use a common $D$ in Section 2. To
cover **all** shifts at once, we prove a small interval on which the
entire ordering of inverse prices in one triangular row is fixed.
The following deliberately conservative choice suffices:
```math
 \eta=2^{-160}K^{-8},\qquad D=2^{16}K/\eta .
```
For $0\lt c\le\eta$ the sets of candidate indices for **every**
target of the row are unchanged. Use the full list, before applying
any price filter. Its length choices do not depend on the positive
shift and every cutoff is fixed here. Each price can be written
$(\sqrt P+\sqrt Q)/\sqrt E$ with integer polynomials in $c$.
For the sum of absolute coefficients $\|\cdot\|$,
```math
 \|P\|,\|Q\|\le 2^{20}K^2,\qquad \|E\|\le 2^{16}.
```
For example, take the [integer price formulas](../inverse/compact.py)
with $b=1,a=c$. Every factor $i-c$ has norm at most 8. The
indices and counts are at most $4K$. In a reciprocal numerator
the norm before squaring is at most $(8K+1)8+3\cdot2\cdot8$.
In the triangular correction the first radicand has at most four
linear factors times a squared count, and the other is the square
of a sum of four products of two factors. Equal, digit, stable
and mixed prices directly satisfy the same bounds.

Compare any two prices, even at different targets in the row.
Write
```math
 A=(P_1+Q_1)E_2-(P_2+Q_2)E_1,\quad
 U=P_1Q_1 E_2^2,\quad V=P_2Q_2 E_1^2.
```
Their norms are bounded by $2^{38}K^2,2^{72}K^4,2^{72}K^4$.
Interchange the two prices if $A\lt0$. The remaining sign
tests are $B=4(V-U)-A^2$ and $16A^2U-B^2$, of norms at most
$2^{77}K^4$ and $2^{156}K^8$. For each such polynomial either it
vanishes identically or, after factoring out a power of $c$, the
constant term has absolute value at least one and the remaining
terms have sum of absolute values less than one on $(0,\eta]$.
This proves the assertion, including ties.

For a smaller positive shift, use $\eta$ **only to determine the
endpoints and the winning expression**. Evaluate that expression
at the requested shift. Treat zero separately. Thus the same
ten integer roots work throughout $[0,1)$. For $M\le X$ one may
replace $K$ by $2X+2$ in choosing $D$. Then the four constants
are shared across all targets, leaving at most six roots per
target. The precision still uses only $O(\log(2X))$ bits.

## 5. Reproducing the four-root calculation

Run from [inverse](../inverse/README.md). This example covers the
range $k\ge64,\ kc\lt8$ with rational $t$. The integer `w` passed
to the existing scan can be any integer in the cell giving the
correct $p,W$. The larger of the two lower thresholds is still
at most the true $dbV_d$, so it gives both floors.

~~~python
from fractions import Fraction as F
from math import isqrt
import compact as cp

def four(t, c=0):
    t, c = F(t), F(c)
    a, b = c.numerator, c.denominator
    assert 0 <= c < F(1,8) and t >= 0
    D = (1 << 16)*b*(2+int(t*t))
    r = {d:F(isqrt(D*D*d), D) for d in (2,3,5,7)}
    r.update({1:F(1), 6:r[2]*r[3]})
    def approx(d):
        x = c/d
        return t*r[d]*(1-x+x*x/8)/(1-x/2)

    def column(d):
        v, v2 = approx(d), t*t*(d-c)
        def read(base, step):
            h = (v-base)//step
            def ok(q):
                y = base+q*step
                return y <= 0 or y*y <= v2
            return h + ok(h+1) - (not ok(h))
        p = read(0,(d-c)/d)
        w = p*(d*b-a)
        if a and d > 1:
            W = read((1-c)*(p+1),c)
            w = max(w,d*((b-a)*(p+1)+a*W))
        return d,w
    k = column(1)[1]//(b-a)
    assert k >= 64 and k*c < 8
    U,V = b*t.numerator**2,t.denominator**2
    def fits(x):
        y = U*x.D-V*(x.L+x.R)
        return y >= 0 and y*y >= 4*x.L*x.R*V*V
    return cp._scan(a,b,k,map(column,cp.ROWS),fits,True)

for t,c in [(66,0), (F(1011,5),F(1,65)), (10**40,F(1,10**100))]:
    assert four(t,c) == cp.scores(t,c)
~~~
