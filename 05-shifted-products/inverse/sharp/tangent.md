# Each pair of tangent lines brackets a switch

For most targets a straight-line calculation gives disjoint
rational intervals around every switch of the exact minimum.
The trick is to take the tangent of the **squared original sum**.
The remainder has one sign and a simple closed form.

Write $M=C(k)+j$ with $C(k)=\binom k2$, $1\le j\le k$.
Start with the [prepared rows](../prepare.md). Suppose $k\ge64$,
$j\ge3$ and no [short correction](../compact.md#2-one-index-below)
is needed among the scanned indices. A sufficient test is
$M\gt H_i(p_i-1)+3$ for every scanned digit row $i\le6$.
Include the pure price as $p_1=n_1=k+1$.

**Theorem.** For these inputs the following test of successive
crossings either returns the exact whole function with a rational
isolating interval for each change, or requests the
[calculation in winning order](../queries.md#follow-the-winners-in-order).
The latter is needed on at most $O(\sqrt X)$ targets through $X$,
counting also the targets excluded in the preceding paragraph.
For every sufficiently large target using the test, each interval
has length $O(k^{-3})$ in the original shift $c$.

The implementation is in [curves.py](../curves.py).
In particular this is an exact method even if two nearby switches
would print as the same decimal number.

## 1. An exact tangent remainder

Let $n_i$ be the greatest qualifying length in row $i$. Set
$v_i=p_i/i,\ \rho_i=n_i-v_i$. For the square of its cost put
```math
 \begin{aligned}
 U_i(c)&=\frac{(p_i-cn_i)^2}{i-c}
       =A_i-cB_i+R_i(c),\\
 A_i&=i v_i^2,\qquad B_i=v_i(2n_i-v_i),\qquad
 R_i(c)=\frac{c^2\rho_i^2}{i-c}.
 \end{aligned}                                                  \tag{1}
```
The pure price has zero remainder. No nonpure price is needed
after $c=4/k$ by [stability](../nearcritical/line-ties.md).
Throughout $0\lt c\le4/k$, $0\le\rho_i\le4\sqrt k$ by the
[length bound](../roots.md#2-no-lengths-until-the-squared-prices-are-close).
For $i\ge2$ it follows that
```math
 0\le R_i(c)\lt40c,\qquad
 0\le R_i'(c)=\frac{\rho_i^2 c(2i-c)}{(i-c)^2}\lt80 .
```
The worst upper bounds use $i=2$, $kc=4$ and $c\le1/16$.

Consider a larger label $d$ and a smaller one $e$. Put
$N=A_e-A_d$, $V=B_e-B_d$. If $V\gt80$, the difference
$U_d-U_e$ increases strictly. Thus $N\le0$ excludes $d$
from this comparison. For $N\gt0$ any crossing in range lies in
```math
 \boxed{\quad \frac N{V+40}\lt c_{de}\lt\frac N{V-40} .\quad}   \tag{2}
```
Indeed $U_d-U_e=-N+cV+R_d-R_e$, and the difference of
remainders has absolute value less than $40c$. If the upper
end is below $4/k$ a crossing is guaranteed. Otherwise test
the sign at $4/k$ and shorten the interval there when positive.
A nonpositive value means the new label stays cheaper throughout
the open range. The polynomial is obtained by clearing positive
denominators in (1), of degree at most three, or two against
the pure price. It has a simple root whenever used.

Uniformly $p_i=\sqrt i\,k+O(1)$, so $N=O(k)$ and
$V=k^2(1/e-1/d)+O(k^{3/2})$. This proves the claimed width.
Notice that the intersection of the two tangent lines is itself
accurate to $O(k^{-3})$, even though a first-order limiting
approximation can have a much larger error.

## 2. Constructing the whole path

Keep the current winning prices in reverse time order, starting
with label 1. Insert the prepared digit prices in order of
increasing label. Compare the new label $d$ with the current first
winner $e$ using (2).

1. If $V\le80$ request the general calculation. Otherwise a loss
   at zero discards $d$ permanently.
2. If $d$ wins at zero and crosses $e$ before $e$ leaves, prepend
   $d$ and that crossing. If $e$ never leaves, compare up to $4/k$.
3. If $d$ stays cheaper throughout the winning interval of $e$,
   remove $e$ and repeat. In a coincident crossing use the
   general calculation. Root intervals that overlap are ordered
   by the [exact polynomial comparison](../queries.md#how-the-switches-are-found).

Each removal is final since the removed price was already beaten
by an older price everywhere outside its interval. In Step 2 the
new label stays more expensive than $e$ after crossing, hence
cannot affect any later interval. The pure price cannot disappear
since it wins at $4/k$. This proves correctness by induction.
The number of pair comparisons is at most twice the number of
inserted digit labels, including discarded candidates.

For large $k$ every possible rate gap exceeds 80. The
[three-row theorem](row-ties.md) excludes coincident crossings,
even among prices above the lower envelope. For the rows being
compared the prices here are exactly the selected digit prices,
since the correction test excluded the other choices. Thus only
the two bottom targets and the short correction positions can
force the general calculation for large $k$. There are $O(1)$ of
these per triangular row. This proves the count.

## 3. Comparing with full polynomial subdivision

Run from [inverse](../README.md). The comparison checks equality
of algebraic roots by their polynomials, including when the two
methods choose quite different rational intervals.

~~~python
from curves import _tangent_pieces, _subdivide

for M in (484416, 2940013377868499602, 10**48+37):
    result = _tangent_pieces(M)
    assert result is not None
    prices, cuts = result
    old, roots = _subdivide(M)
    assert prices == old and len(cuts) == len(roots)
    assert all(x.order(y)==0 for x,y in zip(cuts,roots))
~~~
