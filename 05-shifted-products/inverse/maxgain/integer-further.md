# The integer branch from row 200

Use the notation of [integer-refined](integer-refined.md). In particular
$C(k)=k(k-1)/2$, $Q=Q_4$, $\delta=c/(1-c)$,
$\ell(v)=v-f(v)$, $T=k+u$ and $B$ is the actual score.

**Theorem.** Let $k\ge200$ and $`0<ck\le4`$. In any minimum-sum list
scoring at least $C(k)+j$, $1\le j\le k$, suppose the mass $W$
outside $`[1,4/3]\cup[Q,Q_5)`$ is at most $0.24k$. Then the list
is one of the following, up to order and zeros.

* A [stable list](../stable-formula.md), using every tail
  attaining the least price for the requested jump. In particular the first jump
  now also allows the pair of $Q_2$'s with $k-2$ ones where it
  wins or ties. For $j\ge3$ use $k+1$ ones.
* The [row 4 list](integer-upgrade.md), possible only for $j\le2$
  and $`ck<2`$.

As before, optimality of a given candidate is equivalent to its
price being $T$. No exact hit on the target is required.

## 1. How many narrow entries are needed

Write $X,Y$ for the two broad masses. Let $m,q$ count the narrow
groups $`G_1,G_2`$ in $`[1,1+\delta]`$, $`[Q,2+2\delta]`$. Let $n$
count the exact ones, $R$ be the mass inside the broad intervals
but outside the narrow ones, and $`D=T^2-2B<3k`$. We have
$`0<u\le1`$, $c\le0.02$, $`Q<2.016`$ and $`Q_5<2.255`$.

For broad entries $`x_i=s_i+v_i`$ of labels $s_i=1,2$ write
$`A_*=\sum s_i`$, $`U_*=\sum v_i`$. All broad products score at most
the label products, using $`(4/3)Q_5<a_3`$ for mixed pairs.
Thus $`A_*\ge3(T-W)/4\ge0.57k`$ and
$`D\ge A_*+2A_*U_*`$. First $`U_*<2.14`$, then
$`A_*=T-W-U_*>0.749k`$ and $`U_*<1.52`$.
The [tight-edge comparison](integer-refined.md#3-moving-from-broad-intervals-to-narrow-ones)
therefore gives
```math
8hR^2\lt (2k+W-Y)^2,\qquad h=\min(q+n/2,0.27k).
```
Indeed its proof uses $`2x_i/s_i\le8/3`$, no tight edge from
the $R$ group to the broad intervals, and $`A_*-1\ge8h/3`$,
all still valid here.

The $R$ group consumes exactly $R$ of the outside multiplier mass.
The nonunits in $G_1$ can use only $G_2$ and the remaining $W-R$.
Hence $n\ge T-2W-4(1+\delta)q$ and $h\ge0.127k$.
If $q/k\ge b$, we obtain
```math
\frac{m+2q}{k}\ge(1-c)\frac{T-W-R}{k}\gt
0.98\left(0.76-\frac{2.24-2b}
{\sqrt{1600\min(0.27,\max(0.127,b))}}\right),
```
using $Y\ge2q$. The following lower bounds follow by squaring.

| $b$ | $0$ | $0.18$ | $0.27$ | $0.32$ |
|---|---:|---:|---:|---:|
| $(m+2q)/k$ | $0.590$ | $0.636$ | $0.664$ | $0.669$ |

If $`2m+3q<k`$ then $`q>2(m+2q)-k`$. The table successively
gives $`q/k>0.18,0.27,0.32,1/3`$, a contradiction. Thus
```math
            2m+3q\ge k,\qquad m\le4\ \Longrightarrow\ q\gt 0.324k .
\tag{1}
```
For the implication use $q\ge(k-8)/3\ge0.32k$ and the last column.

We also need $`q>0.06k`$. Put $a=\sum f(y_i)$ and $E=T-a$
on the whole list. At $a\ge k$ the
[closed endpoint argument](all-integer.md#1-left-limits-and-the-endpoint-of-the-tail-bound)
and the two stable jump theorems already give the conclusion.
Both jumps are strictly below $k+1$ for $c\le0.02$.
Assume $a\le k-1$. Sampling off the ones gives
$B-C(k)\le k-n(k+1-a)$. If $q\le0.06k$ then
$`1/4<p=n/k<1/2`$ and hence $1+u\le E\le3$.

Combine the $R$ group with the nonunits of $G_1$ into a set
of mass $`Z\ge T-n-W-2(1+\delta)q>(0.637-p)k`$.
No member touches this set or the exact ones tightly. For $x_i$ in
this set and each tight neighbor $y$ we have
$1\le2\ell(y)+v_i y$, since $`x_i y=a_b`$ implies $`s_i f(y)<b`$.
For the tight-edge weights $\lambda_{iy}$ from the set,
```math
\begin{aligned}
 \sum \lambda_{iy}/y&\le 2E+\sum x_i v_i\lt 9.43,\\
 \sum \lambda_{iy}y&\le D-n-2nE-Z\lt (2.363-4p)k .
\end{aligned}
```
The first uses $`2.255U_*<3.43`$. The second keeps the diagonals
off the set and the exact ones after subtracting losses against
the ones, and uses $`D<(1+2u)k`$. By Cauchy–Schwarz this would
require $`200(0.637-p)^2<9.43(2.363-4p)`$, impossible up through
$p=1/2$. This proves $`q>0.06k`$.

## 2. Paying for the outside adjustments

Use the outside labels of [integer-refined, Sections 1–2](integer-refined.md).
Off the narrow groups put
```math
b_i=\lfloor y_i+c\rfloor,\quad
z_i=\max(y_i,b_i,\lfloor2y_i+c\rfloor/2),\quad
L=\sum(z_i-y_i),\quad A=\sum b_i.
```
On $G_s$ put $U_s=\sum(x-s)$ and $`U=U_1+U_2`$. We claim
```math
U\gt L+3.6\delta . \tag{2}
```
Give each adjusted entry $`z_i>y_i`$ weight one for integral $z_i$
and half otherwise, with total weight $N$. The previous
pair-loss bound gives
```math
(1-c^2)N^2-2cNV\le D-m-4q\lt 2.5k,
```
where $V$ is the mass off both narrow groups. Here $`V<k/2+1`$
and $m+4q\ge k/2$ by (1). Thus $`N<0.13k`$ by substitution.

For $`e=z_i-y_i>0`$ and $x=s+v\in G_s$, if the score equals
$s z_i$, then $s z_i$ is integral, $s e\le c$ and
```math
v y_i\ge s e+(s z_i-1)\delta\ge s^2 z_i e.
```
Thus $e\le v/s^2$. Otherwise $`e\le1.03\delta\,\ell(xy_i)`$.
Indeed the loss is at least $1-2c$ for integral $s z_i$ and
at least $(1-c)/2$ in the half-integral case, where $e\le c/2$.
Only integral $z_i$ can give equality of score to $s z_i$ on $G_1$.
Summing yields
```math
(m+q)L\le NU_1+NU_2/2+1.03\delta(D-m-4q)/2 .
```
By (1), $m+q\ge k/3$ and $3k-m-4q\le5(m+q)$.
Consequently $`L\le0.4U_1+0.2U_2+2.575\delta`$.
Since $`U_2\ge q(Q-2)>0.746q\delta`$ and $`q>0.06k`$, this proves (2).

## 3. The ordinary five-point bound

In the [ordinary comparison](integer-upgrade.md#2-the-ordinary-comparison-at-main-entry-two)
with main entry two, odd integer-part sum and total error below
one, we can replace the coarse bound $\Delta\le10$ by
$\Delta\le5$. Assume $\Delta\ge6$ and reduce there. Its coarse
inequality for $8\Delta+3\ge51$ implies that the largest integer
part is at most eleven, since $50+m(12-m)\le50$ for $m\ge12$.
It gives $n_2\le5$, $n_4\le2$ and excludes either $n_3$ or $n_5$
reaching 18. The same multiplicity bound for even class six
gives $`n_6<12/2+1/8`$.

Use the [ordinary integer check](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
at $R=1$ with these two changes in the functions. In the
calculation of the bound after fixing $`n_0,\ldots,n_5`$, add
the class-three correction from the coarse inequality, just
after the class-five correction.

~~~python
b += 6*s*r*max(0,n[3]-4)
~~~

In the recursion for $x\ge6$, the coefficient of class six
vanishes. Replace the assignment to the initial limit by

~~~python
limit = cap(6,4,2) if x == 6 else (bound-target)//(-A(x))
~~~

The pair tests still use strict total error below $R=1$.
This loop checks 4304 multiplicity vectors and leaves none.

~~~python
V = list(vectors(4,6,1000))
assert len(V) == 4304
assert not any(possible(w,4,6,1000,32) for w in V)
~~~

## 4. Returning to the shifted optimum

Apply the [outside parity argument](integer-refined.md#2-using-the-parity-of-the-outside-labels)
with $r=k-m-2q-A$ and $`\sigma=\sum(\lfloor2z_i\rfloor-2b_i)`$.
As there, $r\ge0$ and $\sigma\le2r+1$.

* At $r=0$ the ordinary tail has gain at least $j$ with error
  $u-U+L$. The first and second ordinary minima increase by at
  most $3.6\delta$ on passing to the shifted witnesses with
  offsets $(13+10\delta)/\sqrt{5+4\delta}-5$ and
  $4\sqrt{5+4\delta}-8$, by differentiation. Thus (2) gives
  a strictly cheaper witness. If the displayed second offset reaches
  one, (2) already contradicts $u\le1$ on that branch.
* For $r\ge1$ and $\sigma\le2r$ the previous bound gives
  $B-C(k)\le A+r-rm-q=k-(r+1)m-3q\le0$ by (1).
* For $\sigma=2r+1$ the outside ordinary coordinates $2z_i$
  give $B-C(k)\le5-rm$ by Section 3. Thus $m\le4$ and
  $`q>0.324k`$.

In the last case append the $m$ twos and $q$ fours in the ordinary
comparison. The integer-part sum is $2k+1$ and the error is below
one. There are more than five exact copies of $Q$ by
$`2q-T/Q>5`$. As in the parity argument, every entry outside $G_2$
must attain its ordinary bound against every exact copy. Otherwise
the ordinary gain would exceed five. Hence all $q$ copies are
exact by minimality.

Now use the coordinates of
[the exact block proof](integer-upgrade.md).
The outside labels $`b'_i=f(Qy_i)`$ off $G_2$ are as in the last
ordinary comparison. At most seven labels equal one, since
merging four disjoint pairs of them adds at least six points.
Use $4$ on $G_2$ and $`\max(2y_i,b'_i)`$ elsewhere. Writing
$d=Q-2$, the total excess above the assigned parts is
```math
F\le2u-1-d(2q-7/Q)\lt 2u-1-0.63kd .
```
Only labels one can require upward adjustment, each by at most
$d/Q$. Thus $`F<1`$ and the assigned parts are the integer parts.

In fact $`F<0.90`$. Otherwise $`kd<0.1/0.63`$. By the strictly
cheaper row 2 comparison $`B>T^2/Q_2^2-2T/Q_2`$, whereas
$B\le C(k)+5$. Using $`2\sqrt2 u-u^2<2`$ and
$\delta/(2+\delta)\le2d/3$ gives
```math
F\lt 2\sqrt2-2+12/k+
\left(\tfrac23(1+1/k)^2-0.63\right)kd\lt 0.90 .
```
The previous ordinary cutoffs now give $j\le2$. Comparing with
the row 4 offer as in the exact block proof,
```math
F\lt \min(1-0.63kd,\ j/3+0.37kd)
\le 1-0.63(1-j/3).
```
These strict bounds suffice for the earlier $0.58,0.80$ tests.
The same reverse reductions give $F\ge j/3$, so $`ck<2`$ by
$\delta=d(Q+2)/3$, and force the stated row 4 list, including
at equality of prices.
