# Exact search for the last two-value witness

Let $q^2=(2-c)/(1-c)$, $C(k)=k(k-1)/2$ and $`0<c\le1/10`$.
Write $J(c)$ for the largest integer $k\ge0$ with nonnegative integers $n,\ell$ satisfying
```math
n(n+\ell-1)\ge C(k)+3,\qquad nq+\ell/q\lt k+1. \tag{1}
```
The vector has $n$ copies of $q$ and $\ell$ of $1/q$.
[The script](pair_witness.py) finds $J(c)$, or the last witness in a given
closed integer interval. It also finds the full parameter interval on which
$J$ takes its current value. For rational input all decisions use integer
arithmetic, including the comparison of quadratic roots. Neither search
requires a theorem about unrestricted optimizers.

## One pair per row

Put $D=2k(k-1)+12$. Multiplying the cost by $\sqrt{2-c}$ gives
```math
\frac{n}{\sqrt{1-c}}+(n+\ell-1)\sqrt{1-c}+\sqrt{1-c}
\ \ge\ \sqrt D+\sqrt{1-c}.
```
This excludes $k=0$. Since $`\sqrt D>(2k-1)/\sqrt2`$, feasibility implies
```math
kc\lt (\sqrt2+\sqrt{2-c})(\sqrt{2-c}+1/\sqrt2-\sqrt{1-c})\lt 4.
```

Set $d=\ell-1$, $w=2n+d$ and $\beta=c/(2-c)$. The two tests in (1) become
```math
w^2-d^2\ge D,\qquad w-\beta d\lt W(k,c):=2(k+1)/q-2/q^2.
```
Take $w_0=\lceil\sqrt D\rceil$ and the greatest $`d_0\le\sqrt{w_0^2-D}`$
of the same parity as $w_0$. It is nonnegative since $4\mid D$.
At fixed $w_0$ this choice minimizes cost. For $w=w_0+t$, $t\ge1$,
```math
d-d_0\lt \sqrt{2w_0t+t^2}+2\le t(\sqrt{2w_0+1}+2).
```
Here $w_0\le7/c$ by the cutoff above, so
$`\beta(\sqrt{2w_0+1}+2)<1`$. Every larger $w$ costs strictly more.
Thus only $`(n,\ell)=((w_0-d_0)/2,d_0+1)`$ needs testing. For $c=p/r$,
$s=r-p$, $m=2r-p$, the exact test is
```math
(mn+s\ell)^2\lt ms(k+1)^2.
```

## Skipping empty intervals

For the largest row $h$ still under consideration set
$`d_*=\lfloor\sqrt{2w_0(h)-1}\rfloor`$, an upper bound for $d_0$.
Take $M=m^2$, $v=\lfloor M/\sqrt2\rfloor$, $u=\lfloor 2M/q\rfloor+1$
and $`b=u+m(pd_*-2s)`$. Every successful row has
```math
v(2k-1)/M\lt w_0\le(uk+b)/M. \tag{2}
```
The left slope is larger since $`2v-u>M(\sqrt2-2/q)-3>0`$.
After clipping to rows where the two lines are ordered, `last`
returns the greatest integer abscissa admitting an integer ordinate in (2).
If the exact test fails, search again strictly below that row.

Here is the invariant of `last`. On an integer interval $`[a,b]`$ use lines
$L=(Ax+B)/M$, $U=(Cx+D)/N$ with $L\le U$ and $`A/M>C/N\ge0`$.
The vertical section is $`(L,U]`$ or $`[L,U)`$, encoded by $e=0,1$.
Its integer ordinates are strictly above
$\lfloor(Ax+B-e)/M\rfloor$ and at most $\lfloor(Cx+D-e)/N\rfloor$.

Subtract $\lfloor A/M\rfloor x$ from both lines, an integer translation.
If $b$ fails, the two adjusted floors there agree at $z$.

* If the upper slope is negative, moving left expands the section.
  Its first integer must be $z$ or $z+1$. Solve the two linear tests and
  take the larger abscissa.
* Otherwise the possible ordinates run from the adjusted lower floor at
  $a$ plus one through $z$. For each such $y$, the greatest integer $x$
  allowed by the lower line lies in $`[a,b-1]`$ and is nondecreasing in $y$.
  A constant upper line therefore allows $y=z$ if the range is nonempty.
  For positive upper slope, invert and exchange the lines, reversing
  the open side. The inverse lines are ordered because $L^{-1}(y)$
  lies in $`[a,b]`$ and $U\ge L$ there. Recurse on $y$, then recover the
  greatest admissible $x$ at the winning $y$.

Each inversion performs a Euclidean division on both slopes. A call uses
$O(\log r)$ integer operations.

## The two endpoints

The row $(k,n,\ell)=(23,16,1)$ works up to $c=1/10$. For $k\ge23$,
$w_0\ge32$ and $`2d_0+1<w_0`$, so $`\ell<2n`$. Its chosen pair has cost
strictly increasing with $q\ge\sqrt2$. Once feasible at any positive
shift, this row works precisely below the endpoint
```math
Q_k=\frac{k+1+\sqrt{(k+1)^2-4n\ell}}{2n},\qquad
t_k=\frac{Q_k^2-2}{Q_k^2-1}
```
within the search domain. Indeed the chosen pair is independent of $c$,
and any feasible row must pass the single-pair test.

Let $K=J(c)$, $H=\lfloor1/\sqrt c\rfloor$. Try
$a=cH/(H+2^i)$ for $i=0,1,\ldots$ until some row $`j>K`$ works at $a$.
This terminates since at $c=0$ the cost is
$(w_0+1)/\sqrt2\le k-1/2+\sqrt2+O(1/k)$, strictly below $k+1$
for all large $k$. List all such rows at $a$ by repeated interval searches.
Then the plateau is exactly
```math
\boxed{\ [\max_{j\gt K\ \mathrm{working\ at}\ a} t_j,\ t_K)\ \cap\ (0,1/10]\ }.
```
Any higher row working above $a$ also works at $a$. At a root the strict
budget fails, giving the indicated half-open interval. To compare roots,
test the quadratic for one pair at the other pair's $Q$. Its sign reduces
to that of $B+A\sqrt D$ with integer coefficients, resolved by signs and
one squared comparison. Decimal output is for orientation only.

## Search cost near the last row

Put $L=6-2\sqrt2$. Independently of any unrestricted result,
$J(c)=L/c+O(c^{-1/2})$. The upper bound follows from the cutoff.
For the lower bound, write $G=(2k-1)/\sqrt2$. Near $L/c$,
```math
\sqrt D=G+O(c),\qquad W-G=(L-ck)/(2\sqrt2)+O(c).
```
In a block of $N=\lceil c^{-1/2}\rceil$ rows, $G\bmod1$ has gaps at most
$9/N$. Indeed choose the last $x+y\sqrt2=(1+\sqrt2)^j$ with $y\le N$.
Then $`y>N/3`$, $\gcd(x,y)=1$, $`|\sqrt2-x/y|<1/y^2`$, and the first
$y$ points lie within $1/y$ of a translated grid of spacing $1/y$.
In a block starting at $\lfloor L/c-100N\rfloor$, some row has an integer
between $G+10/N$ and $G+20/N$. For small $c$ this integer lies strictly
between $\sqrt D$ and $W$, proving feasibility.

Thus only boundedly many doublings are needed, since each trial shifts
$L/c$ by $L2^i/(Hc)$. In (2) the line roundings cost $O(k/M)=O(c)$,
and $`\beta d_*=O(\sqrt c)`$. The right cutoff of (2) is therefore at
most $L/c+O(c^{-1/2})$. Above the winning row, (2) lies within
$O(\sqrt c)$ of $G$. Two candidate rows separated by $h$ therefore have
$`\|h\sqrt2\|=O(\sqrt c)`$, where the norm denotes distance to an integer.
The identity $`|2h^2-j^2|\ge1`$ gives $`\|h\sqrt2\|\ge1/(4h)`$.
So only boundedly many candidates occur. The full search and the plateau
search each take $O(\log r)$ integer operations as $c\downarrow0$.

## Relation to stabilization

[The two-point tail bound](../maxgain/two-point-bound.md) gives
$k_0(c)\ge J(c)+1$. For the reverse inequality **for all sufficiently
small $c$**, use [the critical window theorem](../stability/stability-window.md),
equation (1). Since $cJ(c)\to L$, at any $k\ge J(c)$ a strict failure
must be achieved by a pair construction. For even one point above $C(k)$,
the cost bound with $D$ replaced by $2k(k-1)+4$ gives
```math
u\ge\frac{(\sqrt2-\sqrt{2-c})k+\sqrt{1-c}-1/\sqrt2}{\sqrt{2-c}}
\ge1-o(1).
```
Four copies of $\sqrt{5+4c/(1-c)}$ already add two points at a budget
offset tending to $`4\sqrt5-8<1`$. Hence a strict failure here needs at
least three extra points, precisely (1). Thus eventually $k_0(c)=J(c)+1$.
For a numerical threshold, the [effective strip proof](../two-value-cutoff.md)
now shows that $c\le1/65$ and $c(J(c)+1)\ge3.07$ are sufficient.
The [lower bounds for the last witness](pair-lower-bounds.md) establish
this test throughout $`0<c\le1/994`$.

The option `--start` reports a single $k_0$ when proved, and inclusive
bounds otherwise. It compares the witness with the
[sharp uniform bound](../nearcritical/sharp-uniform-bound.md) or the
[refined bound](../nearcritical/refined-bound.md). For $`1/10<c<1/5`$
the lower bound 12 follows by [monotonicity](../sharp/monotone-start.md)
from $k_0(1/5)=12$. For $c\ge1/5$ the option uses the
[exact finite table](../nearcritical/finite-window.md). The basic and
plateau modes continue to refer to $J$ alone.

## Reproduction

From this directory run

```text
python -B pair_witness.py 1e-12 1 4000000000000
python -B pair_witness.py 1e-12 3171572242709 4000000000000
python -B pair_witness.py --plateau 1/100
python -B pair_witness.py --start 1e-12
python -B pair_witness.py --start 1/65
```

The first search gives $(3171572242708,2242640239149,1386)$.
The second finds no witness. The last two commands give the exact
indices $3171572242709$ and $203$, respectively.
The third gives $J(1/100)=301$, with plateau
$`[t_{313},t_{301})`$ defined by
```math
Q_{313}=(314+\sqrt{92492})/436,\qquad
Q_{301}=(302+\sqrt{87828})/422.
```
