# Can a shift produce four exact scores twice?

Call a plateau with [four different exact scores](four-hits.md)
a four-score plateau. Fix a positive shift $c$.

**Theorem.** A four-score plateau forces the degree of $c$ over
$\mathbb Q$ to be **two or three**. A cubic shift works at most
once. A quadratic shift works at most twice. When there are two,
their minimum sums have ratio **6 to 5**. Infinitely many different
shifts work twice, by the [frequency formula](four-hits-density.md#3-two-plateaus-at-one-shift).

The first repeated shift is the smaller root of
```math
 47-563124c+93852c^2=0,\qquad c=0.0000834641283225378\ldots .
```
Here are the two plateaus. All sums in the fourth column use
the **same** shift.

| First target | Last target | Offsets hit | Minimum sum |
|---:|---:|:---|:---|
| 1,409,043 | 1,410,360 | 0, 1, 2, 1317 | $1680\sqrt{1-c}$ |
| 2,029,515 | 2,031,120 | 0, 1, 3, 1605 | $2016\sqrt{1-c}$ |

## 1. The polynomial seen from the two rows

Use the [three rows and notation](four-hits.md#1-three-ways-to-get-the-first-three-scores)
$d,U,j,R,p,n,W$. Write $q,m$ for the index and length of the
lower row. Include the pure row by setting $e=1$, $q=m=k+1$.
Put $V=em-q$, $f=d-e$. At the switch
```math
 t=\sqrt{\frac{d-c}{e-c}}=\frac{p-cn}{q-cm},
 \qquad c=\frac{et^2-d}{t^2-1}.
```
The two numbers generate the same field. Substitution gives
```math
 F(t)=-Vt^3+(W-fn)t^2+(V+fm)t-W=0.                         \tag{1}
```
Here $W$ is 25 or 30. Also $k\ge175$ and $kc\lt1.91$ by the
[moving boundary](../nearcritical/line-ties.md).

For a pure lower row this reduces to
```math
 (p-n)t^2-(d-1)m t+W=0.
```
No rational $t$ is possible. The reduced numerator would divide
$W$. Among such fractions above $\sqrt d$ the smallest is $5/2$
at $d=6$ or $30/11$ at $d=7$, by checking the divisors.
Both give $c\gt1.91/175$. The other root is positive and less
than $W/(p-n)\le30/(5\cdot71)\lt1/10$. Its image lies strictly
between $d$ and $d+1$. Thus the conjugate of $c$ identifies $d$.

For an integer lower row we prove
```math
 V\gt0,\qquad F(1/3)\gt0,\qquad F(-3)\lt0,\qquad
 F\text{ irreducible over }\mathbb Q.                         \tag{2}
```
Consequently one further root lies in $(0,1/3)$ and the last
below $-3$. Their images under the displayed substitution lie
in $(d,d+f/8)$ and $(e-f/8,e)$ respectively. Since
$2\le e\lt d\le7$, the two conjugates greater than one recover
$d$ and $e$ uniquely.

## 2. Proof of (2)

First take $k\ge2\,000\,000$. As in the
[record argument](first-records.md#3-why-a-shift-cannot-be-reused),
```math
 .37k\lt n\lt .42k,\qquad m\gt .40k,\qquad
 13\le V=(e-1)u\le12\sqrt k.
```
Indeed $p=dR+U$ with
$(2p-d)^2=8dM+(2U-d)^2+8dj$. Also $q/\sqrt e\gt p/\sqrt d$,
$m\ge q/e$, and the [length bound](switch-thousand.md#1-bounds-for-the-integer-and-fixed-tests)
gives $u\le e+\sqrt{2(\sqrt e(k+1)+e+1)+6e}$. Use $u\ge13$
from [the lower-label bound](../ties.md).

These estimates imply
```math
 F(1/V)=1-W+f(m-n/V)/V+(W-1)/V^2\gt0,\qquad
 (W-fn)/V\lt-W .
```
There is a small positive root below $1/V$ and a root below
$-W$ by the sum of the roots. Along with the actual root $t\gt1$
these give the signs in (2). A rational root in lowest terms
would have absolute numerator at most $W$ and denominator at
most $V$, excluding both further roots. A rational actual root
would imply $c\gt1/W^2$ by substitution, which is impossible.

Here and in Section 3 the remaining verification uses the routine
[finite_cubics](../four_hits.py). Run `python -B four_hits.py`
from [inverse](..). For $175\le k\lt2\,000\,000$ it enumerates
the three higher rows. The high price must beat the pure price
and the ordinary pairs of every smaller label at zero. Thus require
```math
 p^2\lt d(k+1)^2,\qquad
 e p^2\lt d\left(1+\left\lfloor
   \frac{e+\sqrt{8eM-1}}2\right\rfloor\right)^2
 \quad (2\le e\lt d,\ e\ne4).
```
The right side uses a feasible [pair index](../six-pairs.md).
There remain 36,253 rows. For a particular lower label take
$q=I_e(M)$ and the [longest length and greatest score](../compact.md).
Require $dq^2\gt e p^2$ and an excess outside $\{0,1,j\}$.
The selected integer price at a switch must pass these tests.

For all 109,545 potential crossings check the three inequalities
in (2) and the rescaling test below. To exclude rational roots
use the preceding two inequalities at $1/V$ and for the sum of
roots when $k\gt1.91W^2$. If any part of this shortcut fails,
try both signs of every reduced fraction with numerator dividing
$W$ and denominator dividing $V$. Exactly 19 cases require
an envelope check across all these tests. In none of them do the
two indicated prices form the first two pieces, by the exact
[price comparison](../curves.py). This proves (2).

## 3. What proportionality permits

Now $c$ recovers the two labels, hence $t$. Its minimal polynomial
determines (1) up to scale. The coefficients recover
$V/W,n/W,m/W$ and then $p/W,q/W$. A fixed $d,W$ determines $U,j$,
so at most one plateau is possible with this higher row.
Two require $d=6$ and the change from $U=5$ to $U=6$. All four
parameters $p,q,n,m$ must be multiplied by $\gamma=6/5$.

For an integer lower price this would also multiply $u,S$ by
$\gamma$ when $k\ge2\,000\,000$. For the first event
$M=3R^2+2R-2$, for the second $M'=3(\gamma R)^2+3\gamma R-3$.
Subtract the corresponding lower scores $eC(S)+uS=M+\ell$.
The later excess would have to be
```math
 \ell'=\frac{36}{25}\ell+\frac3{25}(eS-6R+1).
```
But $\ell\lt u\lt2.2\sqrt k$ and $eS-6R\lt-.20k$ by
$e\le5$, $q\le\sqrt e(k+1)+e+1$ and $6R\gt\sqrt6\,k-5$.
Thus $\ell'\lt0$. For smaller $k$ the finite test above checks,
when $5\mid p,q,m$, whether the prescribed next target has
the scaled lower index and length and a qualifying fourth score.
This test uses the next target even if it exceeds the finite cutoff.

For the pure row there is no such obstruction. There must be
integers $r,l$ with
```math
 R_i=ir,\qquad p_i=i(6r+1),\qquad n_i=i(r+1),\qquad
 k_i+1=il,\qquad i=5,6.
```
Consequently $l=\lceil(6r+1)/\sqrt6\rceil$, since
$k_i\lt p_i/\sqrt6\lt k_i+1$. The equality of prices becomes
```math
 (6r+1-(r+1)c)^2=l^2(6-c)(1-c).
```
Conversely if both first exits are to the pure row with these
multiplicities, their shifts agree. The unsquared comparison
is identical up to scale and starts with the higher label
strictly cheaper. The routine [first_double](../four_hits.py)
checks $1\le r\le137$ and first finds both at $r=137,l=336$.
The larger left endpoint increases with $r$, proving minimality.
