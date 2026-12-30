# Six integer square roots for the exact maximum

Let $0\le c\lt1$. At a fixed sum $t$ we want
```math
 F_c(t)=\max_{\sum x_i=t}\sum_{i\lt j}\lfloor x_i x_j+c\rfloor
```
with any finite number of nonnegative coordinates. We may use
sum at most $t$ since increasing a coordinate cannot lower the score.

**Theorem.** For rational $c$ and rational $t^2$ the maximum takes
at most **six integer square roots** and a bounded number of rational
operations and comparisons. The same computation gives the maximum
for the [six pairs](../inverse/six-pairs.md). It never needs an
inverse query. The formula below also holds for real $t,c$ using
exact floors and comparisons. For $c=0$ there is a
[three-column version](six-rows.md). With rational $t$ one can
also use [four roots at higher precision](four-roots.md).

[Python implementation](../inverse/compact.py) · [Examples](../reproduce.md#direct-formulas-and-plateaus) · [Inverse formula](../inverse/compact.md)

## 1. Two consecutive indices

Write $s_d=\sqrt{d-c}$, $C(n)=n(n-1)/2$, $k=\lfloor t/s_1\rfloor$.
Start at $C(k)$. For $d=2,3,5,6,7$ put
```math
 p=\lfloor dt/s_d\rfloor,\quad r=p\bmod d,\quad
 H=H_d(p)=\left\lfloor\frac{(2p-d)^2}{8d}\right\rfloor .
```
Take the larger of the following two scores in each row.
Brackets are truth values. All bonuses in this section are zero
unless $5\le d\le k$ and $c\le1/8$.

**At $p$** take $H+[d\ge6]+[r=0]$, subject to the bonus rule.
The score before bonuses uses $\lfloor p/d\rfloor$ copies
of $s_d$ and $r$ copies of $(1-c)/s_d$.

**At $p+1$** skip the test at $c=0$. Otherwise put
```math
\begin{aligned}
 W&=\left\lfloor\frac{t s_d-(1-c)(p+1)}c\right\rfloor,\qquad
 n=\min\left(\left\lfloor\frac{p+1}{d}\right\rfloor,
              \left\lfloor\frac W{d-1}\right\rfloor\right),\\
 u&=p+1-dn,\qquad h=W-(d-1)n.
\end{aligned}
```
Skip if $n\lt0$. Use $d C(n)+nu+\beta$.
Before the bonus this uses $n$ main entries and $u$ small entries.
We have $u\ge1$ and $0\le h\le d-2$.
For $d=5$ use $\beta=[u\ge5,\ h=3]$. For $d=6,7$ use
```math
\boxed{\begin{aligned}
 \beta&=[h\ge\min(u-3,d-5)] &&(u\lt d),\\
 \beta&=[h+[u\le d+1]\ge d-3]+[h+[u\le d+2]\ge d-2]\\
      &\quad+[h=d-2,\ d+2\le u\le10] &&(u\ge d).
\end{aligned}}                                                \tag{1}
```
With all bonuses omitted, the best of these scores and $C(k)$
is precisely the six-pair maximum.

**Example.** Take $c=1/1000$ and $t=(154-30c)/s_6$.
In row 6 the ordinary index is 153. At the next index
$W=124,n=24,u=10,h=4$. Thus
```math
 6C(24)+24\cdot10=1896,\qquad
 \beta=1+1+1,\qquad F_c(t)=1899.
```
This is the [first maximum where three points matter](first-four-values.md).
One optimal list uses 22 copies of $s_6$ and the digits
`22233334`, with digit $i$ denoting $(i-c)/s_6$.

## 2. The same short corrections in both directions

Keep the best score found so far. Only corrections that can
improve it need be evaluated. Use the costs in the
[compact inverse formula](../inverse/compact.md#2-one-index-below).
Here is the complete list of arguments for that formula.

* If $c\le1/8$, take the ordinary index $p$ from Section 1.
  At label 4 instead take $p=2k+1$, so $H_4(p)=C(k)$.
  Use only $d\le k$. Set $M=H_d(p)+g$ and try the reciprocal,
  mixed and triangular corrections of that section, **at this $p$**,
  with $1\le g\le g_{\max}$ as follows.

| Label $d$ | 2 | 3 | 4 | 5 | 6 | 7 |
|:---|---:|---:|---:|---:|---:|---:|
| $g_{\max}$ | $3-(p\bmod2)$ | 2 | 2 | 3 | 2 | 0 |

* Also try [the bottom of the interval](../inverse/compact.md#3-the-bottom-of-an-interval-and-the-short-lists).
  Use the four stable offers with $j=1,2$ at $c\le1/5$, the six
  short lists with the indicated $k$ and the 213-point list
  at $k=21,c\le1/80$. The short lists need only their condition on
  $k$ here. Always omit negative multiplicities.

Take the actual listed score whenever the cost is at most $t$.
The extra lists in this section add at most three points to
their respective baselines. In particular the second bullet
can be skipped as soon as the best score reaches $C(k)+3$.

## 3. One square root per label

Write $c=a/b$ and $U/V=bt^2$ with integer data. Label 1 uses
$k=\lfloor\sqrt{U/(V(b-a))}\rfloor$. For each of the five
other labels compute only
```math
 w_d=\left\lfloor\sqrt{\left\lfloor
       \frac{d^2 U (db-a)}V\right\rfloor}\right\rfloor .
```
This is $\lfloor dbt s_d\rfloor$. It gives both
```math
 p=\left\lfloor w_d/(db-a)\right\rfloor,\qquad
 W=\left\lfloor\frac{\lfloor w_d/d\rfloor-(b-a)(p+1)}a\right\rfloor
 \quad(a\gt0).
```
All the other costs, multiplied by $\sqrt b$, have the form
$(\sqrt L+\sqrt R)/\sqrt D$ with nonnegative integer radicands.
They fit exactly if
```math
 UD-V(L+R)\ge0,\qquad (UD-V(L+R))^2\ge4V^2LR .
```
This proves the operation count for the value. Recovering a
minimum-sum list at this score is a separate optional inverse query.

## 4. Proof of the two indices, including small sums

Every digit $i$ in row $d$ has value $(i-c)/s_d$.
For $c\le1/8$ each pair of digits scores $\lfloor ij/d\rfloor$,
and the same holds throughout $0\le c\lt1$ in rows 2 and 3.
The [fixed-index calculation](../inverse/cert/integer-menu.md)
and its [coverage of all partitions](../inverse/sharp/longest-ties.md)
give the following description. Write the digit sum as $P=dn+u$,
where $n$ is the largest affordable main count in the pair
with that index. A partition of length $N$ has cost $(P-cN)/s_d$.
Its integer parameter $P-N$ is bounded above by
$\lfloor(t s_d-(1-c)P)/c\rfloor$ at positive shift. All-unit
digits are cheapest. The pair uses $(d-1)n$ of that parameter.
These facts give $n,u,h$ above at $P=p+1$. If $n$ is capped
by $\lfloor P/d\rfloor$, then $h\lt(d-1)u/d$ because
$t\lt P s_d/d$. This proves the claimed ranges too.

At $P=p$ every partition fits, since $N\ge P/d$.
For $d=5,6,7$ under the bonus rule $p\ge2d$, by
$t\ge k s_1$ and $k\ge d$. The unrestricted digit maximum
is $H_d(p)+[d\ge6]+[r=0]$ by the same fixed-index calculation.
No smaller index does better since adding a unit digit cannot
lower the digit score. At $P=p+1$, (1) counts exactly the slack
thresholds of that calculation. The short threshold table there
assumes $n\ge2$ or $u\gt10$ in rows 6 and 7. If $n\le1$
and $u\le10$, even the full three-point allowance gives at most
13, below $C(k)\ge15$. A possible overestimate in such a cell
does not affect the maximum.

Here is an all-size argument excluding $P\ge p+2$. If a
partition can reach such an index, the all-unit partition fits,
so we can also take the pair with the largest affordable main
count. With zero bonus a
pair beating $C(k)$ has displacement less than one by the
[pair displacement lemma](../inverse/six-pairs.md#3-moving-by-a-whole-index-is-too-expensive).
With positive bonus we need $d\ge5$. Write
$Q=s_d/s_1$ and $T_0=nQ+u/Q$, where now $n,u,h$ refer to $P$.
Then
```math
 1\le P-dt/s_d\le\frac{c((d-1)u-dh)}{d-c}.
```
Indeed the raw slack is at least its floor $h$.
Thus $(d-1)u-dh\ge8d-1$ and $Q^2-d\ge d/(u-1)$.
Already $u\ge d$. A positive bonus in the integer menu
requires $h\ge3$ in row 5 and $h\ge d-4$ in rows 6 and 7.
Even the short cells with $n\le1$ satisfy these implications
by the full word table. Consequently $u\ge12$.

Put $q=\sqrt{(8d-1)/7}\ge Q$ and $B_0=dC(n)+nu$.
Completing the square in $n$ yields
```math
\begin{aligned}
 T_0^2-3T_0-2B_0
 &= (Q^2-d)n^2+(d-3Q)n+u^2/Q^2-3u/Q\\
 &\ge u^2/q^2-3u/q-(3q-d)^2(u-1)/(4d)\gt4 .
\end{aligned}
```
The last expression is increasing for $u\ge12$ and at 12
exceeds $8.2,6.1,4.7$ respectively. Hence
$C(k)\ge C(T_0-1)\gt B_0+3$, excluding this index.
At $c=0$ only indices through $p$ are affordable.
This proves Section 1 for all digit candidates needed by
the [inverse theorem](../inverse/compact.md).

## 5. Why no other correction index is needed

Let $M=F_c(t)\gt C(k)$. By sampling $M\le C(k+1)$, so
the inverse interval has the same $k$. Use the
[selection table](../inverse/all-targets.md#1-the-formula-for-m66)
and the small lists in the [compact formula](../inverse/compact.md).
At zero shift the same choices follow by passage to the limit
at the fixed target. It suffices to retain one winner.

For a selected non-digit correction at index $P$ of a label
$d\ne4$, the nominal gain $g=M-H_d(P)$ is at most the entry
in Section 2. The table uses $P=q_d-1$ where $q_d$ is the
first index with $H_d(q_d)\ge M$. Therefore $P\lt p$ would
give $M\le H_d(p)$, already covered. For the small lists the
only such correction needed is row 3 at target 58, with the
same property. Row 4 always uses $2k+1$.

It remains to see $P\le p$ whenever the selected correction
fits. Its cost must be at least $P s_d/d$.

* For the mixed correction write $z=s_5/s_2$. Since
  $\sqrt{5/2}\le z\le\sqrt{13/5}\lt(1+\sqrt5)/2$, the exchange
  costs $s_2(1+1/z-z)\gt0$. Before the exchange,
  $2z\gt3$ and $5/z\gt3$ prove the bound in rows 2 and 5.
* In the triangular correction the tail divided by $s_3$
  is $s_1s_2/s_3^2+2s_1/s_2+s_2/s_1\gt3$ at $c\le1/20$.
* For the reciprocal correction the condition is
  $dg((1-c)/(d-1-c)-c)\ge c(d-r)$, where $r=P\bmod d$.
  The hardest shift is $1/8$. In row 3 this holds for all
  $g\ge1$. For row 5 use $r\ge1$ when $g=1$.
  In row 6 only $g=2,r\ge1$ is needed. Substitution gives
  the inequality in each case.

Every additional correction tested in Section 2 is itself
feasible at its stated price. Thus the best score is exactly
the required maximum.
