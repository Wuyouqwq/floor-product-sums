# The last ten scores and the exception at 213

Let $`0<c<1/20`$ and $12\le k\le34$. As in the
[ten-target reduction](edge-filter.md), let $y$ minimize the
normalized sum $T$ for a score at least $M$, with
$`C(k)<M\le C(k+1)`$ and $`\sum_i f_c(y_i)\le k-1`$.
Omit zeros. Prescribe **all** its pair scores $m_{ij}$, of total
$B=C(k)+j\ge M$. Let $x$ be the minimum ordinary realization
of those demands. Thus $`x_ix_j\ge m_{ij}`$, and we write
```math
t=\sum_i x_i,\quad \Phi=\sum_{i\lt j}\lfloor x_i x_j\rfloor,\quad
B_d=\sum_i\lfloor\sqrt d\,x_i\rfloor,\quad E_d=\sqrt d\,t-B_d.
```

**Theorem.** At least one of the following statements holds.

1. There is a $d=2,\ldots,7$ with $`E_d<\rho_d`$, where the six
   cutoffs are $(1,.95,.829,2/3,7/15,1/4)$. At $d=4$ require
   also $B_4=2k+1$. No condition on the existence of an edge of
   positive multiplier at $\sqrt d$ is imposed.
2. $B=213$ and $y$ is the exceptional list. In **original units**,
   with $`p=3-c,\ q=5-c,\ r=7-c`$, it is
   $`\displaystyle \frac{((pq)^{[7]},(pr)^{[4]},qr)}{\sqrt{pqr}} .`$

The proof combines one [finite enumeration](OrdinaryGraphs.cs)
with four short comparisons. It treats $t$ as continuous, and uses
the entire interval of shifts at once.

## 1. What remains after enumeration

Assume the first conclusion fails. Then the reduction applies with
**any** ordinary multiplier certificate. In particular $B_1\le k-1$,
$t-k\ge .666$, and $B_4\ne2k+1$ would imply $B_4\le2k$ and
$E_4\ge1.332$. Thus all six lower bounds on $E_d$ hold.
Use the ten upper bounds for $t$ in the table of the reduction.

Sections 2–5 verify the following alternatives. Here $W,I_2$ denote
twice the sums of ordinary multipliers on edges of demand 1 and 2,
respectively. All the stated multiplier restrictions hold for
every choice of multipliers.

| Actual score $B$ | Remaining records | Necessary property |
|---:|---:|:---|
| 93 | 5 | $`t>14.788,\ W<2.7`$ |
| 157 | 1 | $`t>18.932,\ W=I_2=0`$ |
| 212 | 5 | $`t>21.86,\ W=I_2=0`$ |
| 213 | 1 | $`x=(35,21^{[4]},15^{[7]})/\sqrt{105}`$ |

Put $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$, $z=Q_2/\sqrt2$,
$\beta=1-1/z$, $\delta=c/(2-c)=2\beta-\beta^2$.
Then $`\beta<.013`$, $`c/\beta=2(2-\beta)/(1+\delta)>3.8`$, and
by weighted AM–GM, as in the [reduction](edge-filter.md),
```math
T/z\ge t+\beta\big(.33(t-W-I_2)-W\big).                         \tag{1}
```

**Scores 93 and 212.** Use $m$ copies of $Q_d$, $u$ of
$`h_d=a_{d-1}/Q_d`$ and $v$ of $1/h_d$. The parameters
$(d,m,u,v)=(3,6,3,1),(4,8,3,2)$ score respectively
$45+42+3+3=93$ and $112+88+6+6=212$, by the
[fixed-tail products](../sharp/selection-middle.md#1-the-fixed-tests).
Their costs divided by $z$ are
```math
\sqrt d\sqrt{1+(1-2/d)\delta}
\left(m+u\frac{d-1-c}{d-c}+v\frac{1-c}{d-1-c}\right).
```
Write $g=\sqrt d(m+u(d-1)/d+v/(d-1))$. The last display is at most
```math
g+\beta\left((1-2/d)g-
3.8\sqrt d\left(\frac{u}{d^2}+\frac{v(d-2)}{(d-1)^2}\right)\right).
```
Indeed each fraction in parentheses in the first expression decreases
from its value at zero by at least $c$ times the corresponding
coefficient. Use the radical bound $1+(1-2/d)\beta$ on the
positive term and one on the subtracted term. Thus at 93 we get
$`T/z\le8.5\sqrt3+1.1\beta<14.737`$, whereas (1) gives
$`T/z>14.788-2.7\beta>14.752`$. At 212 we get
$T/z\le131/6+6.2\beta$, whereas (1) gives
$`T/z>21.86(1+.33\beta)`$. These are strict contradictions.

**Score 157.** Set $`z_j=\sqrt{a_j/j}`$. Since every weighted
edge has demand at least three, $`T/z_3\ge t>18.932`$.
If $c\ge1/80$, the 19 ones give $`T/z_3\le19\sqrt{237/239}<18.921`$.
Otherwise take the ordinary list of five copies of $\sqrt5$, four
of $4/\sqrt5$ and one of $\sqrt5/4$. It scores $50+85+18+4=157$
and has largest demand five. Scaling by $z_5$ works, giving
```math
T/z_3\le\frac{169\sqrt5}{20}
\sqrt{\frac{1-1/400}{1-1/240}}\lt 18.911 .
```

**Score 213.** Its ordinary vector scores exactly 213. Hence
all prescribed demands must equal the ordinary pair scores,
including the three cross products $3,5,7$. The
[three-group argument](../tailopt/small-shift-continuation.md#1-solving-the-two-demand-records-by-hand)
applies throughout this interval. In units $1/\sqrt{pqr}$ the three
group masses are $7pq,4pr,qr$. Each is smaller than the sum of the
other two, as one checks even by using the endpoint bounds at zero
and $1/20$. The three cross products are tight and the internal
scores stay 2 and 4. Positive weights on the three complete bipartite
graphs therefore certify the unique optimum of this demand record.
This proves the second alternative.

## 2. Sorting and bounding the high coordinates

Sort $y$ in decreasing order, allowing equality. Its demand matrix is
decreasing along any row or column when the diagonal is skipped. The
ordinary minimum $x$ exists and is unique by strict convexity of
$\sum e^{v_i}$ in $`v_i=\log x_i`$. Each vertex has a positive demand
by minimality of $y$. The same ordering works for $x$. Indeed, if
$`i<j`$ and $`x_i<x_j`$, exchanging these coordinates preserves their
mutual product. Every demand to a third vertex is still met since
$`m_{i\ell}\ge m_{j\ell}`$. This would contradict uniqueness.

Write $U=k+\lceil Su/1000\rceil/S$, $S=65536$, where $u$ is the
integer encoding the upper bound in thousandths. The code stores
$SU$ as `T`. Call the $h$ entries of $x$ at least one high, and the
others low. Let $X$ and $P$ be the mass and ordinary internal score
of the highs, and set $J=U^2-2B$. There are no low-low points.
The cross score is at most $X(U-X)$, so
```math
J\ge X^2-2P+(U-X)^2\ge\sum_{\rm high}x_i^2+(U-X)^2
\ge U^2/(h+1).                                                \tag{2}
```
Also $1\le h\le k-1$, and
$`\sum_{\rm high}\lfloor x_i^2\rfloor\le J`$. The routine `Gen`
enumerates these positive integer parts in increasing order by
distinct values with their multiplicities. It stops at a violation
of the lower mass or $B_1$ bound. At a complete choice (2) also
applies with $`\sum_{\rm high}x_i^2\ge h`$ and an upper bound for $X$.

Each group has multiplicity $m_i$ and
$`x^2\in[b_i/D,e_i/D)`$, with $D=65536$ and a single integer part
$s_i$ throughout. Round the endpoints for $x$ outwards in units
$1/S$ to give $`L_i\le x<U_i`$. The common score inside a group is
$s_i$. The cap between groups is
$`\lfloor \sqrt{e_i e_j-1}/D\rfloor`$. The subtraction accounts
for the open endpoint. The score is fixed at this cap $r$ if
$`b_i b_j\ge r^2D^2`$.

The routine `Visit` also discards boxes violating
```math
\sum_i m_i\left\lfloor\sqrt{d b_i/D}\right\rfloor
\le\left\lfloor\sqrt d\, U-\rho_d\right\rfloor
\qquad (2\le d\le7).
```
It rounds the right side outwards, weakening $`\rho_5,\rho_6`$ to
$.666,.466$. At $d=1$ it uses $k-1$.

## 3. Two lower bounds on the required mass

Here are full details of the ordinary version of the
[high and low bounds](../nearcritical/at381.md#3-a-linear-lower-bound-for-the-high-losses).
Write $`l_i=m_iL_i`$, $`z_i=\sum_{x\text{ in group }i}(x-L_i)`$,
$`R=U-\sum_i l_i`$. First reject if $`R<0`$ or the high-pair caps
plus the maximum of $X(U-X)$ on $U-R\le X\le U$ fall short of $B$.

**High pairs.** Lower bound $X^2-2P$ by $`F+2\sum w_i z_i`$.
For the constant and linear terms use
```math
\sum_i((l_i+z_i)^2-m_i(m_i-1)s_i)
+2\sum_{i\lt j\ {\rm fixed}}
  ((l_i+z_i)(l_j+z_j)-m_im_j r_{ij}).
```
All omitted quadratic terms and all omitted pair losses are
nonnegative. On an undetermined pair put $`r=\{L_i L_j\}`$,
$b=1-r$. For $0\le a\le r/b$,
```math
\{xy\}\ge a\big(b-U_j(x-L_i)-U_i(y-L_j)\big).
```
Before the next threshold the fractional part is at least $r$.
After reaching the threshold the right side is nonpositive.
Thus add $`2m_im_jab`$ to $F$ and subtract $`am_jU_j,am_iU_i`$
from $`w_i,w_j`$. Take $a$ in multiples of $1/1024$ and stop
the reduction of either slope at $R$, skipping pairs when necessary.
Round the constant increment down and slope deductions up.
In (2) minimize the resulting expression
```math
F+2\sum_i w_i z_i+(R-\sum_i z_i)^2
```
for $`0\le z_i\le m_i(U_i-L_i)`$, $\sum z_i\le R$. Fill the
smallest slope first until it reaches the remaining mass or the
group is full. The stationary amount is an exact multiple of
$1/S$ here. Reject if this lower bound exceeds $J$.

**Cross pairs.** Each high contributes one possible point for
each threshold $`m=1,2,\ldots<U_i`$. Make two separately sorted
price lists $m/U_i$ and $\kappa=m/L_i$. A low $`y'<1`$ assigned
$t$ cross points costs at least the $t$-th price of the first
list. For a stronger bound charge it
```math
y'+\frac1A\sum_{\text{assigned}}(\kappa-y')_+,\qquad A=\max(1,R).
```
All charges together are at most $R$. Indeed $`U_i-L_i<1`$,
so against one high only one assigned threshold can exceed $L_i y'$.
Its excess price is at most $`y'(x-L_i)/L_i\le y'(x-L_i)`$.
Sum first over lows, using $\sum y'\le A$, then over highs.

This charge dominates the average of the largest $A$ prices
among the first $t$ sorted $\kappa$'s, allowing fractional weight
on the last and padding by zero. These are the cheapest possible
$t$ thresholds. Let $b_t$ be the larger of this bound and the
$t$-th first-list price. Use
```math
D_0=0,\qquad D_r=\min_{1\le t\le r}(D_{r-t}+b_t)
```
with unavailable prices omitted. Both bounds increase weakly with
$t$, so dropping a point proves the recurrence nondecreasing.
Prices and averages are rounded down to units $1/S$. The table
`dp` stops at the last $r\le B$ with $D_r\le R$, called `max`.
The analogous `basicDP` uses only $m/U_i$ and lower bounds the
low mass alone. If `max` plus the high caps is below $B$, reject.

## 4. From intervals to all possible records

The search either bisects one interval, trying every multiplicity
in each half, or invokes `Leaf`. The split rule only affects speed.
No branch is discarded by a width or depth cutoff.

Let $C$ be the sum of high caps, and $s=C+\mathrm{max}-B$.
Reduce individual high demands from their caps by a total of
$0\le d\le s$. The cross rows then need $B-C+d$ points.
The routine `Drop` works in reverse row-major order on the strict
upper triangle. A decrease must preserve monotonicity with the
right and lower neighbors. Every desired monotone matrix is visited.
Indeed those neighbors have already reached their desired values
when we lower the current position to its desired value. Allow
zero even on high pairs. To bound the total decrease below the
ordinary floors forced by the lower endpoints, use
```math
2(\Phi-B)\le 13.1044-\sqrt8\,U+J
```
from the [endpoint allocation](edge-weight.md) and decreasing
$`\sqrt8\,t-t^2`$. The verifier replaces $\sqrt8$ here by 2.8284.

Each individual high must be at least its lower endpoint and
at least $`m_{ij}/U_j`$ for each high neighbor. Propagate lower
bounds by monotonicity. On any disjoint set of pairs the excess
of $2\sqrt{m_{ij}}$ over the two resulting lower bounds, if
positive, can be added to their sum. Greedy selection suffices.
Compare the remaining mass with `basicDP`, avoiding a second
charge for the high increments.

Enumerate every possible nonzero cross row with decreasing entries
$`m_i<U_i`$, total $v\le\mathrm{max}$. Start with
$`b=\max_i m_i/U_i`$. Its charge is at least the average of the
largest $A$ of $`\max(b,m_i/L_i)`$, padding with $b$. This follows
from Section 3 by selecting just the final assigned threshold
against each high and using $y'\ge b$. Rounding is downwards.
Keep enough for at least $\max(0,B-C-v)$ other points by `dp`.
The routine `Rows` fits such rows in decreasing componentwise
order below the high triangle, using `dp` for the remaining points
at each step. Every low has a positive demand. This completes
the record enumeration without requiring $\Phi=B$.

## 5. Certifying the ordinary minimum

Each key includes $h$ and the entire record in sorted order.
We treat it only once per target. No subsequent test uses a
box-specific endpoint. For every edge distribute nonnegative
integer shares $`a_{ij},a_{ji}`$ with total at most $10^6$ per
vertex. In units of $10^{-6}$ a lower bound on $t$ is
```math
\sum_{i\lt j}\left\lfloor2\sqrt{m_{ij}a_{ij}a_{ji}}\right\rfloor
+\sum_{i\ {\rm high}}\left(10^6-\sum_j a_{ij}\right)
```
by AM–GM and $x_i\ge1$ at high vertices. If this exceeds $U$
in the same units, reject. Floating point suggests the shares
only. Integer arithmetic verifies the inequality.

For each remaining record we guess rational squares $`p_i/q_i`$
and check all demands exactly. Write the proposed entries as
$`u_i\sqrt{r_i}/D'`$ with $r_i$ squarefree and $u_i,D'$ positive
integers. Every tight edge satisfies $`r_i=r_j`$. In a bipartite
double cover, give the left and right copy of vertex $i$ supply
and demand $u_i$. Allow edges only on tight pairs. Verify an
integral flow meeting all these totals. Symmetrizing the flow
gives weights
```math
\lambda_{ij}=(f_{ij}+f_{ji})\sqrt{r_i}/(2D')
```
summing at each vertex to the proposed value. Weighted AM–GM
proves optimality and uniqueness, with no high or low constraints.
If a guess or flow fails the verifier raises an exception.

Check the high count and then $E_d$ by summing exact floors and
rounding each radical strictly upwards to $10^{-6}$. For $d=4$
also check $B_4=2k+1$. At 93, `CheckResidual` verifies there is no
one and twice the low mass is less than 2.7. This bounds $W$
since a tight unit edge must have a low endpoint. At 157 and 212
the code checks that every tight demand is at least three. At
213 it verifies every proposed square. These checks and the
strict lower bounds for $t$ prove precisely the table in Section 1.

## Reproduction

Run from this directory in PowerShell 7. The verifier uses no
external data. A successful run must complete with no exceptions.

~~~powershell
$ErrorActionPreference = 'Stop'
$source = Get-Content -Encoding utf8 -Raw -LiteralPath OrdinaryGraphs.cs
Add-Type -TypeDefinition $source -CompilerOptions @('/optimize+','/checked')
[OrdinaryGraphs]::Run()
~~~

The first counters after the excess bound are initial boxes,
visited boxes, leaves, high matrices and record visits. The last
two counters are distinct keys and those needing exact flow.
The bracketed counts are wrong high count, residual records and
the six small-error classes in increasing order.

| $B$ | Visited boxes | Distinct keys | Flow checks | Residual |
|---:|---:|---:|---:|---:|
| 67 | 31,991 | 2,143 | 217 | 0 |
| 68 | 11,840 | 314 | 22 | 0 |
| 82 | 27,315 | 1,027 | 29 | 0 |
| 93 | 142,064 | 7,865 | 639 | 5 |
| 137 | 240,071 | 2,412 | 1 | 0 |
| 157 | 1,090,975 | 43,944 | 3 | 1 |
| 212 | 8,572,897 | 329,285 | 10 | 5 |
| 213 | 5,327,345 | 163,636 | 2 | 1 |
| 214 | 3,550,981 | 84,871 | 107 | 0 |
| 215 | 2,166,395 | 27,604 | 29 | 0 |
| **Total** | **21,161,874** | **663,101** | **1,059** | **12** |

One key has the wrong high count. The small-error classes have
$789,111,4,142,0,0$ keys respectively. The remaining twelve
are handled above. The last counters can depend on the numerical
proposal for the first AM–GM test. Every accepted exclusion or
classification uses integer comparisons.
