# How the number of one-multiplicity families falls with the allowed loss

Let $R_1(c,a)$ denote the least number of families
$Y\cup v^{[n]}$, $n=0,1,\ldots$, that come within $a$ points
of the unrestricted maximum at **every** sum bound.
Both $Y$ and $v$ are fixed in a family. This is the
[additive approximation problem](../additive.md) with one
free multiplicity. Here $0\lt c\lt1$ tends to zero.
The allowance $a$ is a nonnegative integer and may vary with $c$.

## 1. The answer

Use $D=\{2,3,5,6,7\}$ and the constants $z_d$ from the
[exact count](../plusone/family-count.md).
For convenience their definition is
```math
\begin{aligned}
L_d(\lambda)&=(\sqrt d-1)/2+(1-1/d)\lambda/2,\\
E(\lambda)&=\min(1,\sqrt2-1/2+\lambda/4),\\
z_d^2&=\max_{\lambda\ge0}2d\lambda\big(E(\lambda)-L_d(\lambda)\big).
\end{aligned}
```
Write $Z=\sum_{d\in D}z_d=5.02796361995\ldots$.

**Theorem.** For fixed $a$,
```math
\lim_{c\downarrow0}\sqrt c\,R_1(c,a)=
\begin{cases}
Z+z_5+2z_6+2z_7=8.26767653998\ldots & a=0,\\
Z+z_6+z_7=6.17036256590\ldots & a=1,\\
Z & a\ge2 .
\end{cases}                                                  \tag{1}
```
More generally, for **every** integer allowance $2\le a=o(1/c)$,
```math
\boxed{\displaystyle
R_1(c,a)\sim\frac{1}{\sqrt c}\sum_{d\in D}G(z_d,a\sqrt c),\qquad
G(z,y)=\int_0^z\frac{dx}{1+\lfloor y/x\rfloor}.}             \tag{2}
```

For example the first change in leading coefficient after two
points comes when $a$ grows on the scale $1/\sqrt c$. If
$a\sqrt c\to y$ with $0\le y\le z_7=0.40437015\ldots$, then
```math
\sqrt c\,R_1(c,a)\longrightarrow Z-5(\pi^2/6-1)y .
```
The next changes of slope occur at the integer multiples of all
five $z_d$. For $a\sqrt c\to\infty$ with $ca\to0$, (2) becomes
```math
\boxed{ca\,R_1(c,a)\longrightarrow
       \tfrac12\sum_{d\in D}z_d^2=2.97172005331\ldots .}       \tag{3}
```
Thus a loss of order $c^{-3/4}$ reduces the number of families
from order $c^{-1/2}$ to order $c^{-1/4}$.
For the next transition, when $ca$ tends to a positive
constant, see the [fixed-size theorem](fixed-size.md).

These formulas for the integral follow by splitting at $x=y/j$.
With $k=\lfloor y/z\rfloor$ one gets
```math
G(z,y)=\frac z{k+1}
-y\left(\sum_{j=k+1}^\infty\frac1{j^2}-\frac1{k+1}\right).
```
For $y\to\infty$ the integral is asymptotic to $z^2/(2y)$ by
squeezing its integrand between $x/(y+x)$ and $x/y$.

## 2. Consecutive tail sums can share one family

Use the [exact count, Sections 1 and 2](../plusone/family-count.md#1-which-tails-must-be-counted).
Write $C(n)=n(n-1)/2$, $s_d=\sqrt{d-c}$, $Q_d=s_d/s_1$,
and use normalized sums, in units of $s_1$. A digit $i$ in row
$d$ stands for $a_i/Q_d$ where $a_i=(i-c)/(1-c)$.
The only cases requiring unboundedly many families have $n$ main
digits $d$, a tail of digit sum $\nu$ and total digit sum $p=dn+\nu$.
At a fixed index $p$ the score and normalized cost are
```math
\begin{aligned}
B_\nu(p)+g,\quad B_\nu(p)&=dC(n)+n\nu
             =\frac{p(p-d)}{2d}-h_d(\nu),&
 h_d(\nu)&=\frac{\nu(\nu-d)}{2d},\\
T_{\nu,H}&=\frac{p-c(n+\nu-H)}{\sqrt{(1-c)(d-c)}} .
\end{aligned}                                                 \tag{4}
```
The integer $H$ counts the length lost by replacing unit digits
by larger digits of equal total. For unbounded $\nu$ the choices
giving successive increases in the gain $g$ are

| $d$ | $(H,g)$ for the empty word | First improvement | Second improvement |
|---:|:---|:---|:---|
| 2, 3 | $(0,0)$ | | |
| 5 | $(0,0)$ | $(3,1)$ | |
| 6 | $(0,0)$ | $(3,1)$ | $(4,2)$ |
| 7 | $(0,0)$ | $(4,1)$ | $(5,2)$ |

The empty word uses only $\nu$ unit digits in the tail. All rows
satisfy $\nu\le z_d/\sqrt c+O(1)$.
For loss one keep the empty word in every row and also the first
improvement in rows 6 and 7. This proves the second upper bound
of (1). The first line is the exact theorem.

For $a\ge2$ only the empty word is needed. At fixed $p$ increasing
$\nu$ to $\nu+ds$ saves sum and reduces its score by
```math
h_d(\nu+ds)-h_d(\nu)=s\nu+dC(s).                             \tag{5}
```
In each residue class modulo $d$ group consecutive $\nu$ into
blocks of maximal extent from the first unused term, subject to
the difference in $h_d$ being at most $a-2$. Keep just the last
$\nu$ in each block. This uses the allowance, including any
two-point gain. The family varies the remaining main count.

The change requires $n\ge s$. For bounded $a$ only a bounded
initial range can fail, as $s=O(1+\sqrt a)$ and $\nu=O(\sqrt n+1)$
by (4) at a winning index. For growing $a$ use the constant
baseline whenever the integer part $k$ of the normalized sum
satisfies $k\le a$. Its loss is at most $k$ by sampling.
For $k\gt a$ the main count is of order $k$ at these winning
indices, so $n\ge s$ for all sufficiently large $a$.
The stable choices, bounded tails and initial range need only
$O(1)$ further families.

To prove sharpness we must rule out families with arbitrary
entries. For this it is essential to allow a list costing more
than the minimum for its own score.

## 3. What an arbitrary competitor can change

We give the details of the lower bound. Fix $\epsilon\gt0$, a row
$d\in D$ and any integer $\nu$ with
```math
\epsilon\le\sqrt c\,\nu\le z_d-\epsilon .
```
Use the [rotation construction](../plusone/family-count.md#3-forcing-every-interior-label-sum-at-the-same-shift).
It gives $\gg_\epsilon 1/c$ distinct main counts $n\asymp1/c$ for
each such $\nu$. Take the sum bound $T=T_{\nu,0}$ and target
$B_\nu(p)$. For the additional test at loss one and $d=6,7$ take
$T=T_{\nu,d-2}$ and target $B_\nu(p)+2$.
The bounds in this section are uniform on those tests. We consider
$1\le a=o(1/c)$, using the additional test only when $a=1$.

Here are the margins supplied by the construction, with $k=\lfloor T\rfloor$,
$X_j=jT/Q_j$ and $H_j(q)=jC(\lfloor q/j\rfloor)+
\lfloor q/j\rfloor(q\bmod j)$.

* The two adjacent row $d$ index gaps are of order $k$.
  In particular $B_\nu(p)-H_d(p-1)\gg_\epsilon k$.
  We have $X_d=p-O(\sqrt c)$ and $ck$ lies in a compact
  positive interval.
* At other labels $j\in D\cup\{1\}$ the last accessible ordinary
  index gives $H_j(\lfloor X_j\rfloor)\le B_\nu(p)-\Omega_\epsilon(k)$.
  Their next index stays a fixed positive distance above $X_j$.

Indeed the unperturbed row prices in the rotation construction
have strict gaps and all score gaps at their first indices are
linear in $k$. Changing a target by $o(k)$ preserves the same
indices and these strictly separated limiting prices. Thus the
[six-curve theorem](../plusone/inverse-switches.md#1-the-six-curves)
applies throughout the required score window. All the test lists
are optimal at their own scores.

Let $s$ be the greatest nonnegative integer such that
$s\nu+dC(s)\le a+2$ and set $m=1+s$. In particular
$m=O_\epsilon(1+a\sqrt c)=o(c^{-1/2})$.

**Claim.** Drop isolated entries of any list within the allowance.
In normalized units its remaining entries lie within $o(1)$
of numbers $b/\sqrt d$, with positive integer labels $b$.
These labels add to $p$. Writing $N$ for the number of retained
entries and $W=dN-p$, the empty-word test forces
```math
(d-1)\nu\ \le W\le\ (d-1)(\nu+ds).                           \tag{6}
```
The dropped entries have total $o(1)$. For the additional test
at loss one the off-main labels add to $\nu$ and contain a label
strictly between 1 and $d$.

### The available sum interval

At the empty-word test the minimum for $B_\nu(p)-a$ is at least
$T_{\nu+ds,0}$. This follows from (5) and the bound two on any
gain at these unbounded tail sums. At the additional test the
minimum for $B_\nu(p)+1$ is exactly $T_{\nu,d-3}$.
Consequently the entire available excess over the minimum
is $O_\epsilon(cm)$.

Minimize the sum for the particular list of pair scores, after
dropping isolates. This gives its unique
[minimum realization](../../forward/26-graphs.md#1-graphs-components-and-individual-minima)
$y$, by strict convexity in logarithmic coordinates. The original
list $x$ exceeds its sum by only $O_\epsilon(cm)$. The same bound
holds for the mass of any isolates.

### Determining the index before rounding

We spell out why the [concentration and splitting estimates](../stability/uniform-catalogue.md#2-which-main-entries-can-occur)
still apply to $y$. Its score $B$ satisfies
$B=B_\nu(p)+o(k)$ by the allowance, the upper bound on the sum
and the exact minimum theorem. For the latter bound even
$B_\nu(p)+3$ costs strictly more than the prescribed sum by
(4) and the unbounded tail table. In particular
$B-C(k)\gg_\epsilon k$ and $T^2-2B=O(k)$.
The minimum realization has the tight-edge multipliers on
the imposed edges. These are the hypotheses in the concentration
argument: the upper comparisons in its (5) hold here with an
$o(1)$ error after dividing by $k$. Equivalently, the score may
be short of each comparison by $o(k)$. The proof excluding
a second positive limiting mass uses a strict gap and is
unchanged. The integral-support alternative gives $B=C(k)+o(k)$,
already excluded.

In detail the only remaining possibility along a subsequence
is concentration at $\sqrt j$ for one $j\in D$. The multiplier
condition then gives $(1+o(1))k/\sqrt j$ exact copies of $Q_j$
as in [the pure-limit calculation](../stability/uniform-catalogue.md#4-pure-limits-and-bounded-exceptional-vectors).
On all coordinates put
```math
b_i=\lfloor(1-c)Q_jy_i+c\rfloor,\qquad p'=\sum b_i,\qquad
E'=\sum_{y_i\ne Q_j}(Q_jy_i-b_i).
```
The same calculation gives
$B\le H_j(p')+o(k)$ and $p'+E'\le X_j+o(1)$.
The strict index margins above imply $j=d$ and $p'=p$,
then $E'=o(1)$. This argument by subsequences proves the
uniform assertions.

### Returning to the original list

Split any label $b_i\gt d$ into copies of $d$ and a possible
remainder. Remove zero labels and replace the resulting digits
by the exact entries $a_b/Q_d$. This does not increase the
sum. It cannot decrease the score, by the
[vanishing error argument](../stability/uniform-catalogue.md#vanishing-error).
In fact when oversized digits occur the gain is strictly
positive. For $R=\sum_{b_i\gt d} b_i$, the potential lost
cross scores are $O(RE'+(E')^2)=o(R)$ while splitting gains
at least $R/(d+1)$. This uses only $E'=o(1)$.

Let $N'$ denote the length after splitting. Its exact sum is
$(p-cN')/\sqrt{(1-c)(d-c)}$. This is at least the minimum in
the available sum interval. Each extra digit from a split saves
at least $c/\sqrt{(1-c)(d-c)}$. More explicitly, before splitting
each positive label costs at least $a_b/Q_d$, and the difference
between that cost and its split cost is precisely the saving per
extra digit just stated. Thus only $O_\epsilon(m)$ digits are added,
$\max b_i=O_\epsilon(m)$, and the total excess over the unsplit
thresholds, including any zero labels, is $O_\epsilon(cm)$.
A zero label would be isolated, since $cm^2=o(1)$. Hence
all labels are positive. At the empty-word test,
```math
n+\nu\le N\le N'\le n+\nu+(d-1)s ,
```
by the sum bound and the lower end of the interval. This proves (6).

At the additional test any split would increase the score
to at least $B_\nu(p)+2$ at a strictly lower sum than its minimum.
So $N=N'$ and the loss of length $H=n+\nu-N$ is $d-3$ or $d-2$.
For sufficiently small $c$ the rounded labels score using the
ordinary digit products $\lfloor ij/d\rfloor$. They give gain
at least one at this positive $H$. In the notation of the
[winning-word bound](../sharp/longest-ties.md#2-finite-reduction-in-all-three-parameters),
condition (2) there holds with $U=\nu$ and its indicator equal
to zero, simply because the gain is positive. Equation (3) there
rules out any displaced main when $U\ge13$. Thus there are
exactly $n$ mains and the off-main labels sum to $\nu$. Some
internal digit is necessary to gain a point.

Finally the labels recover the original list within $o(1)$ per
coordinate. For the minimum realization this follows from
$a_b/Q_d=b/\sqrt d+O(cm)$ at $b=O(m)$ and the excess just bounded.
For the original list use optimality of $y$ in log coordinates.
The segment from $\log y$ to $\log x$ is feasible, so
$\sum_i y_i\log(x_i/y_i)\ge0$ by the derivative at zero.
Integration of $1-1/u$ gives
```math
\sum_i\frac{(x_i-y_i)^2}{2\max(x_i,y_i)}
\le \sum_i\big(x_i-y_i-y_i\log(x_i/y_i)\big)
\le \sum_i(x_i-y_i)=O_\epsilon(cm).
```
As $y_i=O_\epsilon(m)$, the largest deviation is
$O_\epsilon(\sqrt c\,m+cm)=o(1)$. This proves the claim.

## 4. The forced families

Work at one fixed small $c$. For each row and residue of $\nu$
modulo $d$, start at the first $\nu$ in the interior range of
Section 3. Take the next $\nu$ at the first larger point of that
residue where $h_d$ has increased by **more than** $a+2$ from
the preceding selected point. By (5) the intervals (6) of the
selected points are disjoint. For $a=1$ this selects every
interior $\nu$ and we include the additional tests.

For each selected point the supply of $\gg_\epsilon1/c$
main counts and the upper bound $O(1/\sqrt c)$ on families
force one family to serve $\gg_\epsilon1/\sqrt c$ different
main counts at that point. Round its entries to the nearest
multiple of $1/\sqrt d$, assigning label zero to isolates.
This is unambiguous by the claim. For the chosen point the
quantity $W$ varies in an interval of length $O_\epsilon(m)$,
which is $o(1/\sqrt c)$. Yet $p$ takes distinct values.
Changing one multiplicity with rounded label $i\ne d$ changes
$W$ in steps of $d-i$ if $i\gt0$, and cannot change $p$ at
all if $i=0$. Therefore the free value must have label $d$.

Such a family cannot be chosen for two different rows since
its free value is $\sqrt d+o(1)$. In one row it fixes both
$p\bmod d$ and $W$, excluding two different selected points.
For $a=1$ at the empty-word test, the minimum for
$B_\nu(p)-1$ equals the test sum, and the pair is its unique
minimizer by the [large-tail rule](../sharp/longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint).
The additional test requires an internal digit. Its fixed
off-main labels also determine $\nu$, so these tests force
separate families. Counting and sending $\epsilon$ to zero
gives the remaining lower bound in (1) at $a=1$.

## 5. Counting the blocks

The upper bound uses the entire range through $z_d/\sqrt c+O(1)$
and increments $a-2$. The lower bound uses the interior range
and increments $a+2$.

First take a subsequence $a\sqrt c\to y\lt\infty$ with $a\ge2$.
On any closed interval of $x=\nu\sqrt c$ bounded away from zero
and the points $y/j$ for positive integers $j$, a full block
has exactly $1+\lfloor y/x\rfloor$ members for all small $c$.
This follows from (5) for either allowance. The mesh in one
residue is $d\sqrt c$, and there are $d$ residues. Summing over
the intervals and letting the removed lengths tend to zero gives
$G(z_d,y)$ after multiplying the count by $\sqrt c$. At $y=0$
the block size is one away from zero. The omitted range near
zero costs at most one family per integer there.

If $a\sqrt c\to\infty$ and $ca\to0$, the gap between consecutive
$h_d$ values of one residue is $O(1/\sqrt c)=o(a)$.
Successive block starts differ in $h_d$ by $(1+o(1))a$.
Discarding the bounded initial portion where $h_d$ may decrease,
the full range in this coordinate is
$z_d^2/(2dc)+O(1/\sqrt c)$, with an $O(\epsilon/c)$ loss at
the two ends for the lower bound. Summing over residues and
sending $\epsilon$ to zero proves (3). Since every sequence has
a subsequence in one of the two regimes, this proves (2).
