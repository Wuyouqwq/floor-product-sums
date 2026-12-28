# How many families with one variable multiplicity?

Fix $`0<c<1`$. A family consists of a fixed finite multiset $Y$ of
positive entries and a fixed value $`q>0`$. Its members are
```math
Y\cup\{q\}^{[n]},\qquad n=0,1,2,\ldots .
```
Both $Y$ and $q$ may depend on $c$. Permutations and zeros are ignored.
Let $R(c)$ be the least number of such families whose union contains
**at least one** minimizer of
```math
S_c(M)=\min\left\{\sum_i x_i:\ x_i\ge0,\quad
       \sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M\right\}
```
for every positive integer $M$. Equivalently the union must supply a
maximizer at every budget with positive optimum. For the reverse implication, test the
budget $S_c(M)$ itself. For the forward implication take $M$ equal to
the maximum at the given budget.

**Theorem.** The number $R(c)$ is finite for each positive shift, and
```math
\boxed{\displaystyle
  \lim_{c\downarrow0}\sqrt c\,R(c)
  =z_2+z_3+2z_5+3z_6+3z_7
  =8.26767653998\ldots .}
```
In particular no fixed number of these families suffices uniformly in
the positive shift. This count allows the varying multiplicity to be
that of **any** entry, including the smallest. A formula allowing two
multiplicities to vary can be much shorter.

Here are the exact constants. For $`d\in\mathcal D=\{1,2,3,5,6,7\}`$ put
```math
b_d=\frac{\sqrt d-1}{2},\qquad
\alpha_d=\frac{d-1}{2d},\qquad L_d(\lambda)=b_d+\alpha_d\lambda .
```
The smallest upper endpoint of the six possible price intervals is
```math
E(\lambda)=\min_{e\in\mathcal D}\{L_e(\lambda)+1/\sqrt e\}
          =\min(1,\sqrt2-1/2+\lambda/4),\qquad \lambda\ge0.
```
Indeed the intercepts at the upper endpoints for $e\ge3$ exceed the
one for $e=2$, and their slopes are higher. For $`d>1`$ define
```math
z_d^2=\max_{\lambda\ge0}2d\lambda\,[E(\lambda)-L_d(\lambda)].
```

| $d$ | Maximizing $\lambda_d$ | $z_d$ | Multiplier |
|---:|:---|---:|---:|
| 2 | $`(1-b_2)/(2\alpha_2)`$ | 1.58578644 | 1 |
| 3 | $`(1-b_3)/(2\alpha_3)`$ | 1.34486321 | 1 |
| 5 | $`(1-b_5)/(2\alpha_5)`$ | 0.95491503 | 2 |
| 6 | $6-4\sqrt2$ | 0.73802879 | 3 |
| 7 | $`(\sqrt2-1/2-b_7)/(2(\alpha_7-\alpha_2))`$ | 0.40437015 | 3 |

For the first three rows the vertex obtained with $E=1$ lies to the
right of the corner $6-4\sqrt2$. For row 7 the vertex obtained with
$E=\sqrt2-1/2+\lambda/4$ lies to its left. In row 6 the two one-sided
derivatives at the corner have opposite signs, positive on the left.

## 1. Which tails must be counted?

Use normalized entries $`y_i=x_i/\sqrt{1-c}`$ and normalized prices
$T=S_c(M)/\sqrt{1-c}$. Write
```math
a_i=\frac{i-c}{1-c},\quad Q_d=\sqrt{a_d},\quad
C(n)=\binom n2,\quad
\rho=\frac{1+\sqrt{1+8M}}2,\quad C(k)\lt M\le C(k+1).
```
Let $`H_d(p)=[p(p-d)+r(d-r)]/(2d)`$ with $r=p\bmod d$, and let $p_d$
be the least nonnegative integer with $`H_d(p_d)\ge M`$.

We use the [seven-row theorem](../seven-rows.md) for existence of a
minimizer. Targets below its absolute cutoff cost only a bounded
number of families, one per target. Its stable lists and fixed tails,
including row 4, also cost only a bounded number of families. These
observations already prove finiteness for every $`c>0`$, since the
remaining rows are needed only when $ck\le4$. For the asymptotic
estimate it suffices to consider small positive $c$.

The remaining lists have $`d\in\mathcal D\setminus\{1\}`$, $n$ copies of
$Q_d$, and entries $`a_i/Q_d`$ with labels $`1\le i<d`$. Let $\nu$ be the
sum of all the labels. Record the labels $i\ge2$ as a word $I$ and put
```math
p=dn+\nu,\qquad h=\sum_{i\in I}(i-1),\qquad
g(I)=\sum_{j\lt l}\left\lfloor i_j i_l/d\right\rfloor .
```
Thus the number of entries $1/Q_d$ is $\nu-\sum_{i\in I}i$.
The score and normalized price are exactly
```math
\begin{aligned}
B&=B_\nu(p)+g(I),\qquad
B_\nu(p)=dC(n)+n\nu=\frac{p(p-d)-\nu(\nu-d)}{2d},\\
T&=\frac{Q_d}{d}\left(p-\frac{c}{d-c}[(d-1)\nu-dh]\right).
\end{aligned} \tag{1}
```
The residual pair scores in (1) follow from
$ij/d+c(d-i)(d-j)/(d(d-c))$ before flooring. The seven-row theorem
allows $p=p_d-1$ or $p_d$ and a finite set of words.

Formula (1) explains the change at zero. With $p$ and $I$ fixed,
replacing a main entry by $d$ unit labels increases $\nu$ by $d$
and loses $\nu$ points. At zero shift the cost stays fixed. At
positive shift the cost drops by $Q_dc(d-1)/(d-c)$, so even this
small saving matters when minimizing the sum for each target.

Bounded $\nu$ costs only $O(1)$ families, so assume $\nu$ exceeds an
absolute constant. If $h\ge d-1$, the empty word at $\nu-d$ and the
same $p$ gives at least as high a score and at most the same cost.
Indeed $`B_{\nu-d}(p)-B_\nu(p)=\nu-d`$ eventually exceeds every listed
bonus, and the bracket in (1) increases by $d(h-d+1)$. Thus we can use
$h\le d-2$. For these heights the following table gives every strict
increase in the maximum bonus as the allowed height increases,
starting with height zero. Each cell is $(h,g,I)$.

| $d$ | First choice | Second | Third |
|---:|:---|:---|:---|
| 2, 3 | $(0,0,\varnothing)$ | | |
| 5 | $(0,0,\varnothing)$ | $(3,1,23)$ | |
| 6 | $(0,0,\varnothing)$ | $(3,1,23)$ | $(4,2,223)$ |
| 7 | $(0,0,\varnothing)$ | $(4,1,24\text{ or }33)$ | $(5,2,224)$ |

One can check the table by partitioning each $h\le d-2\le5$ and
adding one to each part to get the letters. For example at $d=7$
the first scoring pair is $24$ or $33$, and $224$ earns two at
height five. At a fixed $\nu$ it suffices to take one word per cell,
since a lower height is cheaper and a larger bonus is always allowed.
These are the multipliers in the theorem.

## 2. An upper bound with bounded additive error

Put $\lambda=c\rho$ and $u=p/\sqrt d-\rho-b_d$. Since
$H_d(p)=p(p-d)/(2d)+O(1)$, rounding gives
```math
-O(1/\rho)\le p_d/\sqrt d-\rho-b_d\le1/\sqrt d+O(1/\rho).
```
In particular $u=O(1)$. Expanding $B\ge M$ in (1) gives
```math
\nu^2\le 2d\rho u+d\nu+O(1),\qquad \nu=O(\sqrt\rho).
```
As $ck\le4$, expansion of (1) now gives, uniformly,
```math
T=\rho+L_d(\lambda)+u+O(\sqrt c).
```
Compare with $\lceil\rho\rceil$ ones and also with the empty word in
row 2 at $p_2$ with label sum $p_2\bmod 2$. Both are feasible, so
```math
T\le \rho+E(\lambda)+O(\sqrt c+1/\rho).
```
This comparison also works when the chosen row is 2. Consequently
```math
c\nu^2\le 2d\lambda[E(\lambda)-L_d(\lambda)]+O(\sqrt c)
          \le z_d^2+O(\sqrt c),
```
where $\lambda/\rho=c$. Thus $\nu\le z_d/\sqrt c+O(1)$. For each
integer $\nu$ and each cell freeze the tail and vary only the number
of copies of $Q_d$. With $m_d$ the table multiplier, this proves
```math
R(c)\le c^{-1/2}\sum_{d\gt 1,\ d\in\mathcal D}m_d z_d+O(1).
\tag{2}
```

## 3. Forcing every interior label sum at the same shift

Fix a sufficiently small $`\epsilon>0`$. For **every** sufficiently
small $`c>0`$, take each $`d>1`$ in $\mathcal D$, each cell of its row
with bonus $g$, and every integer $\nu$ with
```math
\epsilon\le x=\sqrt c\,\nu\le z_d-\epsilon .
\tag{3}
```
We construct a target for which every minimizer has this $d$, this
$\nu$ and the indicated height. Moreover, the main multiplicities
can all be chosen distinct.

Start with an integer $n$ in a short interval
```math
|c\sqrt d\,n-\lambda_d|\lt \delta,\qquad
p=dn+\nu,\qquad M=dC(n)+n\nu+g.
\tag{4}
```
Here and below the positive constants are chosen using $\epsilon$,
independently of the shift and the cell. Write
$`u_0=x^2/(2d\lambda_d)`$. By (3), both $u_0$ and
$`E(\lambda_d)-L_d(\lambda_d)-u_0`$ are bounded below by a positive
constant. In particular $u_0$ is separated from both endpoints of
$(0,1/\sqrt d)$.

From (4), $\rho=p/\sqrt d+O(1)$ since $\nu^2=O(n)$.
Thus $\lambda=c\rho=\lambda_d+O(\delta+\sqrt c)$. Expanding the
identity $p(p-d)-2dM=\nu(\nu-d)-2dg$ gives
```math
u=\frac p{\sqrt d}-\rho-b_d
  =\frac{x^2}{2d\lambda}+O(\sqrt c)
  =u_0+O_\epsilon(\delta+\sqrt c). \tag{5}
```
For $\delta$ and $c$ sufficiently small, $p=p_d$ with both gaps
$H_d(p)-M$ and $M-H_d(p-1)$ at least a fixed positive multiple of
$\rho$. Indeed, after division by $\rho$ they are $u+O(1/\rho)$
and $1/\sqrt d-u+O(1/\rho)$ respectively.

We arrange for the other five prices to be near their upper
endpoints. Choose a small $`\beta>0`$ in terms of the above gaps,
then $\delta$ small in terms of $\epsilon,\beta$. Require
```math
\beta\lt \{\sqrt e(\rho+b_e)\}\lt 2\beta
\qquad(e\in\mathcal D,\ e\ne d). \tag{6}
```
By (5) the phases before reduction modulo one are
```math
n\sqrt{de}+\nu\sqrt{e/d}+\sqrt e\,(b_e-b_d-u_0)
   +O_\epsilon(\delta+\sqrt c).
```
The error can be made smaller than $\beta/4$. The first terms give
a dense rotation on the five-dimensional torus. Indeed $1$ and
the five $\sqrt{de}$ are rationally independent, as is seen by
dividing by $\sqrt d$ and using the independence of the six
square roots for $\mathcal D$. Equidistribution follows by summing
each nonconstant Fourier mode as a geometric series.

For uniformity in $\nu$, a finite initial block of this rotation is
a $\beta/8$-net in the maximum norm, by density and compactness.
Every translated block of that length is still such a net. It hits
the box with all coordinates between $5\beta/4$ and $7\beta/4$,
even after including the constant translations in the display.
Thus for each triple $(d,\nu,g)$ at least a constant times $1/c$
integers $n$ in (4) satisfy (6). There are only $O(c^{-1/2})$
triples. We may therefore choose $n$ greedily, distinct for all
of them.

By (6), for $e\ne d$ we have $`p_e=\lceil\sqrt e(\rho+b_e)\rceil`$
and both adjacent score gaps are at least a positive multiple of
$\rho$. Apply [the six-row theorem, Theorem 1](inverse-switches.md)
with these uniform margins. Its normalized prices, less $\rho$,
are
```math
\begin{cases}
L_d(\lambda)+u+O(\rho^{-1/2}),&\text{row }d,\\
L_e(\lambda)+(1-\{\sqrt e(\rho+b_e)\})/\sqrt e
   +O(\rho^{-1/2}),&e\ne d .
\end{cases}
```
By the strict gap following (4), row $d$ wins alone for sufficiently
small $\beta,\delta,c$, in that order. This use of the six-row
theorem needs its classification of **all** minimizers at positive
shifts. A density statement alone would leave the targets in (4)
uncontrolled.

## 4. Why varying a different multiplicity cannot save families

At the winning $p$, let $N$ be the largest label sum congruent to
$p$ modulo $d$ with $B_N(p)\ge M$. The six-row theorem gives just
the empty word at $N$ and possible words at $N+d$ of height
$h\le d-1$, retaining those that minimize cost among feasible
choices. Use $`B_{v+d}(p)=B_v(p)-v`$.

* When $g=0$ we have $N=\nu$. The bounded bonuses at $N+d$ cannot
  cover a deficit of $\nu$, which tends uniformly to infinity.
* When $`g>0`$ we have $N=\nu-d$. A word at $\nu$ must earn at
  least $g$. The least possible height is the one in the cell,
  and is at most $d-2$. By (1) this beats the empty word at $N$
  strictly, since the bracket increases by $`d(d-1-h)>0`$.

Thus every minimizer has $n$ main entries, label sum $\nu$, and
the prescribed height, even when $24$ and $33$ tie in row 7.
For different $d$ the sets of possible coordinate values are
disjoint at all sufficiently small shifts. At zero their limits
are $i/\sqrt d$ for $1\le i\le d$, disjoint across distinct
squarefree $d$, and there are only finitely many such values.
For the same $d$ two different triples have different main
multiplicities by construction, and also different tails, since
the tail determines both $\nu$ and $h$.

Consequently **any** two minimizers chosen for different triples
differ in the multiplicities of at least two distinct values. No
one family can supply both, regardless of which multiplicity it
varies. Counting (3) yields
```math
\liminf_{c\downarrow0}\sqrt c\,R(c)
\ \ge\ \sum_{d\gt 1,\ d\in\mathcal D}m_d(z_d-2\epsilon).
```
Letting $\epsilon$ decrease to zero and applying (2) proves the
theorem.

## 5. Two explicit rows already require 54 families

This example uses only the [strip staircase and its uniqueness
proof](../last-staircase.md), Sections 1–2. Take $c=1/12000$.
In both rows below $`3.07\le ck<6-2\sqrt2`$. For each indicated
$\ell$ take $n=(m-\ell)/2$ copies of $Q_2$ and $\ell$ copies of
$1/Q_2$. The normalized cost $T$ and score $B$ satisfy
```math
4\cdot23999\cdot11999\,T^2=(23999m-\ell)^2,\qquad
4B=(m-1)^2-(\ell-1)^2 .
```

| $k$ | $m$ | $\ell$ | Range of $n$ | Count |
|---:|---:|:---|:---|---:|
| 36886 | 52165 | $1,3,\ldots,51$ | $26057,\ldots,26082$ | 26 |
| 36956 | 52264 | $2,4,\ldots,56$ | $26104,\ldots,26131$ | 28 |

The cost is greatest at the first $\ell$ in each row. There
$`4\cdot23999\cdot11999\,((k+1)^2-T^2)`$ equals $532789295520$ and
$108076040640$ respectively. At the last $\ell$ the score is
smallest and $4(B-C(k)-3)$ equals $164$ and $172$. Thus every
listed pair has $`T<k+1`$ and $B\ge C(k)+3$. By the staircase
theorem each list is the unique minimizer at its own target $M=B$.
All 54 main multiplicities are distinct, and all 54 reciprocal
multiplicities are distinct as well. Therefore $R(1/12000)\ge54$.
