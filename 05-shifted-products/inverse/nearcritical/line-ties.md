# All inverse minimizers up to the moving boundary

Use normalized entries, ignore order and omit zeros. Put
```math
C(k)=k(k-1)/2,\qquad M=C(k)+j,\quad 1\le j\le k,\qquad
a_i=\frac{i-c}{1-c},\quad q=\sqrt{a_2},\quad w=\sqrt{a_5}.
```
Write $T$ for the minimum sum attaining **at least** $M$ points under
$f_c(v)=\lfloor(1-c)v+c\rfloor$. Let
```math
\beta=\frac{\sqrt3-1}{2},\quad \xi=\frac{20}{9}-5\beta,\quad
L_k=\beta+\frac{ck}{3}+\frac{\xi}{k},\quad \Lambda=6-2\sqrt2.
```

**Theorem.** Suppose $k\ge12$ and $`0<c<1`$. Form the following lists.

* Take $k+1$ ones.
* For $j=1,2$ use the corresponding [stable tails](../stable-formula.md)
  of excess at most one, padded by $k-A$ ones. The table includes the
  endpoints.

  | $j$ | Tail | $A$ |
  |---:|---|---:|
  | 1 | $q,q$ | 2 |
  | 1 | $w,w,a_3/w$ | 5 |
  | 2 | $q,q,a_3/q$ | 4 |
  | 2 | $w,w,w,w$ | 8 |

* For $`ck<\Lambda`$ there is a single two-value candidate. Set
  $`\displaystyle p_0=1+\lceil 2\sqrt M\rceil,\qquad N_0=\left\lceil\frac{p_0-1-\sqrt{(p_0-1)^2-4M}}2\right\rceil, \qquad \ell_0=p_0-2N_0 .`$
  Take $N_0$ copies of $q$ and $\ell_0$ copies of $1/q$ if their
  sum is at most $k+1$.

Let $`T_*`$ be the least listed sum. Then
```math
T\le k+L_k\quad\Longleftrightarrow\quad T_*\le k+L_k.
```
Whenever these conditions hold, or whenever $c\ge1/8$, we have
$`T=T_*`$ and **all** minimizers are exactly the listed vectors of
sum $`T_*`$. This includes $T=k+1$ and vectors scoring more than $M$.
In particular every target in the row is covered if
```math
ck\ge 3(1-\beta)-3\xi/k,
```
which includes $ck\ge1.91$.

In this range there are at most two minimizing lists, with just
one exception. At $k=13$, $j=1$, $c=1/5$ there are three.

## 1. A single two-value candidate

Assume $`ck<\Lambda`$, so $`c<4/15`$ and $`q^2<12/5`$. A list of $N$
copies of $q$ and $\ell$ reciprocals, with $p=2N+\ell$, scores
$N(p-1-N)$. At fixed $p$ its maximum is $\lfloor(p-1)^2/4\rfloor$.
Thus $p_0$ is the first possible numerator, with $N_0$ the smallest
qualifying count there and $`2N_0\le p_0-1`$.

For any qualifying list of this type with $Nq+\ell/q\le k+1$,
we have $N\ge4$. Otherwise its score is at most
$`3p\le3q(k+1)<C(k)+1`$. Write $\delta=c/(1-c)$.
Expanding the squared mass gives
```math
\delta N^2+2N+\ell^2/q^2=(Nq+\ell/q)^2-2N(p-1-N)\le3k-1.
```
Consequently
```math
c^2\ell^2\le q^2c^2(3k-9-16\delta)
\lt \frac{12}5\left(\frac{48}5 c-9c^2-16c^3\right)\lt 4.
```
The cubic increases up to $4/15$, where the last bound follows
by substitution.

In units of $1/q$ the cost is $p+\delta N$. If $`p>p_0`$ then
```math
\delta(N_0-N)\le\delta(\ell-2)/2\lt 1
```
since $`\ell<2/c`$. Thus the proposed candidate is strictly cheaper.
At $p=p_0$ the cost strictly increases with $N$. This proves that
whenever any two-value offer qualifies within budget, the proposed
one also does and is the unique cheapest.

## 2. The endpoint at the stable price

For $ck\ge\Lambda$ use the [stable equality theorem](../tailopt/exact-targets.md).
For $c\ge1/8$ and $`ck<\Lambda`$ use [the moderate-shift ties](moderate-ties.md).
All their optimizers occur above, and all the lists here are feasible.
For the rest assume $`0<c\le1/8`$, $`ck<\Lambda`$ and $T\le k+L_k$.
Since $`T\le T_*`$, proving completeness under this assumption also
proves the stated equivalence.

Choose any minimizer. Its **actual** score $B=C(k)+i$ satisfies
$j\le i\le k$ by [sampling](../finite-method.md), and $`k<T\le k+1`$.
It minimizes mass for $B$ and for its graph of all positive pair
demands. Use the stable price
```math
U_i(c)=k+\min(1,\tau_i(c)),\qquad
\tau_1=\min(2q-2,2w+a_3/w-5),\qquad
\tau_2=\min(4q-1/q-4,4w-8),
```
with $\tau_i=1$ for $i\ge3$. We have $T\le U_i(c)$ and
$T$ is at most every two-value price for $B$.

Let $`A=\sum f_c(y_h)`$ on the chosen list. If $A=k+1$ all entries
are ones. At $A=k$ the error is at most one. Below one the
[two jump bounds](../stable-formula.md) force a listed stable
minimum, since the cheaper stable choices for the target are
available with their padding. At error one use the endpoint argument
in [Section 2 of the stable equality theorem](../tailopt/exact-targets.md).
Its paragraph approaching the shift from below only needs $A=k$,
$T=k+1$ and the absence of a cheaper stable offer. In this shift
range it leaves only the triple at $c=(33-5\sqrt{41})/32$, $j=2$.

We may now assume $A\le k-1$. We show that the minimum mass of
this fixed graph lies **strictly below** the stable price for all
shifts sufficiently close to $c$ on the left. By continuity this
only needs proof when $T=U_i(c)$.

Write $a=\sqrt2$, $u=T-k$, and let $n$ count ones and $S$ be the
mass below one. The support bound (3) in the
[growth argument](../../forward/13-growth.md) gives
```math
n+2S\le H_i(u),\quad
H_i(x)=2a-1+2\sqrt{[(1+2x-a)k+x^2-ax+(a-1/2)^2-2i]_+}.
```
Indeed the strict price hypothesis there was used to ensure the
label deficit $k-A\ge1$ and $`u<1`$. Its integer estimate (2) also
holds at $u=1$. In that estimate $p\ge L$ suffices if $`p>0`$.
If $p=L=0$, the group $G$ is empty since the exact ones were
removed and at positive shift no other positive entry has zero
error. Thus the bound on $`\sum_G t_i`$ still holds. The support
argument itself uses only the fixed-graph multipliers.

At a nearby smaller shift let $`q'<q`$ be the new square root of
the second threshold. Multiply each high entry $`y_h>1`$ by $q'/q$
and each low entry $`y_h<1`$ by $q/q'$, keeping the ones fixed.
All demands persist. High-high and high-one products originally
above one stay above one, and for demands $m\ge2$ the ratio of
new to old thresholds is at most $(q'/q)^2$ since
$a_m=(m-1)q^2-(m-2)$. Mixed products are unchanged.
The mass of this realization, as a function of $q'$, has left
derivative at $q$ equal to
```math
\frac{T-n-2S}{q}\ge\frac{T-H_i(u)}q .
```

This exceeds the left derivative of $U_i$ in the same parameter.
For $k\ge40$ use $`(k-H_1(1))/\sqrt{15/7}>15`$. Every stable
derivative is below 11 by $w=\sqrt{4q^2-3}$. For $`12\le k<40`$,
the equality $T=U_i(c)$ and the line condition give
```math
c\ge3(.813-\beta-\xi/12)/39\gt .031.
```
Hence for $i\ge2$ the cap is locally constant, and $`H_1(1)<k`$.
For $i=1$ the cap has slope 2, while $`u=2q-2<.928`$ and
```math
\frac{k+.813-H_1(.928)}{\sqrt{15/7}}\gt 2.
```
The bounds involving $k-H_1(x)$ follow at the initial rows
and then by differentiation. This proves the strict comparison
on the left, even at a crossing of stable prices.

## 3. Applying the graph argument

We use [the moving-boundary proof](../../forward/14-line.md),
with its score $C(k)+j$ taken to be our $B=C(k)+i$. Let $Y$
be the minimum mass of our fixed graph at shift zero. We first
obtain $`Y<U_i(0)`$. This follows by monotonicity and Section 2
when $i\ge3$. If $i=1,2$ and $Y\ge U_i(0)$, apply the
[last-crossing argument](../../forward/13-growth.md) to the
same graph at each nearby smaller shift $c'$ where the comparison
is strict. With $`h=H_i(v_*)`$, $`v_*=.928,1`$ respectively,
the mass there is at least $h+(U_i(0)-h)q'/a$.
Indeed the other alternative in the concavity bound is the
stable price at $c'$, strictly above this graph's minimum.
Letting $c'\uparrow c$ gives
```math
T\ge U_i(0)+(q/a-1)(U_i(0)-h).
```
This is precisely the bound excluded in Section 1 of the
moving-boundary proof. For $i=2$ its lower bound strictly exceeds
the line or $k+1$. For $i=1$ it strictly exceeds the line in
row 12, the available two-value price in row 13, and the line or
$k+2q-2$ for $k\ge14$. The contradictions allow equality of $T$
with any of these upper bounds.

Suppose the chosen list is not made of $q,1/q$ alone. The rest of
Sections 1–5 of that proof now applies. We specify why this does
not require maximizing the score at $T$.

* In Section 1 the ordinary graph minimum is below $U_i(0)$ and
  below $k+1$. For ordinary error $`E_2<1/2`$ the replacements
  either cost strictly less at score at least $B$, or give the
  matching certificate for these same demands. The latter forces
  the two-value list by uniqueness in logarithmic coordinates.
  Thus both ordinary error bounds (1) hold and $`Y>k+\beta`$.
* Section 2 uses $T\le k+L_k$ and the non-strict upper caps
  $T\le k+2q-2$ for $i=1$, $T\le k+1$ otherwise, with the
  additional offer at $k=13$, $i=1$. This yields its inequality
  (4) with $i$ in place of $j$. In particular the ordinary score
  $B_x$ need only satisfy $B_x\ge B$.
* Sections 3–5 work on the ordinary realization with its tight
  weights, errors and $B_x$. They contradict (4), including the
  separate case $B_x=B$ at $i=1$.

Thus the remaining list uses only $q$ and $1/q$. Section 1 applied
to the **target** $M$ fixes its two multiplicities even if $`B>M`$.
This finishes the inverse classification.

## 4. Counting the ties

Assume first $`0<c\le1/8`$ and $`ck<\Lambda`$. By Section 1 there is
at most one two-value minimizer.

At a tie of the two first or the two second stable tails, $q$
respectively satisfies
```math
21q^4-12q^3-41q^2+9q+19=0,\qquad
48q^4-32q^3-56q^2+8q-1=0.
```
These follow by eliminating $w$. The polynomials are irreducible
modulo 5 and 7 respectively. One short check is to divide by
all monic linear and quadratic polynomials over the indicated
field. None gives zero remainder. A tie with $Nq+\ell/q$ would
make $q$ satisfy a nonzero quadratic or linear equation by
comparison with $k+2q-2$ or $k+4q-1/q-4$.
At the tie of the triple with $k+1$ ones we have $4q^2-5q-1=0$.
Its irrational positive root cannot satisfy
$Nq^2-(k+1)q+\ell=0$ with $`N>0`$ and $\ell\ge0$.
This excludes a third list throughout the small-shift range.

For $ck\ge\Lambda$ the stable equality theorem gives at most two.
For $c\ge1/8$, $`ck<\Lambda`$ the pair and the
ones can tie only for $j=1$, $c=1/5$. The
[moderate equality cases](moderate-ties.md) then give precisely
the stated triple tie in row 13.
