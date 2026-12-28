# Two extra optimizers and a count that usually occurs only once

The [first example](../../../reader.html#score/2699452) occurs at $M=2\,699\,452$. The least sum is $1644\sqrt2$. Most of the exact optimizers have all their entries in $(1/\sqrt2)\mathbb Z$. Exactly two do not. Writing $b^{[m]}$ for $m$ copies of $b$, they are
```math
 (3^{[8]},8^{[819]})/\sqrt8,\qquad (5^{[8]},8^{[817]})/\sqrt8 .
```
The total count is $744\,980\,657\,110\,283\,814$. Subtracting 2 gives a count that occurs at infinitely many targets. What can we say about the count **with** the two extra optimizers?

For a positive integer target $M$, let $g(M)$ be the least sum $T(x)=\sum_i x_i$ among nonnegative real vectors of arbitrary finite length with $\Phi(x)=\sum_{i\lt j}\lfloor x_ix_j\rfloor\ge M$. Let $N(M)$ count those with $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and zeros. Write $`\mu(r)=\#\{M\ge1:N(M)=r\}`$.

Let $Z(h)=A_{2,0}(h)$ be the [count on the lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) at minimum sum $n\sqrt2$ and deficit $h=n(n-1)-M$. The same lattice count recurs for infinitely many choices of $n$. The two extra optimizers can occur only for
```math
 n=h+4\ \text{even},\qquad n\ge10,\qquad M=M_n=(n-1)^2+3.
```
They occur precisely when $g(M_n)=n\sqrt2$. Call such $n$ successful. The multiplicities of 8 in the opening example become $n/2-3$ and $n/2-5$ respectively.

**Theorem 1.** Put
```math
 E=\{1,3,5,6,7\},\qquad
 \delta=\prod_{e\in E}(1+e/2-\sqrt{2e})=0.000594710918\ldots .
```
For every $\epsilon>0$,
```math
 \#\{n\text{ successful}:M_n\le X\}
   =\frac{\delta}{2}\sqrt X+O_\epsilon(X^\epsilon).
```
For all but $O_\epsilon(H^{8/9+\epsilon})$ integers $1\le h\le H$, **simultaneously for every integer** $`0\lt |a|\le Z(h)e^{-(\log h)^2}`$,
```math
 \boxed{\displaystyle
 \mu(Z(h)+a)=
 \begin{cases}
 1 & \text{if }a=2\text{ and }h+4\text{ is successful},\\[0pt]
 0 & \text{otherwise}.
 \end{cases}} \tag{1}
```
In particular, for almost every successful $n$, the count at $M_n$ occurs nowhere else. The window in (1) grows without bound. The statement leaves $a=0$ out because $\mu(Z(h))=\infty$ for every $h$.

[Section 1](#1-five-integer-comparisons) gives an exact test. [Section 2](#2-when-the-preceding-sum-is-a-mixed-radical) explains the preceding target and a first exception beyond $10^{39}$. The main difficulty in (1) is excluding other representations on integer plateaus. [Section 3](#3-a-simultaneous-exclusion-theorem-for-five-denominators) does this for all five nonintegral lattices. The [final calculation](#6-reproducing-the-finite-checks) checks the examples independently of the asymptotics.

## 1. Five integer comparisons

For $e\in E$ put $p_e=\lfloor n\sqrt{2e}\rfloor$, $j_e=p_e\bmod e$. Write $H_e(p)=e\binom m2+mj$ for $p=em+j$, $0\le j\lt e$. In the [table of increments](../../01-minimum-sum/minimum-sum-formula.md), take the **largest** increment in each residue, temporarily ignoring the extra sum needed for it.

| $e$ | $K_e(0),\ldots,K_e(e-1)$ | Largest offset in the row |
|---:|---|---|
| 1 | 2 | $5/6$ |
| 3 | 2, 1, 1 | $7\sqrt2-9$ |
| 5 | 2, 2, 3, 2, 3 | $4\sqrt{10}-12$ |
| 6 | 2, 2, 2, 2, 2, 2 | $2/5$ |
| 7 | 2, 1, 1, 1, 1, 1, 1 | $0$ |

**Exact test.** For every even $n\ge10$,
```math
 \boxed{g(M_n)=n\sqrt2\quad\Longleftrightarrow\quad
 H_e(p_e)+K_e(j_e)\le (n-1)^2+2 \quad(e\in E).} \tag{2}
```
Thus only integer square roots and arithmetic are needed. The first successful $n$ is 1644. There are 333 successful parameters with $M_n\le10^{12}$.

**Proof.** Take $n\ge1200$ first. The vector of $n$ copies of $\sqrt2$ gives $g(M_n)\le n\sqrt2$. Under the strict sum bound $T\lt n\sqrt2$, the largest numerator in row 2 is $2n-1$. Its largest attainable objective is
```math
 H_2(2n-1)+2=(n-1)^2+2=M_n-1 .
```
In each of the six rows any smaller numerator loses more than 3 in reference value, by $H_e(p)-H_e(p-1)=\lfloor(p-1)/e\rfloor$. The exceptional vector with objective 213 cannot compete. Thus (2) is sufficient. It also shows why a successful $M_n$ is the **left endpoint** of its plateau.

For necessity, fix $e\in E$, abbreviate $p=p_e,j=j_e$ and put
```math
 y=\{n\sqrt{2e}\},\quad t_e=\sqrt{2e}-e/2,\quad
 w=2p-e,\quad v=2(n-1),\quad R=w^2-2ev^2.
```
Two exact identities will also be useful for the preceding target,
```math
 \begin{aligned}
 R&=(e-2j)^2+8e\big(H_e(p)-(n-1)^2\big),\\[0pt]
 R&=4(t_e-y)\big(2(n-1)\sqrt{2e}+t_e-y\big).
 \end{aligned} \tag{3}
```
Whenever the largest increment in the residue is unavailable, $y$ is at most the largest offset in that row. Each of the five offsets in the table is smaller than $t_e$ by more than $0.013$. Hence $R>8(1199)\sqrt2(0.013)>161\ge e^2+16e$. Even the reference vector at $p$ gives $H_e(p)>(n-1)^2+2$, ruling out success. Otherwise the largest increment is available and its comparison is necessary. For $10\le n\lt1200$ even, direct substitution in the 52 families and (2) gives no success by either test.

**A sufficient condition with a small exceptional set.** Consider the box
```math
 \{n\sqrt{2e}\}>t_e\qquad(e\in E). \tag{4}
```
It implies (2) without any boundary adjustment. Indeed $R\lt0$ in each row. By (3) the required inequality is
```math
 R\le B_{e,j},\qquad B_{e,j}=(e-2j)^2+8e(2-K_e(j)).
```
This is immediate if $K_e(j)\le2$. In the two remaining cases $e=5$, $j=2,4$ and $(e-2j)^2$ is 1 or 9. The first identity in (3) gives $R\equiv(e-2j)^2\pmod{40}$, so $R\le(e-2j)^2-40$ as required.

Conversely, a success outside the box has $0\lt R\le B_{e,j}$ in some row. The second identity in (3) puts $y$ within $O(1/n)$ of $t_e$. On each dyadic interval $Y\le n\lt2Y$, the fractional parts in this coordinate have separation $\gg 1/Y$, by taking the difference of two squares in the approximation of $\sqrt{2e}$ by a rational. Thus there are only $O(\log Y)$ such exceptions up to $Y$.

As $n$ ranges over even integers, the step vector has coordinates $2\sqrt{2e}$. These and 1 are rationally independent, since the squarefree parts are distinct. By the [box counting lemma](../../../01-bounds/frequencies-and-counting-errors.md), the number of successes up to $Y$ is $\delta Y/2+O_\epsilon(Y^\epsilon)$. Substituting $Y=1+\sqrt{X-3}$ proves the first formula of Theorem 1. The same argument gives relative density $\delta$ on any fixed arithmetic progression of even $n$.

## 2. When the preceding sum is a mixed radical

The vector giving $M_n-1$ in row 2 has $n-7$ copies of $\sqrt2$, four of $\sqrt5$ and one $2/\sqrt5$. Its sum is
```math
 U_n=(n-7)\sqrt2+22/\sqrt5=n\sqrt2-\Delta,\qquad
 \Delta=7\sqrt2-22/\sqrt5>0.06.
```
**Every even $n\ge10$ in the box (4) satisfies $g(M_n-1)=U_n$.** Consequently all but $O(\log X)$ of the successful parameters with $M_n\le X$ have this mixed radical immediately before the plateau. At the preceding target the [endpoint classification](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) gives just one exact optimizer.

To prove this, recall that in row 2 only the largest increment at $2n-1$ reaches $M_n-1$ under the strict sum bound. For another row to reach it, (3) requires $R=B_{e,j}\lt0$. Only $e=5$, $j=2,4$ remain, with $R=-39,-31$ respectively. Such a row requires offset $4\sqrt{10}-12$ to attain its increment 3. Since $w>0$, (3) gives
```math
 0\lt y-t_5=\frac{-R}{2(w+\sqrt{10}\,v)}
 \le \frac{39}{4(n-1)\sqrt{10}}\lt0.003 .
```
Here $n\ge1200$ by Section 1. The saving from $n\sqrt2$ is then
```math
 \frac{y-(4\sqrt{10}-12)}{\sqrt5}\lt0.01\lt\Delta .
```
This competitor costs more than $U_n$, proving the assertion.

**The converse to the box test fails.** The first success outside (4) is
```math
 n_* = 82\,663\,163\,018\,885\,960\,316 .
```
It is also the first success for which the preceding sum differs from $U_n$. In fact, for $`p=\lfloor n_*\sqrt2\rfloor`$,
```math
 \begin{aligned}
 (2p-1)^2-8(n_*-1)^2&=1,\\[0pt]
 g(M_{n_*}-1)&=p+5/6=701\,420\,197\,499\,799\,624\,305/6 .
 \end{aligned}
```
The increment 2 in the integer row reaches $`M_{n_*}-1`$ at smaller cost than the mixed radical. It still falls one short of the new target.

**How to check minimality of this example.** By (3) it suffices to enumerate
```math
 w^2-2ev^2=R,\qquad R=B_{e,j}-8em>0,\quad m=0,1,\ldots .
```
Use the units $a+b\sqrt{2e}$ with pairs $(a,b)=(3,2),(5,2),(19,6),(7,2),(15,4)$ in the order of $E$. Each has norm 1. As in the [search for a singleton mixed-radical plateau](../../01-minimum-sum/singleton-plateaus-with-six-root-5-entries.md), the inverse step sends $(w,v)$ to $(aw-2ebv,av-bw)$. The first component stays positive because $w>\sqrt{2e}\,v$. The second strictly decreases, and becomes nonpositive only when $v^2\le b^2 R$. Thus starting with all positive solutions having $v^2\le b^2R$ and iterating forward covers every possibility. Recover $n=1+v/2$ and require the correct parity, numerator and residue. For $`1200\le n\le n_*`$ this leaves just 135 distinct parameters. Only the last passes (2). Section 6 verifies these statements and the two minimum sums at $`n_*`$.

## 3. A simultaneous exclusion theorem for five denominators

For $`d\in\{2,3,5,6,7\}`$ and $0\le j\lt d$ let $A_{d,j}(h)$ be the [stable lattice count](../../02-counts-and-inverse-questions/recurring-counts.md) at numerator residue $j$ and deficit $h$. On an integer plateau of minimum sum $k\ge12$ the count is
```math
 P(s)+Q(L),\qquad s=\binom k2-M,\qquad L=2s-k .
```
Here $P$ counts partitions into positive triangular numbers and $Q$ is the [correction for the sum constraint and half-integer entries](counts-that-occur-twice.md). It vanishes for $L\lt-1$ and is positive otherwise.

**Theorem 2.** Fix $d,j$ as above. For every $\epsilon>0$, at most $O_\epsilon(H^{8/9+\epsilon})$ integers $1\le h\le H$ admit **any** integers $s\ge0$, $L\ge-1$ with
```math
 \boxed{\big|A_{d,j}(h)-P(s)-Q(L)\big|
       \le A_{d,j}(h)\exp\big(-(\log h)^2\big).} \tag{5}
```
The theorem includes exact equality. It imposes no minimum-sum condition on $(s,L)$ and counts each exceptional $h$ once, regardless of the number of possible offsets. It also holds with $Q$ omitted.

The proof uses a common size parameter $W$. If the two summands are both significant, their parameters differ by $O(H^{8/9})$. We **fix this difference**. On each of $O(\log H)$ intervals the logarithm of their ratio then changes by at most 1. After a change of variables the graph describing possible equalities approaches the logarithm of a sum of two exponentials. Even when one summand is much smaller, a polynomial change of coordinates retains a nonalgebraic limit. Section 4 uses this fact to bound the number of indices for each fixed difference.

### A common parameter and a spacing estimate

Use the [expansion to arbitrary order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and the [estimate for the subtracted part of the correction](counts-that-occur-twice.md#2-necessary-conditions-for-another-choice-of-parameters-to-give-the-same-count). For every fixed precision $K$ the logarithms in the following table equal $f_i(W)+O_K(W^{-K})$ as $W$ tends to infinity.

| Count | $i$ | $W$ |
|---|---:|---|
| $A_{d,j}(h)$ | $d$ | $2dh-j(d-j)$ |
| $P(s)$ | 1 | $2s$ |
| $Q(L)$ | 4 | $4L$ |

The functions $f_i$ are finite sums of powers, logarithms and constants. Put
```math
 A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad C=3(A/2)^{2/3},\qquad
 \ell_i=L_i(2/A)^{2/9}.
```
Then
```math
 f_i(w)=Cw^{1/3}-\ell_i w^{2/9}+O_K(w^{1/9}).
```
The displayed remainder in this **smooth function** has derivative of order $m$ bounded by $O_{K,m}(w^{1/9-m})$. We never differentiate the error in a discrete count. All seven $\ell_i$ are distinct by the [interval bounds for the second coefficients](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts). The expansions are independent of the residue $j$.

Work on $H\le W\lt2H$ for the count at the center of (5), now denoted by $Z$. In this range the relative window is $O_K(H^{-K})$ for every fixed $K$. We will use the following observation twice. If $i\ne l$, $u\asymp H$ and
```math
 b(u)=f_l(u+D)-f_i(u)=O(\log H),\qquad u+D\asymp H,
```
then
```math
 \begin{aligned}
 D&=\big(3(\ell_l-\ell_i)/C+o(1)\big)u^{8/9},\\[0pt]
 b'(u)&=\big(-8(\ell_l-\ell_i)/9+o(1)\big)u^{-7/9}.
 \end{aligned} \tag{6}
```
Indeed the leading terms give $u+D\sim u$, then the mean value theorem gives $D=O(H^{8/9})$. Expanding the leading term to first order in $D$ gives the first line. In the derivative, shifting $Cw^{-2/3}/3$ contributes $-2(\ell_l-\ell_i)u^{-7/9}/3$ to leading order. Differentiating the second terms contributes $-2(\ell_l-\ell_i)u^{-7/9}/9$. For the same $D$, any two admissible $u$ have ratio tending uniformly to 1 by the first line. Thus the derivative estimate holds throughout the interval between them, by the same expansion there.

In particular, for two distinct indices $i,l$, at most $O(H^{8/9})$ integer pairs of parameters of size $\asymp H$ have logarithms within $O(1/H)$ of each other. There are $O(H^{8/9})$ choices of the integer $D$, and for each choice the derivative bound confines $u$ to length $O(H^{-2/9})$. The discrete errors are absorbed in $O(1/H)$.

If the smaller summand in (5) is at most $Z/H$, the larger has logarithm within $O(1/H)$ of $\log Z$. Its parameter is asymptotic to $W$ by the leading term. Since $d\ne1,4$, this case contributes only $O(H^{8/9})$ indices. The same argument works for a single summand, including any other stable column with a different denominator parameter.

### Fixing the difference of the two parameters

Now each summand exceeds $Z/H$, so both parameters are asymptotic to $W$. Put $u$ equal to the parameter of the larger summand and $u+D$ to that of the smaller. Their indices $(i,l)$ are $(1,4)$ or $(4,1)$. By the table and (5),
```math
 \begin{aligned}
 -\log(2H)&\le b(u)=f_l(u+D)-f_i(u)\le 1,\\[0pt]
 f_d(W)&=f_i(u)+\log(1+\exp b(u))+O_K(H^{-K}).
 \end{aligned} \tag{7}
```
All parameters are integers. By (6) there are $O(H^{8/9})$ possible $D$. For each $D$, divide the range of $b(u)$ into intervals of length at most 1. In each nonempty interval choose one admissible $u_0$ and write
```math
 u=u_0+H^{7/9}x,\qquad \lambda=\exp b(u_0),\qquad
 (2H)^{-1}\le\lambda\le e .
```
By (6), $x$ lies in a fixed compact interval $I$. For a fixed $u,D$, (7) permits at most one integer $W$ since $f_d'\asymp H^{-2/3}$. It remains to count the distinct $u$ in this interval.

## 4. A bounded number of intersections on each short interval

Use the increasing inverse of $f_d$ near the arguments in (7), and put
```math
 B(u)=f_d^{-1}(f_i(u)),\qquad
 R(u)=f_d^{-1}\big(f_i(u)+\log(1+\exp b(u))\big).
```
At our points $W=R(u)+O_K(H^{2/3-K})$. We first describe the limit of the graph and then prove that each interval of $b$ contributes $O_\epsilon(H^\epsilon)$ points.

### Keeping the smaller summand visible

As $H$ grows pass to any subsequence such that $u_0/H\to a\in[1/2,3]$ and $`\lambda\to\lambda_*\in[0,e]`$. Throughout this argument convergence on $I$ holds together with every fixed number of $x$ derivatives. We have
```math
 b(u)-b(u_0)\longrightarrow \kappa x,\qquad
 \kappa=-\frac89(\ell_l-\ell_i)a^{-7/9}\ne0 .
```
For the first derivative use (6) on the whole fixed $x$ interval, where $u/u_0\to1$. For derivatives of order $m\ge2$, the difference of the two leading terms and the individual second terms give $b^{(m)}(u)=O_m(H^{2/9-m})$. Multiplying by $H^{7m/9}$ gives $o(1)$.

Let $B_7(u)$ be the Taylor polynomial of degree 7 of $B$ at $u_0$. The graph to use for testing polynomial relations is
```math
 Y_H(x)=\frac{R(u)-B_7(u)}{\lambda H^{2/3}}.
```
We claim
```math
 Y_H(x)\longrightarrow \frac{3a^{2/3}}{C}
 \begin{cases}
 \log(1+\lambda_* e^{\kappa x})/\lambda_* & \lambda_*>0,\\[0pt]
 e^{\kappa x} & \lambda_*=0 .
 \end{cases} \tag{8}
```
Indeed $H^{-1/3}f_i(Ht)$ and $H^{-1/3}f_d(Ht)$ tend smoothly to $Ct^{1/3}$ on compact positive intervals. The derivative of the limit is bounded away from zero there, so their local inverses also converge smoothly. Hence $B^{(m)}(u)=O_m(H^{1-m})$. Taylor's formula gives
```math
 B(u)-B_7(u)=O(H^{1-2\cdot8/9})=O(H^{-7/9})
```
with all fixed $x$ derivatives, using the derivative bound directly for orders above 7. This is $o(\lambda H^{2/3})$ even when $\lambda$ is smallest.

For the remaining term let $J(u)=\log(1+\exp b(u))$. Then
```math
 \frac{R(u)-B(u)}{\lambda H^{2/3}}
 =\frac{J(u)}{\lambda}\int_0^1
 H^{-2/3}(f_d^{-1})'\big(f_i(u)+tJ(u)\big)\,dt .
```
The rescaled inverse derivative tends smoothly to $3a^{2/3}/C$. The other factor is $\log(1+\lambda\exp(b(u)-b(u_0)))/\lambda$, smooth through $\lambda=0$ after taking its limit. This proves (8). In particular $R(u)/H$ has uniformly bounded $x$ derivatives of every fixed order.

### An integer determinant followed by a polynomial substitution

We give the details because subtracting a Taylor polynomial before taking the integer determinant could lose integrality. Choose an integer degree $q\ge1$ and all monomials $u^p W^r$ with $p+r\le q$. Put
```math
 m=(q+1)(q+2)/2,\qquad U=q(q+1)(q+2)/3,\qquad V=m(m-1)/2 .
```
Divide $I$ into intervals of length at most $\Delta=\eta H^{-U/V}$ with a sufficiently small constant $\eta>0$. In one interval choose any $m$ points. Their evaluation determinant is an integer. Dividing each column by $H^{p+r}$ produces samples of
```math
 (u/H)^p(R(u)/H)^r
```
with errors $O_q(H^{-K-1/3})$. The functions have uniformly bounded derivatives through order $m-1$. The distinct $x$ values are separated by at least $H^{-7/9}$, so replacing the columns by Newton divided differences amplifies the errors by at most $O_m(H^{7(m-1)/9})$. For sufficiently large $K$ the divided differences are bounded. Restoring the Vandermonde product and the column factors bounds the original determinant in absolute value by
```math
 O_q(H^U\Delta^V)=O_q(\eta^V)\lt1 .
```
Thus it vanishes. As in the [fixed-degree determinant argument](upper-bounds-on-finite-multiplicities.md#3-a-fixed-upper-bound-on-the-number-of-integer-points-in-a-short-interval), either the interval has fewer than $m$ points or some nonzero polynomial of degree at most $q$ vanishes on **all** its $(u,W)$.

Only now substitute
```math
 u=u_0+H^{7/9}x,\qquad W=B_7(u)+\lambda H^{2/3}y .
```
This invertible polynomial substitution gives a nonzero polynomial $F(x,y)$ of degree at most $7q$. Normalize its largest absolute coefficient to 1. At each lattice point in this interval, (7) gives
```math
 F(x,Y_H(x))=O_q(H^{1-K}).
```
Indeed the vertical error is $O_K(H^{-K}/\lambda)$ and both coordinates remain bounded.

**Uniform bound on the number of points.** None of the limiting graphs in (8) satisfies a nonzero polynomial relation on an interval. A relation would extend by real analyticity to the entire real line. As $\kappa x\to-\infty$ the ordinate is positive and decays exponentially. Dividing out the smallest power of the ordinate in the polynomial would force a nonzero polynomial in $x$ alone to tend to zero.

For the compact family of limits in (8), normalized polynomials of degree at most $7q$ and points $x\in I$, there exist $J_0$ and $c>0$ such that some derivative of order at most $J_0$ of the composition has absolute value at least $c$. Otherwise compactness would give a limiting composition with every derivative zero at a point, contradicting analyticity and the preceding paragraph. By (8) the same conclusion holds with $c/2$ for the actual graphs for large $H$. The derivatives through order $J_0+1$ are uniformly bounded. The choice of $J_0$ uses only the limits, so we may now fix $K>m+J_0+3$ in all the expansions.

If the interval contained $J_0+1$ points, the divided difference of order $r\le J_0$ at its first $r+1$ such points would be $O_q(H^{1-K+7r/9})$. By the mean value theorem for divided differences the corresponding derivative is $o(1)$ somewhere in the interval. Moving each estimate to the first point costs $O_q(\Delta)$, a contradiction. This bounds the number of points per interval in terms of $q$ only.

Finally $U/V=8/(3(q+3))$ can be made smaller than $\epsilon/2$. The $O(H^{8/9})$ differences, $O(\log H)$ intervals for $b$ and $O_q(H^{U/V})$ short intervals together give $O_\epsilon(H^{8/9+\epsilon})$ exceptional indices. Summing over dyadic ranges of $W$ proves Theorem 2.

## 5. Returning to the two extra optimizers

Apply the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) to the whole window in (1), whose lower endpoint tends to infinity. The bounded counts on positive offsets and the finitely many small targets eventually contribute nothing. Theorem 2 excludes integer plateaus outside its exceptional set. For a stable column of parameter $d\ne2$ use the single-summand estimate after (6).

For parameter 2 the two residue columns have $W=4h'$ and $W=4h'-1$. Distinct $W$ near $4h$ give logarithmic separation $\gg H^{-2/3}$ on a dyadic interval of size $H$, by the common smooth expansion and the mean value theorem. This exceeds both the relative window and any correction of 2 divided by the count. Thus $W=4h$ is required. This forces residue 0 and $h'=h$. This last step is specific to parameter 2. For other denominators, [mirror columns](comparing-mirror-sequences.md) can have the same $W$, and Theorem 2 makes no assertion about their separation.

At $W=4h$ the uncorrected count is exactly $Z(h)$, so a nonzero offset must be 2. The [classification of the two extra optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) forces the single candidate $M_{h+4}$, and Section 1 tests precisely whether it occurs. This proves (1).

**Counting by deficit or by count.** It follows that
```math
 \#\{1\le h\le H:\mu(Z(h)+2)=1\}
  =\frac{\delta}{2}H+O_\epsilon(H^{8/9+\epsilon}).
```
The number of distinct counts at most $Y$ arising at successful parameters and occurring exactly once over all targets is
```math
 \frac{\delta}{8}T+O_\epsilon(T^{8/9+\epsilon}),\qquad
 T=(\log Y/C)^3 .
```
Indeed $W=4h$ gives the cutoff $h=T/4+O(T^{8/9})$ by the first two terms of the expansion. The corrected counts on the even subsequence are strictly increasing by the [two-step injection](../02-counts-on-a-plateau/injections-and-step-sizes.md). The exceptional indices in (1) affect the answer by at most the stated error.

## 6. Reproducing the finite checks

Run the following Python code at the project root with Python 3.10 or later and assertions enabled. The [minimum-sum program](../../../lab/math_ai/theory/prices.py) compares sums of radicals exactly. The checks of the first example and of $`n_*`$ do not use any estimate for the number of exceptions in Theorem 2.

```python
import sys
from fractions import Fraction
from math import isqrt

sys.path.insert(0, 'lab')
from math_ai.theory.prices import H, grid, price, query
from math_ai.theory.counts import sqrt2_count

K = {1: (2,), 3: (2, 1, 1), 5: (2, 2, 3, 2, 3),
     6: (2,)*6, 7: (2, 1, 1, 1, 1, 1, 1)}
units = {1: (3, 2), 3: (5, 2), 5: (19, 6), 6: (7, 2), 7: (15, 4)}

def success(n):
    for e, row in K.items():
        p = isqrt(2*e*n*n)
        if H(e, p) + row[p % e] > (n-1)**2 + 2:
            return False
    return True

def direct(n):
    return grid(query((n-1)**2 + 3)[2]) == (2, 2*n)

for n in range(10, 1200, 2):
    assert not direct(n) and not success(n)

hits = [n for n in range(10, 10**6 + 1, 2) if success(n)]
assert len(hits) == 333 and hits[0] == 1644 and direct(hits[0])
assert sqrt2_count(0, 1640) + 2 == 744980657110283814
assert query(2699451)[2] == price([((2, 2), 1637), ((22, 5), 1)])

limit = 82663163018885960316
seen = set()
for e, (a, b) in units.items():
    assert a*a - 2*e*b*b == 1
    for j, k in enumerate(K[e]):
        bound = (e-2*j)**2 + 8*e*(2-k)
        for R in range(bound, 0, -8*e):
            for v in range(1, isqrt(b*b*R) + 1):
                w = isqrt(2*e*v*v + R)
                if w*w - 2*e*v*v != R:
                    continue
                while v <= 2*(limit-1):
                    n = 1 + v//2
                    if v % 4 == 2 and n >= 1200:
                        p = isqrt(2*e*n*n)
                        if p % e == j and 2*p-e == w:
                            seen.add(n)
                    w, v = a*w + 2*e*b*v, a*v + b*w

assert len(seen) == 135 and max(seen) == limit
assert [n for n in sorted(seen) if success(n)] == [limit]
assert direct(limit)
p = isqrt(2*limit*limit)
assert (2*p-1)**2 - 8*(limit-1)**2 == 1
cost = query((limit-1)**2 + 2)[2]
assert cost == ((1, Fraction(6*p+5, 6)),)
print(len(hits), hits[0], len(seen), limit, cost)
```
