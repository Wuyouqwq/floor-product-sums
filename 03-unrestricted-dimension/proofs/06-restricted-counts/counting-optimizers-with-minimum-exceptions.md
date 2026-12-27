# Counting exact optimizers that attain the minimum number of exceptions

We count only exact optimizers with coordinate sum $g(M)$ and sum of floored pairwise products $M$, ignoring zeros and permutations. The number of exceptions is the number of positive entries left after removing all copies of one most frequent positive value. Write $E(M)$ for the minimum number of exceptions and $K_E(M)$ for the number of exact optimizers with exactly $E(M)$ exceptions. If no exact optimizer exists, set $K_E(M)=0$.

The number of exceptions counts **entries**, while the number of distinct positive values counts **different values**. Below, $C_{=3}(M)$ counts optimizers with exactly three exceptional entries. Such optimizers may have four distinct positive values. When $E(M)=3$ this count equals $K_E(M)$. We write $K_3(M)$ separately for the [number of optimizers with at most three distinct positive values](counting-with-at-most-three-values.md), with no restriction on their multiplicities.

For example, at [M = 2713](../../../reader.html#score/2713) the minimum sum is $106/\sqrt2$. Divide all numerators by $\sqrt2$. We list only the numerators different from 2 and complete the sum with copies of 2. The four optimizers attaining the minimum number of exceptions are
```math
 (1,3,14),\qquad (3,6,13),\qquad (4,9,11),\qquad (5,7,12).
```
All four have exactly four distinct positive values. Among all exact optimizers, [exactly one](root-2-unique-restricted-optimizer.md) has at most three distinct positive values, with 45 copies of 2, 13 copies of 1 and one 3 as numerators. Thus for the same target we have $E=3,\ K_E=4$, while under the restriction to at most three distinct positive values the minimum number of exceptions is $R_3=14$ and the count is $K_3=1$.

We can check the first four optimizers directly. By the [remainder bound for the square-root-of-2 lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), the sum of the numerators other than 2 is at most $2\cdot43+2=88$, so there are at least 9 copies of 2. With at most three exceptions the only possible mode among numerators is 2. Enumerate at most three numerators $b_i$ different from 2. Their sum must be even, and the deficit condition is
```math
 \sum_i b_i(b_i-2)+2\sum_{i \lt l}(b_i b_l\bmod 2)=4\cdot43.
```
Each term satisfies $b_i(b_i-2)\ge-1$, so it suffices to try $1\le b_i\le14$. Taking the values in nondecreasing order gives exactly the four optimizers above.

**Results.** On a set of targets of natural density 1,
```math
E(M)=3,\qquad K_E(M)=M^{1/4+o(1)}.
```
Summing over all targets gives
```math
\boxed{\begin{aligned}
\sum_{M\le X}K_E(M)&\sim C_1 X^{5/4},& C_1&=0.198384526023\ldots,\\[0pt]
\sum_{M\le X}K_E(M)^2&\sim C_2 X^{3/2},& C_2&=0.058577057163\ldots .
\end{aligned}}
```
The first line counts all qualifying optimizers. The second counts ordered pairs of them for the same target, allowing the two to coincide. See (5) and (16) for the exact constants.

Choose a target uniformly among the first $X$ targets. Then $K_E(M)/M^{1/4}$ converges in distribution to a positive random variable $Z$ with an absolutely continuous law. Taking the first two moments in (14) gives
```math
\mathbb E Z=\tfrac54 C_1\approx0.247980657529,\qquad
\operatorname{Var}(Z)=\tfrac32 C_2-(\tfrac54 C_1)^2\approx0.026371179236.
```
Every fixed positive moment also converges, and the limiting distribution satisfies $\Pr(Z\le u)\sim A u^2$ near zero, as shown in (17). Restricting the sample to targets with an exact optimizer leaves the limit unchanged.

When the minimum sum is an integer, we must count optimizers for both possible modes. Counting only those with mode 1 misses about $0.011869196326$ of the constant $C_1$ and also misses the cross term in the second moment.

## 1. Three distinct scales

Write $T=g(M)$ and let $F(T^-)$ denote the largest sum of floored pairwise products among vectors of sum strictly less than $T$. By the [general formula](../../01-minimum-sum/minimum-sum-formula.md),
```math
T=\sqrt{2M}+O(1),\qquad
\Delta=T^2-2M=\sum_i x_i^2+2\sum_{i \lt k}\{x_ix_k\}
\le\sqrt8\,T+O(1).
```
For the last estimate it suffices to take $(\lceil\sqrt2T\rceil-1)/\sqrt2$, which is strictly less than $T$. We first consider the zero-offset case with sufficiently large minimum sum.

**The mode with at most three exceptions.** Let the mode be $x$. The remaining entries sum to at most $\sqrt{3\Delta}=O(\sqrt T)$, so the copies of the mode account for more than half the total sum. If $x^2$ is nonintegral, multiply all copies of $x$ by the same number slightly below 1 and divide the remaining entries by that number. The floored products of pairs of modal entries are unchanged, the cross products are unchanged, and the floored products of all remaining pairs do not decrease. Thus the objective does not decrease while the coordinate sum strictly decreases, a contradiction. Hence $x^2$ is an integer.

Since $\Delta\ge x(T-O(\sqrt T))$, we have $x\le\sqrt8+o(1)$. By the [classification of real optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), when the minimum sum is $p/\sqrt d$ the ordinary optimizers lie on the $1/\sqrt d$ lattice. Since all $d=2,3,5,6,7$ are squarefree, $x$ is an integer multiple of $\sqrt d$. Only for $d=2$ do we still need to rule out $x=\sqrt8$. In that case
```math
\Delta\ge xT-3x^2/4=2p-6,
```
but the [estimate for the preceding candidate on the square-root-of-2 lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) gives $M\ge H_2(p-1)+3$, so $\Delta\le2p-15/2$. In each of the two exceptional off-lattice optimizers, two distinct positive values have multiplicity greater than 3.

Optimizers on an integer plateau lie on the half-integer lattice, so the mode can only be 1 or 2. If the mode is 1 and some entries are nonintegral half-integers, there must be at least two such entries. Their pairings with each 1 contribute at least 2 extra to $\Delta$, giving $\Delta\ge3(T-O(\sqrt T))$, which is impossible.

**A common description with seven denominators.** Take $d=1,\ldots,7$. When the mode is $\sqrt d$, put $p=T\sqrt d$, $p=dn+j$, $H_d(p)=d\binom n2+nj$ and $h_d=H_d(p)-M$. Write each exceptional entry as $b_i/\sqrt d$. For integer minimum sum $k$ consider both
```math
(d,p)=(1,k),\ (4,2k),\qquad h_4=h_1-\lfloor k/2\rfloor .
```
Here $d=4$ simply encodes mode 2. The minimum sum remains the same integer $k$.

Let $B_{d,j}(h)$ be the number of unordered triples of positive integers satisfying the following conditions, with each $b_i\ne d$ and repetitions allowed.
```math
\begin{aligned}
W&=b_1+b_2+b_3\equiv j\bmod d,\\[0pt]
h&=H_d(W)-\sum_{i \lt l}\lfloor b_i b_l/d\rfloor .
\end{aligned}                                                        \tag{1}
```
Let $r_i=b_i\bmod d$ denote the least nonnegative residues. Completing the squares gives
```math
\sum_i(2b_i-d)^2
=8dh+3d^2-4j(d-j)-8\sum_{i \lt l}(r_i r_l\bmod d).                       \tag{2}
```
Since $h_d=O(T)$, each triple of numerators in (1) has sum $O(\sqrt T)$. We can always complete the sum with $(p-W)/d$ copies of numerator $d$, and the positive value added is necessarily the unique mode. Thus the count $C_{=3}(M)$ of optimizers with exactly three exceptions is the corresponding $B_{d,j}(h_d)$, or the sum of two such terms on an integer plateau.

**Deficit, minimum sum and target.** For $`d\in\{1,2,3,5,6,7\}`$ and each fixed $j$,
```math
B_{d,j}(h)=h^{1/2+o(1)}\qquad(h\to\infty).                            \tag{3}
```
For the upper bound, fix one coordinate in (2) and use the bound of four times the divisor function for the number of representations as a sum of two squares. Count the case of zero remaining sum of squares separately once. This upper bound also holds for $d=4$.

- For $d=3,5,6,7$ the lower bound follows from Section 4 of the [three-entry theorem for large deficits](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). All three numerators in that construction exceed $d$.
- For $d=1$ take a representation of $8h+3$ as a sum of three squares. All three roots are odd. Set $b_i=(1+|t_i|)/2$.
- For $d=2$ take a representation of $4h+1+j$ as a sum of three squares and set $b_i=1+|t_i|$. Exactly $1+j$ roots are odd, so there are $2-j$ odd numerators. Direct substitution into (2) gives (1).

In the last two cases the integers $N$ are congruent to 1 or 2 modulo 4 or to 3 modulo 8. By [Gauss's primitive three-square formula, Dirichlet's class number formula and Siegel's theorem, EPFL notes, pp. 23–24](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/SPE-Chap1.pdf#page=17), the number of primitive ordered signed representations is $N^{1/2+o(1)}$. This also holds for $N$ with square factors. Writing the relevant discriminant as a fundamental discriminant times $f^2$, the product of the extra Euler factors lies in the range $N^{\pm o(1)}$. Excluding representations in which some root has absolute value 1 costs only $O_\epsilon(N^\epsilon)$. Taking absolute values and disregarding order loses at most a factor of 48. This completes (3).

The [count for exactly two exceptions](../05-values-and-exceptions/minimum-two-exceptions.md) and the [count for one exception](../05-values-and-exceptions/minimum-one-exception.md) show that only $O(X/\sqrt{\log X})$ targets have $E\le2$. On the other hand, positive-offset plateaus cover only $O(\sqrt X)$ targets, each with bounded total count. By (3), on a zero-offset plateau a target with $E>3$ must have standard deficit in a fixed finite interval. By the [counting law on plateaus](../../02-counts-and-inverse-questions/recurring-counts.md), for $d=3,5,6,7$ these targets have a uniformly bounded total count. On the integer and square-root-of-2 lattices the triangular number theorem and the three-square construction above already give at most three exceptional entries. Thus the contribution from $E>3$ to the unnormalized sum for any fixed positive moment is only $O(\sqrt X)$.

Each standard plateau has at most $O(1+T^{1-\epsilon})$ targets with $h_d<T^{1-\epsilon}$. Also $h_d=O(T)$. Thus on a set of density one, $h_d=T^{1+o(1)}=M^{1/2+o(1)}$ and $E=3$. Combining this with (3) gives $K_E(M)=M^{1/4+o(1)}$. Here and below the standard deficit on integer plateaus means $h_1$.

## 2. The leading term in the sum of counts from a volume estimate

First count $C_{=3}$ regardless of whether three is the minimum number of exceptions. For fixed $d,j$ sum (2) over deficits $h\le H$. Take the positive octant of a ball of radius $\sqrt{2dH}$. The congruence on the sum of the three numerators retains a fraction $1/d$, and disregarding order divides the count by a further factor of 6. Hence
```math
\sum_{h\le H}B_{d,j}(h)=\frac{\pi(2d)^{3/2}}{36d}H^{3/2}+O(H+1)
\qquad(H\ge0).                                                       \tag{4}
```
More precisely, translating the center of the ball and including the constant term for each residue triple affects only a boundary layer of bounded thickness. For each lattice coset modulo $d$, compare the volume using cubes of side $d$. The error is $O(H+1)$. Removing points with numerator $d$ and correcting for points with two equal coordinates are also within this error.

Let
```math
\begin{gathered}
\mathcal D=\{1,2,3,5,6,7\},\quad a_d=(\sqrt d-1)/2,\quad c=\sqrt2-1/2,\\[0pt]
e(d)=d\ (d\ne4),\quad e(4)=1,\qquad m_d=\sqrt{e(d)},\\[0pt]
Q_d(z)=\prod_{\ell\in\mathcal D\setminus\{e(d)\}}
[1-\sqrt\ell(z-a_\ell)]_0^1,\quad
c_0=\frac{\pi}{3\cdot2^{5/4}} .
\end{gathered}
```
Square brackets denote truncation to $[0,1]$. The first-moment constant is
```math
\boxed{C_1=\frac45 c_0\sum_{d=1}^7 m_d\sqrt d
  \int_{a_d}^c \sqrt{z-a_d}\,Q_d(z)\,dz.}                               \tag{5}
```

To check the weight of each lattice, let $T$ range over $p/\sqrt{e(d)}$. By the [distribution of the error in the minimum sum](../../../01-bounds/error-distribution.md), the largest sum of floored pairwise products for coordinate sums strictly below $T$ is
```math
F(T^-)=T^2/2-(1/2+V_d(T))T+O(1),\quad
V_d(T)=\min\left(c,\min_{\ell\ne e(d)}
\left(a_\ell+\frac{\{T\sqrt\ell\}}{\sqrt\ell}\right)\right).
```
The inner minimum ranges only over $\mathcal D$. This is because the current lattice must move back one step and $\min_{\ell\in\mathcal D}(a_\ell+1/\sqrt\ell)=c$. Replace the fractional parts by independent uniform variables on $[0,1]$ and call the resulting random variable $V_d$. Its tail probability at $z<c$ is $Q_d(z)$. These fractional parts are jointly equidistributed along any fixed arithmetic progression of numerators. See the [derivation of the frequencies of minimum sums](../../../04-computations/plateau-and-mixed-radical-frequencies.md).

The largest deficit on this plateau is $T(V_d(T)-a_d)+O(1)$. If it is negative, take the positive part in (4) and count the bounded negative deficits separately at a cost of $O(1)$. The term $d=4$ contributes to the leading order only when an integer plateau extends down to $h_1\ge k/2+O(1)$. Set $Y=\sqrt{2X}$. We need count minimum sums only up to $Y$, since candidates within a bounded distance of the boundary contribute at most $O(Y^{3/2})$ in all. Averaging by equidistribution with weight $T^{3/2}$, (4) gives
```math
\sum_{M\le X} C_{=3}(M)=
\frac25Y^{5/2}\sum_{d=1}^7 m_d\frac{\pi(2d)^{3/2}}{36d}
\mathbb E (V_d-a_d)_+^{3/2}+o(Y^{5/2}).
```
Integrating the tail probability to compute the expectation gives (5).

**Why can we discard targets with fewer exceptions?** Density zero alone does not suffice for a weighted sum. Let $r_3(n)$ denote the number of ordered signed representations as a sum of three squares. We have the elementary estimate
```math
\sum_{0\le n\le H}r_3(n)^2\ll(H+1)^2 .
```
Put $L=1+\sqrt H$. Write $u,v$ for the sum and difference of two equal-norm vectors. Then $u\cdot v=0$ and all coordinates are $O(L)$. The case $u=0$ gives only $O(L^3)$ pairs. Otherwise write $u=t u_0$, with $u_0$ primitive and largest absolute coordinate $m$, which we may take to be the third. Modulo $m$ the first two coordinates of $v$ must lie in the kernel of a surjective linear form. There are exactly $m$ residue pairs, and the third coordinate is then determined. Thus $v$ has only $O(L^2/m)$ choices. There are $O(m^2)$ choices for $u_0$ and $O(L/m)$ for $t$. Summing over $m\ll L$ gives $O(L^4)$.

Applying this bound to the finitely many residue triples in (2), the sum of squares on each plateau is $O(T^2)$, so $\sum_{M\le X}C_{=3}(M)^2\ll X^{3/2}$. By the Cauchy–Schwarz inequality, the sum of $C_{=3}$ over targets with $E\le2$ is $O(X^{5/4}/(\log X)^{1/4})$. For these targets each $K_E$ is at most $O_\epsilon(T^\epsilon)$, since it suffices to fix the residues of at most two exceptional numerators and apply the two-square representation bound. Section 1 already handles $E>3$. Thus replacing $C_{=3}$ by $K_E$ leaves (5) unchanged.

## 3. An explicit construction of the limiting distribution

For the first moment alone the previous section suffices. We now retain the fluctuations in the number of lattice points on the same sphere.

For $`r=(r_1,r_2,r_3)\in\{0,\ldots,d-1\}^3`$ with $\sum r_i\equiv j\bmod d$ write
```math
h_0(r)=H_d(\sum r_i)-\sum_{i \lt l}\lfloor r_ir_l/d\rfloor,\qquad
\phi_r(x)=d\binom x2+rx
```
(The subscript of $\phi$ is a single residue.) Substituting $b_i=r_i+dx_i$ into (1) gives exactly
```math
P_r(x)=h_0(r)+\sum_i\phi_{r_i}(x_i)=h.                                  \tag{6}
```

Take a random compatible system of integer residues $U$. That is, for each prime $`\ell`$ independently draw a sequence of uniform base-$`\ell`$ digits. Its first $k$ digits give $U\bmod\ell^k$, and the residues for composite moduli are assembled by the Chinese remainder theorem. Define
```math
\begin{aligned}
\sigma_{r,\ell}(U)
 &=\lim_{k\to\infty}\ell^k\Pr_x(P_r(x)\equiv U\bmod\ell^k),\\[0pt]
\sigma_r(U)&=\prod_\ell\sigma_{r,\ell}(U),\\[0pt]
S_{d,j}(U)&=\frac1{d^2}\sum_{r:\ \sum r_i\equiv j\bmod d}\sigma_r(U).
\end{aligned}                                                          \tag{7}
```
The first line uses independent uniform $x_i\bmod 2\ell^k$, retaining the factor 2 to accommodate the integer-valued polynomial $\binom x2$. All residue triples in the same $S_{d,j}$ use **the same** $U$. Below we prove that (7) exists and that $S_{d,j}>0$ almost surely, with mean 1.

**Sampling $Z$.**

1. Jointly draw the lattice parameter $d\in\mathcal D$ for the minimum sum and a real number $z$. Use the following element of joint probability in row $d$,
   $`\displaystyle \sqrt d\,Q_d(z)\,\mathbf 1_{a_d \lt z \lt c}\,dz .`$
   The integrals over the rows sum to 1. These are also the lattice densities in the [distribution of the error in the minimum sum](../../../01-bounds/error-distribution.md).
2. For $d>1$ independently draw uniform $j\bmod d$ and $U$ and set
   $`\displaystyle Z=c_0\sqrt{d(z-a_d)}\,S_{d,j}(U).`$
3. On integer plateaus $d=1$, draw a uniform $`j_4\in\{0,2\}`$ and two independent copies $U,U'$ of the residue system, all independently. Set
   $`\displaystyle Z=c_0\left(\sqrt z\,S_{1,0}(U) +2\sqrt{(z-1/2)_+}\,S_{4,j_4}(U')\right). \tag{8}`$

Conditional on the discrete parameters and the residue systems, each row gives a strictly increasing, piecewise smooth function of $z$ whose derivative is bounded below almost everywhere by a positive constant that may depend on the given parameters. Thus the resulting distribution is absolutely continuous and has no atom at zero.

### Convergence of the product of local factors

Write $\mathrm e(t)=\exp(2\pi i t)$. Define
```math
G_r(a,q)=\mathrm e(ah_0(r)/q)
 \prod_{i=1}^3\left(\frac1{2q}\sum_{x\bmod2q}\mathrm e(a\phi_{r_i}(x)/q)\right),
\qquad
S_{r,Q}(h)=\sum_{q\le Q}\ \sum_{a\bmod q}^*G_r(a,q)\mathrm e(-ah/q).
\tag{9}
```
The star restricts the sum to $(a,q)=1$, including the constant term $q=1,a=0$. Even after adding a linear phase $bx/(2q)$, each one-dimensional sum has absolute value at most $\sqrt{(d,q)/q}$. To see this, square the absolute value and sum by differences $s$ between the indices. Only differences with $q\mid ds$ contribute. Thus $|G_r(a,q)|\ll_d q^{-3/2}$. Distinct reduced frequencies are orthogonal for random $U$, so
```math
\sum_q\sum_a^*|G_r(a,q)|^2<\infty,\qquad
S_{r,Q}(U)\ \text{has a mean-square limit}.
```

Orthogonality modulo $\ell^k$ shows that the first line of (7), truncated at level $k$, is exactly the sum in (9) restricted to $q=1,\ell,\ldots,\ell^k$. At a fixed prime this series converges absolutely. Its limit is nonnegative with mean 1 and variance $O_d(\ell^{-2})$. By the Chinese remainder theorem, multiplying the local sums for distinct primes gives all terms with the corresponding denominators. For odd $q$ the integer-valued polynomial has period $q$ modulo that denominator, so the extra factor 2 in $2q$ does not affect the factorization. Thus the product in (7) equals the mean-square limit of (9). Almost surely it is also an ordinary infinite product. Subtracting one from each factor gives independent centered variables with summable variances, so their sum converges almost surely and the sum of their squares is almost surely finite. Taking logarithms in the tail shows that the product is positive whenever every local factor is positive.

For each row there is at least one triple $r$ for which every local factor is positive. For $d>1$ take $(0,1,j-1\bmod d)$, and for $d=1$ take the zero triple.

- For odd primes $\ell\nmid d$, complete the squares in (6) modulo $\ell$ to obtain a sum of three squares. Fix one root at 1. The other two squares can sum to any residue, since both sets of quadratic residues have $(\ell+1)/2$ elements and must intersect after reflection and translation of one of them. The resulting solution has a nonzero partial derivative. For an odd prime $\ell\mid d$ there is a linear coordinate with coefficient 1.
- For $\ell=2$ and odd $d$, when $q=2^k,\ k\ge1$ the shift $x\mapsto x+q$ changes the phase of the one-dimensional sum by half a turn, so the local factor is 1. For even $d$ we have $\phi_r(x)\equiv rx\bmod2$ and can adjust the parity using the coordinate with residue 1. Also, some $r_i-d/2$ is odd, giving an odd partial derivative.

For a solution modulo a prime with a unit partial derivative, at each lifting step two digits can be chosen freely and the third is uniquely determined. This gives a positive lower bound for the local density.

## 4. From divisibility probabilities to counts of positive integer solutions

We next show that the finite sums in (9) approximate the triple count in mean square. Only elementary estimates for one-dimensional quadratic sums are needed. Put
```math
R_r(h)=\#\{x\in\mathbb Z_{\ge0}^3:P_r(x)=h\},\qquad
\beta_d=\frac{\pi}{4}(2/d)^{3/2}.
```
For now count ordered triples and allow numerators $0,d$. For sufficiently large integers $Y$ and $2\le Q\le Y^{1/8}$,
```math
Y^{-4}\sum_{1\le h\le Y^2}
\left|R_r(h)-\beta_d\sqrt h\,S_{r,Q}(h)\right|^2
\ll_d Q^{-1}+Y^{-1}\log^6(2Y).
\tag{10}
```

**One-dimensional estimate.** Set $F_i(\alpha)=\sum_{0\le x\le2Y}\mathrm e(\alpha\phi_{r_i}(x))$. When $(a,q)=1,\ q\le Y,\ \alpha=a/q+\theta,\ |\theta|\le1/(qY)$,
```math
|F_i(\alpha)|\ll_d
\frac{Y}{\sqrt{q(1+Y^2|\theta|)}}+\sqrt q\log(2q).                       \tag{11}
```
Expand $\mathrm e(a\phi_{r_i}(x)/q)$ in a finite Fourier series modulo $2q$. By the estimate following (9), each coefficient is $O_d(q^{-1/2})$. The remaining sum has phase $f(x)=\theta\phi_{r_i}(x)+bx/(2q)$, where we take $-q<b\le q$.

If the successive differences $f(x+1)-f(x)$ are monotone and lie between two consecutive integers at distance at least $\delta$ from either, the sum on that segment is $O(1/\delta)$. To prove this, apply summation by parts to
```math
\mathrm e(f(x))=\frac{\mathrm e(f(x+1))-\mathrm e(f(x))}
{\mathrm e(f(x+1)-f(x))-1}
```
since the reciprocal of the denominator has total variation $O(1/\delta)$, as is immediate on writing it in terms of the cotangent. For $|b|$ larger than a constant depending only on $d$, the successive differences of the quadratic part are $O_d(1/q)$, so we can take $\delta\gg |b|/q$. The total contribution here gives the second term. For the bounded number of remaining values of $b$ the trivial bound suffices when $|\theta|\le Y^{-2}$. Otherwise the successive differences form an arithmetic progression of step $d\theta$ and approach only $O_d(1)$ integers. There are $O_d(1/\sqrt{|\theta|})$ terms within $\sqrt{|\theta|}$ of an integer. Summation by parts as above gives the same bound for the remaining terms, yielding the first term.

**Mean-square approximation.** In the range of (10), solutions of (6) automatically satisfy $x_i\le2Y$. Thus $R_r(h)$ is the Fourier coefficient of $F(\alpha)=\mathrm e(\alpha h_0(r))\prod_i F_i(\alpha)$ at frequency $h$. Center major arcs of radius $Q/Y^2$ at the reduced fractions with $q\le Q$. These arcs are disjoint.

Outside the major arcs use Dirichlet approximation to cover the range by arcs on which (11) holds. The integral of the sixth power of the first term over all the minor arcs of denominator $q$ is at most
```math
O_d\left(Y^4 q^{-2}\int_{\mathbb R}(1+|t|)^{-3}\,dt\right)
```
by the substitution $t=Y^2\theta$, and for $q\le Q$ we need integrate only over $|t|>Q$. The sixth power of the second term is everywhere at most $O_d(Y^3\log^6(2Y))$. Hence outside the major arcs $\int |F|^2$ is $O_d(Y^4/Q+Y^3\log^6(2Y))$.

On each major arc, averaging over a period and summing by parts gives
```math
F(\alpha)=Y^3 G_r(a,q)\,J(Y^2\theta)^3+O_d(Y^2Q^2),
\qquad
J(t)=\int_0^2\mathrm e(dt u^2/2)\,du .
```
For each one-dimensional sum the error in averaging over a period is $O_d(q(1+Y^2|\theta|))$, since the partial sums after subtraction of the periodic mean are bounded by $4q$. Removing the linear phase term from the integral then introduces an error $O_d(Y^2|\theta|)$. The error from the constant phase $\mathrm e(\theta h_0(r))$ is also within the stated bound. The major arcs have total length $O(Q^3/Y^2)$, so the integral of the squared error is $O_d(Y^2 Q^7)$.

By Parseval's identity the two integrals of squared errors above also control the squared errors in the coefficients. The coefficient at frequency $h$ of the leading term on the major arcs is
```math
Y S_{r,Q}(h)\int_{-Q}^Q J(t)^3\mathrm e(-th/Y^2)\,dt .
```
Splitting the integral defining $J$ at $|t|^{-1/2}$ and integrating the latter part by parts gives $J(t)\ll_d(1+|t|)^{-1/2}$. Extending the integral above to the whole real line costs only $O_d(Q^{-1/2})$ in the integral. By Fourier inversion the full integral is the volume density of $d\sum u_i^2/2$ in the cube $[0,2]^3$ at $h/Y^2$. Here the positive octant of the sphere lies entirely within the cube, so the density is exactly $\beta_d\sqrt h/Y$. Finally, $Y^{-2}\sum_{1\le h\le Y^2}|S_{r,Q}(h)|^2\ll_d1$ follows from the next estimate with $m=1$. Combining this with $Y^2 Q^7\le Y^4/Q$ proves (10).

**Bounds for higher moments.** For any fixed positive integer $m$,
```math
Y^{-2}\sum_{1\le h\le Y^2}|S_{r,Q}(h)|^{2m}
\ll_{d,m} 1+ Q^{3m}/Y^2.                                                \tag{12}
```
After expansion every nonintegral frequency is at distance at least $Q^{-2m}$ from the nearest integer. The sum of the absolute values of the coefficients in (9) is $O_d(\sqrt Q)$, so these terms together give the second term on the right. For the integral frequencies, each set of denominators $q_1,\ldots,q_{2m}$ allows at most $\prod q_i/\operatorname{lcm}(q_1,\ldots,q_{2m})$ choices of numerators. This is the size of the kernel of the group homomorphism that adds the fractions modulo 1 after the coprimality condition is dropped. Thus the sum of their absolute contributions is bounded by
```math
O_{d,m}\left(\sum_{q_1,\ldots,q_{2m}\ge1}
 \frac{(\prod q_i)^{-1/2}}{\operatorname{lcm}(q_1,\ldots,q_{2m})}\right)
```
This positive series has local factors $1+O_m(\ell^{-3/2})$. Grouping by the largest exponent shows convergence.

Taking $Q=\lfloor Y^{1/(8m)}\rfloor$ gives $Y^{-2}\sum_{1\le h\le Y^2}(R_r(h)/Y)^{2m}\ll_{d,m}1$. Indeed, use (12) where $`R_r(h)\le 2\beta_d\sqrt h\,|S_{r,Q}(h)|`$. Elsewhere use (10) to control two powers, then the trivial three-square bound $R_r(h)/Y\ll_{d,\epsilon}Y^\epsilon$ from (2) for the remaining $2m-2$ powers, taking $\epsilon$ sufficiently small.

The same higher-moment bound holds for $B_{d,j}$. To pass from $\frac16\sum_r R_r(h)$ to $B_{d,j}(h)$ we need only correct for triples containing $0,d$ or having two equal numerators. There are $O_d(Y^2)$ such triples over $1\le h\le Y^2$ and at most $O_{d,\epsilon}(Y^{1+\epsilon})$ for each $h$, so the sum of squared corrections is $o(Y^4)$. Thus for any fixed $Q\ge2$,
```math
\limsup_{Y\to\infty}Y^{-4}\sum_{1\le h\le Y^2}
\left|B_{d,j}(h)-
\frac{\pi\sqrt{8d}}{24}\sqrt h\,
\frac1{d^2}\sum_{r:\,\sum r_i\equiv j\bmod d}S_{r,Q}(h)\right|^2
\ll_d Q^{-1}.                                                          \tag{13}
```

## 5. From one plateau to all targets

For the lattice $d\in\mathcal D$ containing the minimum sum, put
```math
z=\frac{T^2-T-2M}{2T}.
```
Section 2 gives the interval of $z$ corresponding to the targets on this plateau, with endpoints $a_d+O(1/T)$ and $V_d(T)+O(1/T)$ and mesh $1/T$. The interval is empty if the right endpoint is smaller than the left. Expanding $H_d(p)$ gives
```math
h_d=T(z-a_d)+O(1),\qquad
\frac{\sqrt T}{M^{1/4}}=2^{1/4}+O(1/T),
```
The first formula also holds for $d=4$ on integer plateaus.

Temporarily replace $S_{d,j}$ in (8) and the formula preceding it by the finite average in (13), and call the corresponding random variable $Z_Q$. For an actual target substitute $h_d$ for the residue system and the actual $j,z$ for the other parameters. Denote the result by $Z_Q(M)$, taking the positive part under each square root. To apply (13) on each plateau take $Y=\lceil\sqrt{C T}\rceil$, where $C$ is fixed so that every deficit is at most $CT$. After dividing the squared errors by $M^{1/2}\asymp T$, the sum of errors on that plateau is at most $O(T/Q)+o_Q(T)$. When replacing the continuous weights, use $|\sqrt{s_+}-\sqrt{t_+}|\le\sqrt{|s-t|}$. Since $Q$ is fixed, the extra error is absorbed in the remainder. Only a bounded range of negative $h_4$ can give triples, so include these directly in the remainder. Thus
```math
\limsup_{X\to\infty}\frac1X\sum_{M\le X}
\left|C_{=3}(M)/M^{1/4}-Z_Q(M)\right|^2\ll Q^{-1}.
```
On positive-offset plateaus we may set $Z_Q(M)$ to zero.

To identify the distribution for fixed $Q$ take $L=\operatorname{lcm}(1,\ldots,Q)$. The finite average depends only on $h_d\bmod L$. On each plateau take Riemann sums along each residue class. This gives the same density in $z$ for every class. Next average along any fixed arithmetic progression of minimum-sum numerators as in Section 2. Then $j$ is uniform and independent of $z,h_d\bmod L$. The weight of each actual lattice comes from
```math
\sum_{T=p/\sqrt d\le\sqrt{2X}} T=\sqrt d\,X+O_d(\sqrt X),
```
and the tail probability of the upper endpoint gives $Q_d(z)$. This yields the joint probability element of Section 3.

On integer plateaus note also that $h_1$ and $h_4$ are dependent **within a single plateau**. First group integer plateaus by $k\bmod 2L$. Then $j_4=2(k\bmod2)$ and $\lfloor k/2\rfloor\bmod L$ are independent and uniform, and the pair is independent of $z,h_1\bmod L$. Since $h_4=h_1-\lfloor k/2\rfloor$, after pooling the plateaus the joint distribution of $h_1,h_4$ modulo $L$ converges precisely to the product of two uniform laws. This explains why (8) uses two independent residue systems.

Thus $Z_Q(M)$ converges in distribution to $Z_Q$. Letting $Q\to\infty$, the mean-square convergence in Section 3 gives $Z_Q\to Z$. Applying the squared-error estimate above to control averages of bounded Lipschitz test functions proves that $C_{=3}(M)/M^{1/4}$ converges in distribution to $Z$. By Section 1, replacing the count by $K_E$ changes only a set of targets of density zero.

The moment bound of order $2m$ in Section 4 gives $\sum (C_{=3}(M)/M^{1/4})^{2m}\ll_m T$ on each plateau. For targets with $E\ne3$, Sections 1 and 2 give the stronger bound $K_E(M)\ll_\epsilon T^\epsilon$. Thus every fixed positive moment of the normalized $K_E$ is uniformly bounded over the samples of targets. For any $s>0$ choose $2m>s$ and use the higher moment to control the tail, obtaining convergence of moments. Summation by parts now gives
```math
\boxed{
\lim_{X\to\infty}\frac1X\sum_{M\le X}
\left(\frac{K_E(M)}{M^{1/4}}\right)^s=\mathbb E Z^s,\qquad
\sum_{M\le X}K_E(M)^s\sim\frac4{4+s}\mathbb E Z^s\,X^{1+s/4}.}
\tag{14}
```

## 6. The exact second-moment constant

Let $`J_d=\{0,\ldots,d-1\}`$, except that we take $`J_4=\{0,2\}`$. Also write
```math
\begin{aligned}
\mu_d&=\frac1{|J_d|}\sum_{j\in J_d}\mathbb E S_{d,j}^2,\qquad
I_d=\int_{a_d}^c (z-a_d)Q_d(z)\,dz,\\[0pt]
I_*&=\int_{1/2}^c\sqrt{z(z-1/2)}\,Q_1(z)\,dz .
\end{aligned}
```
By (8) the two local averages in the cross term are independent with mean 1, so
```math
\mathbb E Z^2=c_0^2\left(\sum_{d=1}^7 d\,m_d\mu_d I_d+4 I_*\right).
\tag{15}
```
The following table gives the two rational coefficients in $\mu_d=(A_d+B_d\zeta(2))/\zeta(3)$.

| $d$ | $A_d$ | $B_d$ | Approximate $\mu_d$ |
|---:|---:|---:|---:|
| 1 | 0 | $6/7$ | 1.172942381 |
| 2 | $19/42$ | $4/7$ | 1.158300637 |
| 3 | $14944/20475$ | $778/2457$ | 1.040489847 |
| 4 | $161807/205800$ | $5/16$ | 1.081709277 |
| 5 | $40288/41013$ | $21066/135625$ | 1.029753772 |
| 6 | $5454751349/5827021200$ | $1448/7371$ | 1.047581958 |
| 7 | $65752723552/62276289075$ | $30738/319333$ | 1.010067817 |

Therefore
```math
\boxed{C_2=\frac23 c_0^2\left(\sum_{d=1}^7 d\,m_d\mu_d I_d+4I_*\right)
=0.058577057163236859\ldots .}                                         \tag{16}
```
Here $\mathbb E Z^2=0.087865585744855289\ldots$, including the cross term $`4c_0^2 I_*=0.010324281584055745\ldots`$. All integrals are elementary after splitting at the points $`a_\ell`$. For $`I_*`$ set $t=z-1/4$. The required antiderivatives then involve only polynomials times $\sqrt{t^2-1/16}$.

### Computing the rational coefficients and proving the formulas

For two residue triples $r,s$ corresponding to the same $d,j$ write
```math
\gamma_r=h_0(r)-\frac1{2d}\sum_i(r_i-d/2)^2,\quad
t=\gamma_r-\gamma_s,\qquad u=h_0(r)-h_0(s).
```
By (7), (9) and mean-square convergence,
```math
\begin{aligned}
\mathbb E S_{d,j}^2&=d^{-4}\sum_{r,s}\prod_\ell L_\ell(r,s),\\[0pt]
L_\ell(r,s)&=1+\sum_{k\ge1}\ \sum_{a\bmod\ell^k}^*
 G_r(a,\ell^k)\overline{G_s(a,\ell^k)} .
\end{aligned}
```
Here the sums over $r,s$ both run over **ordered** triples. Put
```math
c_{\ell^n}(t)=
\begin{cases}
(\ell-1)\ell^{n-1},&v_\ell(t)\ge n,\\[0pt]
-\ell^{n-1},&v_\ell(t)=n-1,\\[0pt]
0,&v_\ell(t) \lt n-1,
\end{cases}
\qquad
D_\ell(t;k)=\sum_{n\ge k}\ell^{-3n}c_{\ell^n}(t).
```
Evaluate these expressions only when the denominator of $t$ is coprime to $\ell$, with $v_\ell(0)=+\infty$. For nonzero $t$ this is a finite sum, and $D_\ell(0;k)=\ell^{1-2k}/(\ell+1)$. The function $c_{\ell^n}$ is the sum of $\mathrm e(at/\ell^n)$ over invertible residues $a$, obtained by subtracting the terms with $\ell\mid a$ from the full sum.

Write $[P]$ to include the following term only when condition $P$ holds. In this table “all” refers to the six coordinates of $r,s$.

| Condition | $L_\ell(r,s)-1$ |
|---|---|
| Odd prime $\ell\nmid d$ | $D_\ell(t;1)$ |
| Odd prime $\ell\mid d$ | $[\text{all divisible by }\ell]\ell^3D_\ell(t;1)$ |
| $\ell=2,\ d$ odd | $0$ |
| $\ell=2,\ d=2,6$ | $[\text{all even}]c_2(u)+[\text{all odd}]8D_2(t;2)$ |
| $\ell=2,\ d=4$ | $[\text{all even}]c_2(u)+[\text{all zero}]c_4(u)+[\text{all equal to }2]64D_2(t;3)$ |

We verify the entries as follows.

- For odd primes $\ell\nmid d$ we can complete the squares modulo $\ell^k$. The three resulting constants combine with $h_0$ to give $\gamma_r$. The two pure quadratic sums are complex conjugates, and each normalized one-dimensional sum has squared absolute value $\ell^{-k}$, as seen by summing over differences of indices. Thus the remaining phase is $\mathrm e(at/\ell^k)$ with coefficient $\ell^{-3k}$.
- For odd primes $\ell\mid d$ we have $v_\ell(d)=1$. The shift $x\mapsto x+\ell^{k-1}$ shows that the sum vanishes unless the residue coordinate is divisible by $\ell$. Otherwise we may factor out $\ell$ and return to the preceding calculation, reducing the exponent from $k$ to $k-1$ and gaining the factor $\ell^3$.
- For odd $d$ the factor at 2 was computed in Section 3. For even $d$ put $A=d/2$, so $\phi_r(x)=A x^2+(r-A)x$. Modulo 2 only even $r$ survive. If $A$ is odd and $k\ge2$, translation by $2^{k-1}$ forces $r$ to be odd, after which we can complete the square. The one-dimensional pure quadratic sum has squared absolute value $2^{1-k}$, since only the index differences $0,2^{k-1}$ contribute. If $A=2$ and $k\ge2$ the same shift forces $r$ to be even. Factoring out 2 reduces the calculation to the case of odd $A$. In particular, for $k=2$ only $r=0$ survives, and for $k\ge3$ only $r=2$ survives.

When $\ell\nmid 2d$ and $\ell$ does not divide the numerator of nonzero $t$, we have $L_\ell=1-\ell^{-3}$. If $t=0$, then for all $\ell\nmid2d$ we have $L_\ell=(1-\ell^{-3})/(1-\ell^{-2})$. Thus for each pair $(r,s)$ it suffices to start with $1/\zeta(3)$ or $\zeta(2)/\zeta(3)$ and correct finitely many primes using the table. Summing the rational correction factors for the first case gives $A_d$ and for the second gives $B_d$, in both cases after division by $d^4|J_d|$. This yields all the tabulated constants without truncating an infinite product.

## 7. Quadratic asymptotics of the limiting distribution near zero

The limiting variable obeys a simple quadratic law near zero. As $u\downarrow0$,
```math
\boxed{
\Pr(Z\le u)=A u^2+O(u^4),\qquad
A=\frac1{c_0^2}\sum_{d\in\mathcal D}\frac{Q_d(a_d)}{\sqrt d}
 \cdot\frac1d\sum_{j=0}^{d-1}\mathbb E S_{d,j}^{-2}
\ \in(0,\infty).}
\tag{17}
```
Consequently $\mathbb E Z^{-s}$ is finite for $0<s<2$ and diverges for $s\ge2$. We first let the number of targets tend to infinity and then examine the lower tail of the limiting distribution.

**Controlling both tails of the local product.** For $\ell\nmid 2d$, completing the squares in (6) gives a representation of an $\ell$-adic integer $N$ as a sum of three squares, with uniform bounds
```math
1-1/\ell\ \le\ \sigma_{r,\ell}\ \le\ 1+1/\ell .
```
Let $\chi$ be the quadratic character modulo $\ell$, with $\chi(0)=0$. The number of two-square representations modulo $\ell$ is $\ell-\chi(-1)+\ell\chi(-1)[N=0]$. Indeed, $\sum_x\chi(x^2-N)$ equals $-1$ for $N\ne0$ and $\ell-1$ for $N=0$, as follows by counting the solutions of $(x-y)(x+y)=N$. Summing over the third coordinate then gives $\ell^2+\ell\chi(-N)$ three-square representations. All nonzero vectors lift nonsingularly. If $\ell\mid N$, removing the zero vector gives local density $1-\ell^{-2}$. Only when $\ell^2\mid N$ must we add $\ell^{-1}$ times the local density for $N/\ell^2$. Iterating proves the stated bounds, using the same recurrence at $N=0$.

At the finitely many primes $\ell\mid 2d$, Section 3 gives a uniform upper bound and, for the triple $r$ chosen there, a uniform positive lower bound as well. Thus for all integers $m\ge2$,
```math
\big(\mathbb E S_{d,j}^{\,m}\big)^{1/m}
+\big(\mathbb E S_{d,j}^{-m}\big)^{1/m}
\ll_d (\log(2m))^3 .
```
Indeed, for positive moments we can bound each residue triple separately, and for negative moments we need retain only the chosen triple. For $\ell>2m$ with $\ell\nmid 2d$ the local factor has mean 1. Expanding its positive and negative powers of order $m$ to first order about 1 gives expectation $1+O(m^2/\ell^2)$. Multiplying these bounds and taking the $m$-th root gives $O(1)$. For good primes with $\ell\le 2m$ the worst-case product is at most $\prod_{\ell\le 2m}(1-\ell^{-1})^{-1}$. Take $b=1+1/\log(2m)$. Then $\sum_{\ell\le2m}\ell^{-1}\le \exp(1)\log\zeta(b)$ and $\zeta(b)\le1+\log(2m)$, which suffice for the asserted bound. This estimate also shows that $Z$ has all positive exponential moments, so its distribution is uniquely determined by its positive integer moments.

**Origin of the quadratic law.** In row $d$, after fixing $j,U$, the condition $Z\le u$ requires
```math
0\le z-a_d\le w,\qquad
w=\frac{u^2}{c_0^2 d S_{d,j}^2}.
```
Fix a sufficiently small $\delta>0$. For $w<\delta$ this condition is also sufficient, since the second term on integer plateaus has yet to appear. Integration over $z$ then gives $`\sqrt d\,Q_d(a_d)w+O(w^2)`$. For $w\ge\delta$ the actual conditional probability contribution is bounded, so the same expansion holds with error $O_\delta(w^2)$. Taking expectations and using finiteness of the fourth inverse moment proves (17). We can also integrate the polynomial for $Q_d(a_d+v)$ to the right of $v=0$ term by term, obtaining a finite expansion through $u^{12}$. Since inverse moments of arbitrarily high order control the probability of crossing the first breakpoint, the remainder in this expansion is smaller than any fixed positive power.
