# Counting targets with minimum exception count one

For $1\le M\le X$ consider exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, where $g(M)$ denotes the [minimum sum](../../01-minimum-sum/minimum-sum-formula.md). Ignore permutations and zero entries. We require an optimizer in which exactly one positive entry differs from all the others, and no optimizer in which the positive entries are all equal. This is precisely the condition $E(M)=1$ on the [minimum number of exceptions](../../06-random-sampling/extremal-and-random-optimizers.md). Count each target once and let $A(X)$ be the number of such targets.

**Theorem.** As $X\to\infty$,
```math
\boxed{A(X)=C X^{3/4}+B\sqrt X+o(\sqrt X),\qquad
 C\approx2.224867178808,\quad B\approx-2.037102174434.} \tag{1}
```
Equations (3) and (10) give the exact constants. Sections 1 and 2 derive the leading term and limiting distribution with a counting error of $O(\sqrt X)$. Section 3 treats the extra solutions off the square-root-of-two lattice. Sections 4 through 6 derive the second term.

One exception and the mode give exactly two distinct positive values, so $E=1$ is equivalent to $R_2=1$. The [coverage count for at most two values](two-values-coverage.md), $A(X,1)$, also includes optimizers with equal entries. Thus $`A(X,1)=A(X)+\#\{M\le X:E(M)=0\}`$. The difference of order $O(\sqrt X)$ has no effect on the leading term but matters for the second term.

Choose one of these **targets** uniformly and take an exact optimizer with one exception. Call the repeated value the main value and the exceptional entry $y$. If two optimizers qualify, choose either one. The table gives the limiting distribution. Each median in the last column is conditional on the main value in its row.

| Main value | Contribution to $C$ | Limiting probability | Median of $y/(2M)^{1/4}$ |
|---|---:|---:|---:|
| $1$ | 1.093898698 | 49.16692% | 0.48783 |
| $\sqrt2$ | 0.652548137 | 29.32976% | 0.37841 |
| $\sqrt3$ | 0.313481466 | 14.08990% | 0.29929 |
| $2$ | 0.120583306 | 5.41980% | 0.25113 |
| $\sqrt5$ | 0.037194491 | 1.67176% | 0.19477 |
| $\sqrt6$ | 0.006715551 | 0.30184% | 0.14964 |
| $\sqrt7$ | 0.000445530 | 0.02003% | 0.10746 |

Combining all seven rows, the limiting median of $y/(2M)^{1/4}$ is approximately **0.396560** and the mean is approximately **0.430478**. The exceptional entry is typically much larger than the main value. Optimizers with main values 1 and 2 can share a target. In $1\le M\le X$ there are asymptotically $0.144931913645\sqrt X$ such targets. Their proportion in $A(X)$ tends to zero, so either choice gives the same limiting distribution. Each duplicated target must be subtracted once to obtain the second term in (1).

## 1. Only seven possible main values

Write $T=g(M)$ and let $F(T^-)$ be the maximum of $\Phi(x)$ under $T(x)<T$. In general, for any candidate with $T(x)=T$ and $\Phi(x)=M$, the sum $T$ is minimal if and only if $M>F(T^-)$.

We first derive a bound independent of the classification of all real optimizers. Some pair has product at least 1, so $T\ge2$. The [elementary construction](../../01-minimum-sum/minimum-sum-formula.md) with numerator $`p=\lceil\sqrt2\,T\rceil-1`$ has sum strictly less than $T$ and objective value $H_2(p)=\lfloor(p-1)^2/4\rfloor$. Since squares modulo 4 are either 0 or 1,
```math
2M\ge 2H_2(p)+2\ge T^2-2\sqrt2\,T+\tfrac72. \tag{2}
```

Suppose the optimizer has $n$ copies of $s$ and one entry $y\ne s$. For two terms with fixed product, the sum is minimal only at equality. Hence $n\ge2$. The product $b=sy$ must be a positive integer, since otherwise we could decrease $y$ slightly. If $s^2$ is not integral, vary the main value near $s$ to $t$ and replace the exception by $b/t$. The sum of floors remains unchanged. The sum $nt+b/t$ must have a local minimum at $s$, giving $y=ns$ and $b=ns^2$.

We can exclude this balanced case entirely.

- If $b<n$, all products between repeated entries have floor zero. Two copies of $y$ have the same sum and also give $nb$, so $E(M)=0$.
- Otherwise $b\ge n+1$ and $r=b\bmod n\ge1$. Now $T=2\sqrt{nb}$ and $2M=(3n-1)b-(n-1)r$. Substitution into (2) yields
  $`\displaystyle nb+2\sqrt{nb}+\tfrac52 \le(n+1)b+(n-1)r+\tfrac72 \le4\sqrt{2nb}.`$
  For $nb\ge8$ the left side already exceeds the right side. Only $n=2,b=3$ remains, giving 7. But $H_3(8)=7$ with sum $8/\sqrt3<2\sqrt6$.

Thus $s=\sqrt d$ for a positive integer $d$. All pairwise products are integers, so
```math
2M=T^2-sT+y(s-y)=T^2-sT+d/4-(y-s/2)^2.
```
If $s\ge\sqrt8$, use $s\le T/2$ and the fact that $-sT+s^2/4$ decreases with $s$ to obtain $`2M\le T^2-2\sqrt2\,T+2`$, contradicting (2). Thus $1\le d\le7$. Also, if $s=2$ and $b$ is odd, both $y$ and $T$ are nonintegral half-integers. In this case
```math
2M\le T^2-2T+3/4=2\binom{\lfloor T\rfloor}2,
```
A vector of ones then reaches the target with a smaller sum. Thus the main value 2 can occur only on an integer plateau.

For any target with $E(M)=1$, every optimizer with one exception belongs to one of these seven rows.

### Avoiding double counting

For fixed $T,s$, admissible values of $y$ differ by integer multiples of $s$. If two distinct positive choices gave the same objective value, the preceding formula would make their sum $s$, yet their absolute difference would be at least $s$. This is impossible. Only the main values 1 and 2 can give the same minimum sum, since the other radicals have distinct squarefree parts.

In an optimizer with equal entries, the square of their common value must be an integer, or we could decrease all entries together. By (2) this value is again one of the seven possibilities. For a given main value, equality of the objectives with one exception and with none would require $y(s-y)=0$, which we have excluded. On an integer plateau $g(M)=k$ the only remaining exclusion is a vector with main value 1 and exception $u\ge2$ that gives the same objective as a vector of twos. This means $k=u(u-1)$ and affects at most $O(X^{1/4})$ targets.

Let $u$ denote the exception for main value 1 and $v$ the exception for main value 2. Both are positive integers. The two constructions coincide in target precisely when
```math
k(k-1)-2M=u(u-1)=k+v(v-2),\qquad
k=u(u-1)-v(v-2).
```
We also require $u\ge2,\ v\ne2,\ k-u\ge2,\ k-v\ge4$ and $M>F(k^-)$. The parity condition $k\equiv v\pmod2$ holds automatically. For example, at $M=1{,}350$ the minimum sum is 53. Take either 45 ones and an 8, or 25 twos and a 3. For sums strictly below 53 the largest objective among the six elementary families is 1,335. Even with the [correction of at most 3](../../01-minimum-sum/minimum-sum-formula.md), this falls short of the target.

By (2) and completion of the square, $T=\sqrt{2M}+O(1)$ and $y=O(\sqrt T)$. Hence $u,v=O(X^{1/4})$, and each pair determines at most one $k$. This gives $O(\sqrt X)$ coincidences, sufficient for the leading term. Section 4 evaluates the precise coefficient.

## 2. One-dimensional integrals for the constants and the distribution

The index $d$ is the square of the main value. Use $e=e(d)$ for the lattice containing the minimum sum. If $d=4$ then $e=1$, and otherwise $e=d$. Thus
```math
S=\{1,2,3,5,6,7\},\qquad e\in S,\qquad
T=p/\sqrt e,\qquad p\in\mathbb Z_{>0}.
```
Use the notation of the [frequency estimates for minimum sums](../../../01-bounds/frequencies-and-counting-errors.md) and add $a_4=1/2$.
```math
a_j=\frac{\sqrt j-1}2,\qquad c=\sqrt2-\tfrac12,\qquad
q_j(x)=[1-\sqrt j(x-a_j)]_0^1,\qquad
Q_e(x)=\prod_{j\in S\setminus\{e\}}q_j(x).
```
Brackets denote truncation to $[0,1]$. Set
```math
\begin{aligned}
z_d&=\sqrt{2(c-a_d)},\\[0pt]
I_d(z)&=\sqrt{e/d}\int_0^{\min(z,z_d)}Q_e(a_d+t^2/2)\,dt\qquad(z\ge0),\\[0pt]
I&=\sum_{d=1}^7 I_d(\infty),\qquad
\boxed{\displaystyle C=\frac{2^{7/4}}{3}I.}
\end{aligned}\tag{3}
```
Note the factor $1/2$ in front of $I_4$. Candidate sums on the integer lattice have spacing 1, but exceptions for main value 2 have spacing 2.

Write $s$ for the chosen main value and let $Z=y/(2M)^{1/4}$. For $0\le r\le1,\ z\ge0$,
```math
\boxed{\displaystyle
\Pr\left(\frac MX\le r,\ s=\sqrt d,\ Z\le z\ \Big|\ E(M)=1\right)
=r^{3/4}\frac{I_d(z)}I+O(X^{-1/4}).} \tag{4}
```
Here we first draw the target uniformly from $1,\ldots,\lfloor X\rfloor$ and then condition on the event in question. The error is uniform in $r,z$. Consequently, in the limit $M/X$ is independent of the pair consisting of the main value and the normalized exception. Conditional on the main value, the density of $Z$ is proportional to $Q_e(a_d+z^2/2)$ on $0<z<z_d$. The main value occurs $(T-y)/\sqrt d$ times. Dividing by $\sqrt{2M}$ gives a quantity tending to $1/\sqrt d$.

### Derivation of the density

Fix a candidate sum $T=p/\sqrt e$ and put
```math
V=V_{e,p}=\min\left(a_e+\frac1{\sqrt e},
\ \min_{j\in S\setminus\{e\}}\left(a_j+\frac{\{p\sqrt{j/e}\}}{\sqrt j}\right)\right).
```
The first term comes from the preceding candidate on the same lattice. By [Section 3 of the frequency estimates](../../../01-bounds/frequencies-and-counting-errors.md),
```math
V\le c,\qquad F(T^-)=\frac{T^2-T}2-TV+O(1).
```
Here we maximize over the six elementary families with sum strictly below $T$, then apply the error bound of 3. Put
```math
L_d(V)=\sqrt{2(V-a_d)_+},\qquad x_+=\max(x,0).
```
Substituting the completed square from Section 1 into $M>F(T^-)$ shows that the admissible exceptions satisfy
```math
(y-\sqrt d/2)^2<2T(V-a_d)+O(1). \tag{5}
```
The bounded correction on the right depends only on the plateau value and $d$. Thus we may count members of the progression $y=T-n\sqrt d$ from 0 to $`\sqrt T\,L_d(V)`$ with a bounded error. Exclude $y=\sqrt d$. The condition $n\ge2$ holds automatically for sufficiently large $T$. If we also require $Z\le z$, replace the upper endpoint by $\sqrt T\min(z,L_d(V))$. The error remains bounded since $(2M)^{1/4}=\sqrt T+O(T^{-1/2})$ and $Z$ is uniformly bounded.

The resulting count for this plateau is
```math
\sqrt{T/d}\,\min(z,L_d(V))+O(1)
=\sqrt{T/d}\int_0^{\min(z,z_d)}\mathbf 1_{V>a_d+t^2/2}\,dt+O(1).
```
For $x<c$ the event $V>x$ defines a box of volume $Q_e(x)$ in the five fractional parts. When $e=2$, the variable $V$ can equal $c$ exactly. The integral stops at $c$, so including or excluding the endpoint makes no difference.

Let $K=\sqrt{2X}$. The cutoffs $M\le X$ and $T\le K$ differ by only a bounded number of plateaus, each with $O(\sqrt K)$ choices. For $p\le\sqrt e K$ the [box counting lemma (3)](../../../01-bounds/frequencies-and-counting-errors.md) and partial summation replace the indicator inside the integral by its volume, with total weighted error $O_\epsilon(K^{1/2+\epsilon})$. Also,
```math
\sum_{p\le\sqrt e K}\sqrt{T/d}=\frac23\sqrt{e/d}\,K^{3/2}+O(\sqrt K).
```
Hence this row contributes $\tfrac23 K^{3/2}I_d(z)+O(K)$. The duplications and equal-entry exclusions in Section 1 also cost at most $O(K)$. Summing yields the leading term in (3). Replacing $X$ by $rX$ and dividing by $A(X)$ gives (4).

## 3. Can the extra solutions for the square root of two coexist with one exception?

The [two off-lattice solutions](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) arise when $p=4n$, $T=2n\sqrt2$, $M=4n^2-4n+4$, and $g(M)=T$. They are
```math
(3^{[8]},8^{[n-3]})/\sqrt8,\qquad
(5^{[8]},8^{[n-5]})/\sqrt8.
```
Neither gives a new type of optimizer with one exception at $E(M)=1$. If only one 8 remains, the repeated value has nonintegral square, already excluded in Section 1.

**The same target can nevertheless have a different optimizer with one exception.** Its main value must be $\sqrt2$ and its exception must be $t\sqrt2$ with $t\ge2$ integral. Merging $t$ copies of $\sqrt2$ into a single entry decreases the objective by $t(t-1)$. The exact condition is therefore
```math
t(t-1)=H_2(4n)-M=2n-4,\qquad n=2+\binom t2.
```
There are enough copies, $2n-t$, of the main value. Equal entries would overshoot the target. For example, target [2,699,452](../../../reader.html#score/2699452) corresponds to $t=41,\ n=822$. Take 1,603 copies of $\sqrt2$ and one $41\sqrt2$.

Infinitely many targets admit both types of optimizer. Their count is
```math
\boxed{\displaystyle (Q_2(c)+o(1))X^{1/4},\qquad Q_2(c)\approx0.000594710919.} \tag{6}
```
Indeed, $M=t^4+O(t^3)$. By the [increment table](../../01-minimum-sum/minimum-sum-formula.md), for sums strictly below $T$ the maximum in row 2 is $H_2(4n-1)+2=M-1$, where it suffices to consider sufficiently large $n$. For the other five rows also to have maxima below $M$, away from a boundary strip of width $O(1/T)$, it suffices that
```math
a_j+\{T\sqrt j\}/\sqrt j>c,\qquad j\in S\setminus\{2\}.
```
This follows from $M=(T^2-T)/2-cT+4$. On substituting $T\sqrt j=(t^2-t+4)\sqrt{2j}$, the five fractional parts are jointly equidistributed and the allowed region has volume $Q_2(c)>0$. Enclose the shrinking boundary strip in a strip of any fixed width, then let that width tend to zero.

The quadratic equidistribution used here and in the next section has a short proof. At any nonzero integer frequency vector, the leading coefficient is irrational by rational linear independence of the distinct squarefree radicals. Average the first $H$ fixed shifts of the quadratic exponential sequence and apply Cauchy–Schwarz. Expanding the squared modulus, cross terms from different shifts are geometric sums with irrational linear phase. After normalization they tend to zero. Thus the limsup of the squared modulus of the original average is at most $1/H$. Let $H\to\infty$ and approximate by trigonometric polynomials.

The same argument counts the equal-entry cases removed in Section 1. When $k=u(u-1)$, we have $M=k(k-2)/2$, and away from the boundary the minimum-sum condition is $V_{1,k}>1/2$. Quadratic equidistribution in $u$ gives $(Q_1(1/2)+o(1))(2X)^{1/4}$ targets admitting both an exact optimizer with main value 1 and one exception, and an exact optimizer consisting of twos.

## 4. Targets admitting both main values 1 and 2

Let $D_{12}(X)$ count targets admitting both types of optimizer with one exception. By Section 1 each target fixes a unique pair $(u,v)$, and conversely the pair determines both the minimum sum and the target. Write $R=Q_1$. Then
```math
\boxed{\displaystyle D_{12}(X)=J K+o(K),\qquad
J=\frac12\int_0^{\sqrt{2c-1}}
\frac{R((1+t^2)/2)}{\sqrt{1+t^2}}\,dt
\approx0.102482338948.} \tag{7}
```
Since $K=\sqrt{2X}$, the coefficient of $\sqrt X$ receives a factor $\sqrt2$.

Rescale integer points in the plane by $x=u/\sqrt K,\ y'=v/\sqrt K$. Section 1 bounds the resulting region, which contains about $K$ points per unit area. The coincidence equation gives
```math
k/K=x^2-(y')^2+O(K^{-1/2}),\qquad u(u-1)/K=x^2+O(K^{-1/2}).
```
Put $w=x^2-(y')^2$. In the limit, the constraints on the sum and optimality become
```math
0 \lt w\le1,\qquad x^2<2wV_{1,k}.
```
In the region $w>0$, the inequalities $k-u\ge2,\ k-v\ge4$ hold eventually. Excluding $v=2$ and any other fixed rows or columns costs only $O(\sqrt K)$ points.

In each fixed small rectangle in the rescaled plane the five fractional parts $`\{k\sqrt j\}`$ remain jointly equidistributed. Indeed, for fixed $v$ we have $k=u^2-u-v(v-2)$. Changing $v$ multiplies each exponential sum by a factor of modulus 1. Apply quadratic equidistribution from the previous section, expressing interval sums as differences of prefix sums. The rescaled position and five fractional parts therefore have product measure in the limit. All the boundaries above have measure zero. Take limits away from them, then shrink the boundary strips.

Hence the limit of $D_{12}(X)/K$ is the area integral of $R(x^2/(2w))$ over the part of the first quadrant satisfying $0<w\le1$. Set
```math
x=\sqrt w\sqrt{1+t^2},\qquad y'=\sqrt w\,t.
```
The area element is $`dw\,dt/(2\sqrt{1+t^2})`$. The integral in the new variable is independent of $w$, and the integrand vanishes for $t>\sqrt{2c-1}$. This gives (7). In particular, infinitely many targets admit both main values, and each target with $E(M)=1$ has at most two optimizers with one exception.

## 5. How rounding on each plateau affects the second term

First count each row separately, retaining coincidences and equal-entry solutions across rows. Put
```math
m=\sqrt{de},\qquad \rho=\{T/\sqrt d\}=\{p/m\},\qquad
U=\sqrt{T/d}\,L_d(V).
```
The integer $m$ is 2 for $d=4$ and $d$ for all other rows. For $V>a_d$ a fixed distance from the boundary, (5) gives the upper endpoint for the exception, in units of $\sqrt d$, as
```math
1/2+U+O((T(V-a_d))^{-1/2}).
```
Temporarily omit the vanishing last term. If $\rho>0$, the choices start at $\rho,\rho+1,\ldots$. If $\rho=0$, start at 2 because 1 gives equal entries. Thus, except when the upper endpoint is an integer, the count is
```math
U+b(\rho)+\left(\tfrac12-\{U+\tfrac12-\rho\}\right),
\qquad
b(\rho)=
\begin{cases}
1-\rho,&\rho>0,\\[0pt]
-1,&\rho=0.
\end{cases} \tag{8}
```

Section 6 shows that for fixed $p\bmod m$ the fractional part $`\{U\}`$ is uniformly distributed on $V>a_d$. Thus the terms in parentheses sum to $o(K)$, and restoring the true upper endpoint crosses an integer only $o(K)$ times. More precisely, first restrict to $V>a_d+\delta$. Once the endpoint error is below $\eta$, only fractional parts within $\eta$ of an integer need rechecking. Let $\eta,\delta$ tend to zero in turn. In the strip $|V-a_d|\le\delta$ the true count differs from $U$ by $O(1)$ uniformly, and $V$ has no atom at $a_d<c$. If $V<a_d-\delta$ and $T$ is sufficiently large, there is no contribution.

The frequency of $V>a_d$ is $Q_e(a_d)$ in every residue class, since a fixed arithmetic subsequence remains jointly equidistributed. Averaging over $\rho=0,1/m,\ldots,(m-1)/m$ gives $b(\rho)$ mean $(m-3)/(2m)$. In the summation of Section 2 the error for $U$ alone is $O_\epsilon(K^{1/2+\epsilon})=o(K)$. Hence the total in row $d$ is
```math
\frac23 K^{3/2}I_d(\infty)
+K\sqrt e\,\frac{m-3}{2m}Q_e(a_d)+o(K). \tag{9}
```
After summing, the equal-entry coincidences across rows affect only $O(\sqrt K)$ targets. Subtract one copy of the overlap between the two one-exception families using (7). Returning to $X$ gives
```math
\boxed{\displaystyle
B=\sqrt2\left(\sum_{d=1}^7\sqrt{e(d)}\,
\frac{\sqrt{d\,e(d)}-3}{2\sqrt{d\,e(d)}}Q_{e(d)}(a_d)-J\right).} \tag{10}
```
Here the contribution from rounding within rows is approximately $-1.892170260790$ and removing cross-row duplicates subtracts a further $0.144931913645$.

## 6. Equidistribution of the fractional part of the upper endpoint

Joint equidistribution of the five fractional parts alone does not imply equidistribution after multiplication by the varying factor $\sqrt p$. We shift $p$ by order $\sqrt N$ steps so that the one fractional part controlling the endpoint moves by only order $1/\sqrt N$. The first derivative then determines the change in the endpoint.

Let $p\le N$ run through a fixed residue class $p\bmod m$ and put
```math
\alpha_j=\sqrt{j/e}\ (j\in S,\ j\ne e),\qquad
\theta=\{p\alpha\},\qquad x=p/N.
```
The pair $(x,\theta)$ is equidistributed in the unit cube by the box counting lemma applied to differences of prefixes. Partition according to which term minimizes $V$, ignoring ties on the boundaries. On each region with $V>a_d$,
```math
U=\sqrt p\,f(\theta_j),\qquad
f(t)=\sqrt{\frac{2(a_j+t/\sqrt j-a_d)}{d\sqrt e}},
```
Alternatively, the preceding candidate in the same row gives the minimum, in which case $f$ is a positive constant. This constant case also covers the entire region $e=2,\ V=c$.

It suffices to prove uniform distribution of $`\{U\}`$ on small boxes interior to each region, then cover arbitrarily close to its full volume by such boxes. Keep $x$ and $f$ bounded away from zero, $\theta_j$ away from the coordinate endpoints, and $f$ twice continuously differentiable near the chosen closed interval. Approximate the box indicator in the other four coordinates in integral mean by trigonometric polynomials. The known joint equidistribution controls the error. It therefore suffices to show that the following exponential, summed over the chosen intervals for $x,\theta_j$ and normalized by the size of the entire residue class, has mean tending to zero.
```math
\exp\big(2\pi i(\ell\sqrt p\, f(\theta_j)+p\beta)\big),
\qquad 0\ne\ell\in\mathbb Z,
```
Here $\beta$ is fixed. For constant $f$, choose any $j$.

Choose a positive multiple $h$ of $m$ such that
```math
h\asymp\sqrt N,\qquad h\alpha_j=\text{an integer}+\Delta,\qquad |\Delta|\ll N^{-1/2}.
```
Applying the pigeonhole principle to the first $\lfloor\sqrt N\rfloor+1$ values of $`\{r m\alpha_j\}`$ gives the upper bound. Since $\alpha_j$ is a quadratic irrational, $|jh^2-ea^2|\ge1$ holds for every integer $a$. Taking the nearest integer gives $`\|h\alpha_j\|\gg1/h`$, ensuring that $h$ is also large enough.

From any subsequence extract a further subsequence with $h/\sqrt N\to\lambda>0$, $\sqrt N\Delta\to\tau$, and $`\{h\beta\}\to\gamma`$. Replace $p$ by $p+bh$, where $b$ is any fixed nonnegative integer. The shift preserves the residue class and $h=o(N)$, so the average changes by only $o(1)$. The indicators of the two intervals can change only in boundary strips of vanishing width. Taylor expansion shows that the phase increment, measured in turns modulo 1, approaches the following expression uniformly.
```math
b\,\Psi(x,t),\qquad
\Psi(x,t)=\gamma+\ell\left(
\frac{\lambda f(t)}{2\sqrt x}+\tau\sqrt x\, f'(t)\right),\qquad t=\theta_j.
```

Average over shifts $b=0,\ldots,H-1$, factor out the original exponential of modulus 1, and take absolute values. Joint equidistribution of $(x,\theta_j)$ bounds the limsup of the modulus of the original average by the integral over the chosen rectangle of
```math
\int\!\!\int
\left|\frac1H\sum_{b=0}^{H-1}\exp(2\pi i b\Psi(x,t))\right|\,dx\,dt .
```
For fixed $t$, the phase $\Psi$ is a constant plus $A/\sqrt x+B'\sqrt x$, with $A\ne0$. Thus the set of $x$ where it takes an integer value has measure zero. As $H\to\infty$, the normalized finite geometric sum tends to zero almost everywhere and is bounded in modulus by 1. Its integral tends to zero. Since every subsequence admits such a further subsequence, the assertion follows. This proves the equidistribution needed for (8).

## 7. Reproduction with the standard library

Between successive breakpoints, $Q_e(a_d+t^2/2)$ is a polynomial in $t^2$ and can be integrated term by term. Equation (7) also requires integrating $t^{2i}/\sqrt{1+t^2}$, which follows by integration by parts starting from $\operatorname{arsinh}t$. The floating-point values below are approximations. The integrals above define the exact values.

~~~python
from math import sqrt, prod, asinh
S = (1, 2, 3, 5, 6, 7)
D = range(1, 8)
a = {j: (sqrt(j)-1)/2 for j in D}
c = sqrt(2)-.5
def grid(d):
    return 1 if d == 4 else d
def Q(e, x):
    return prod(max(0, min(1, 1-sqrt(j)*(x-a[j]))) for j in S if j != e)

def G(t, i):  # Integral of t^(2i)/sqrt(1+t^2) from 0 to t
    if i == 0:
        return asinh(t)
    return (t**(2*i-1)*sqrt(1+t*t)-(2*i-1)*G(t, i-1))/(2*i)

def integral(d, z=2, moment=0, overlap=False):
    e, lo = grid(d), a[d]
    hi = min(c, lo+z*z/2)
    cuts = sorted({lo, hi} | {a[j] for j in S if lo < a[j] < hi})
    s = 0.
    for l, r in zip(cuts, cuts[1:]):
        p = [1.]
        for j in S:
            if j != e and a[j] <= l:
                u, v = 1+sqrt(j)*(a[j]-lo), -sqrt(j)/2
                p = [u*b+v*h for b,h in zip(p+[0], [0]+p)]
        x, y = sqrt(2*(l-lo)), sqrt(2*(r-lo))
        for i, b in enumerate(p):
            k = 2*i+1+moment
            s += b*((G(y,i)-G(x,i)) if overlap else (y**k-x**k)/k)
    return s*sqrt(e/d)  # For d=4 the prefactor is exactly the 1/2 needed for J.

def median(ds):
    l, r = 0., 2.
    total = sum(integral(d) for d in ds)
    for _ in range(55):
        z = (l+r)/2
        if 2*sum(integral(d,z) for d in ds) < total:
            l = z
        else:
            r = z
    return (l+r)/2

I = sum(integral(d) for d in D)
scale = 2**1.75/3
J = integral(4, overlap=True)
b = 0.
for d in D:
    e = grid(d)
    m = sqrt(d*e)
    b += sqrt(e)*(m-3)/(2*m)*Q(e,a[d])
    print(d, scale*integral(d), integral(d)/I, median([d]))
print("C, B", scale*I, sqrt(2)*(b-J))
print("Main-value overlap coefficient", sqrt(2)*J, "special root-2 target coefficient", Q(2,c))
print("Median and mean", median(D), sum(integral(d,moment=1) for d in D)/I)
~~~

### A direct finite check

Take $`K=10\,000,\ X=K^2/2=50\,000\,000`$. On each plateau use only the six elementary families to compute a lower bound $f=F_0(T^-)$ for sums strictly below $T$. Since $f\le F(T^-)\le f+3$, retaining $M>f$ gives an upper count and retaining $M>f+3$ gives a lower count. Deduplicate by target and exclude equal-entry cases on both sides. This gives
```math
1\,303\,730\le A(50\,000\,000)\le1\,305\,710.
```
The first term alone is about 1,322,914. Including the second gives about 1,308,509. This is an independent finite check. Equation (1) gives no numerical bound for the remainder.

Below, $P=T\sqrt d$. Use $n$ copies of the main value. The remaining numerator $P-dn$ is the exceptional numerator. The objective $nP-dn(n+1)/2$ increases strictly with admissible $n$, so we can enumerate in reverse. Taking $K+2$ ones suffices to cover the upper limit.

~~~python
from math import isqrt
S = (1, 2, 3, 5, 6, 7)
def H(d, p):
    n, r = divmod(p, d)
    return d*n*(n-1)//2+n*r

def check(K):
    X = K*K//2
    lo = hi = 0
    for e in S:
        for p in range(1, isqrt(e*(K+2)**2)+1):
            f = max(H(j, isqrt((j*p*p-1)//e)) for j in S)
            possible, equal = set(), set()
            for d in ((1,4) if e==1 else (e,)):
                P = 2*p if d==4 else p
                if P%d == 0:
                    equal.add(H(d,P))
                for n in range((P-1)//d, 1, -1):
                    M = n*P-d*n*(n+1)//2
                    if M <= f:
                        break
                    if M <= X:
                        possible.add(M)
            possible -= equal
            hi += len(possible)
            lo += sum(M > f+3 for M in possible)
    return lo, hi

print(check(10000))
~~~

[Four scales for exception counts](../../06-random-sampling/extremal-and-random-optimizers.md) · [Coverage with at most two positive values](../../04-structure/minimum-number-of-distinct-values.md) · [Frequency estimates for minimum sums](../../../01-bounds/frequencies-and-counting-errors.md)
