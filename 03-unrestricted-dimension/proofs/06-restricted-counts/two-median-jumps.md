# Two jumps in the medians under uniform sampling over optimizers

[Two examples](../../06-random-sampling/effect-of-a-count-cutoff.md) illustrate how a small increase in the bound on the count can change the structure of a typical optimizer in the sample. We prove that as the bound increases, the medians jump at two distinct scales. At the first jump the number of exceptions increases while the largest coordinate decreases. At the second both decrease. Each jump occurs when two classes of targets contribute nearly equal halves of the sampled population.

## 1. Sample space and median theorem

An exact optimizer for target $M$ has coordinate sum $g(M)$ and sum of floored pairwise products $M$. Up to zero entries and permutations there are $N(M)$ exact optimizers, of which $k=K_3(M)$ have at most three distinct positive values. Among $1\le M\le X$ retain the targets satisfying $1\le k\le A$, excluding those with $k>A$. Pool the $k$ qualifying optimizers for each retained target and draw one uniformly. The probability of drawing target $M$ is therefore $k/\sum k$, with the denominator summed over all retained targets. We use the following notation.

- $E$ is the number of exceptions in the sampled optimizer, namely the number of positive entries left after removing all copies of one most frequent positive value.
- $L$ is the largest coordinate of the sampled optimizer.
- $k,N$ are the restricted count and the total count of exact optimizers for the sampled target, respectively.

We distinguish three numbers of exceptions. The minimum without a restriction on the number of distinct positive values is $E(M)$, and the minimum with at most three such values is $R_3(M)$. Here $E$ depends on the particular optimizer drawn. Every draw satisfies $E(M)\le R_3(M)\le E$. For the probability of drawing an optimizer with at most two distinct positive values, see the [comparison of the two sampling schemes](comparing-two-sampling-laws.md).

**Theorem.** There exist two positive constants $\lambda_1,\lambda_2$. Define
```math
 A_1=\lambda_1 X^{9/28},\qquad A_2=\lambda_2 X^{7/16}.
```
At either scale take $A=t A_i$ with $t>0$ fixed, using the integer part in practice. The table gives the orders of the medians as $X\to\infty$. Each entry allows positive constant factors above and below, which may depend on $t$. The table makes no assertion about the medians at $t=1$.

| Scale | Majority class | $E$ | $L$ | $\log N$ |
|---|---|---:|---:|---:|
| First, $0<t<1$ | C | $X^{1/4}$ | $X^{1/8}$ | $X^{1/6}$ |
| First, $t>1$ | B | $X^{3/7}$ | $X^{3/28}$ | $X^{1/7}$ |
| Second, $0<t<1$ | B | $X^{1/2}$ | $X^{1/8}$ | $X^{1/6}$ |
| Second, $t>1$ | A | $X^{7/16}$ | $1$ | $X^{7/48}$ |

Given any arbitrarily small $\epsilon>0$, choose $t_-<1<t_+$ with $t_+/t_-<1+\epsilon$. For sufficiently large $X$ the actual ratio of the two count bounds is still less than $1+\epsilon$. Use subscripts $-,+$ for the medians before and after relaxing the bound.

- At the first scale $E_+/E_-\asymp X^{5/28}$ and $L_-/L_+\asymp X^{1/56}$.
- At the second scale $E_-/E_+\asymp X^{1/16}$, and the median of $L$ drops from order $X^{1/8}$ to a bounded value.

At both scales the median of $\log N$ decreases and the median of $k$ increases. These statements compare the full distributions for two different bounds. They do not require the medians to vary monotonically with the bound.

**Shares of the two classes.** Set $\gamma=7/3,2$ for the first and second scales, respectively. At the bound $t A_i$, the limiting shares of the newly dominant and previously dominant classes among all sampled optimizers are, respectively,
```math
 \frac{t^\gamma}{1+t^\gamma},\qquad \frac{1}{1+t^\gamma}.
```
The newly dominant class is B at the first scale and A at the second. The shares of all other classes tend to zero. These proportions hold even at $t=1$. We can also determine the distribution of the restricted count for the target of the sampled optimizer. For any fixed $0<x\le1$,
```math
 \lim_{X\to\infty}\Pr(k/A\le x)=\frac{1+(tx)^\gamma}{1+t^\gamma}.
 \tag{1}
```
Thus for $t<1$ the median of $k$ is $o(A)$, while for $t>1$ the median divided by $A$ tends to $[(1-t^{-\gamma})/2]^{1/\gamma}$. We cannot substitute $x=0$ directly into (1), since every observed $k$ is positive.

## 2. Leading contributions of the two classes

We use the [definitions and counting formulas for the three classes](counting-with-at-most-three-values.md). A plateau is a maximal interval on which $g$ is constant, and an integer plateau is one where that constant is an integer. In the usual case we can write the minimum sum as $p/\sqrt d$ with $`d\in\{1,2,3,5,6,7\}`$ and $p=dn+j$. The deficit is
```math
 h=d\binom n2+nj-M .
```
For $h\ge0$ write $s=h\bmod d$. Look up the residue cell $(d,j,s)$ in the table. Cells with $j=s=0$ belong to Class A. Of the remaining cells, those allowing just one distinct numerator not divisible by $d$ belong to Class B. Those requiring two such numerators belong to Class C. Positive offsets and negative deficits account for only $O(\sqrt X)$ optimizers in total. The additional off-lattice optimizers associated with the square-root-of-2 lattice are also of this order at most.

The residue cell of the target determines the class, so all its exact optimizers are counted in the same class. Write $S_1,S_2,S_3$ for the sums of the counts contributed by targets meeting the bound in Classes A, B and C, respectively. By Section 3 of the [denominator estimates for the two sampling schemes](comparing-two-sampling-laws.md), their respective orders are
```math
 \sqrt X\,\min(A,\sqrt X)^2,\quad
 \sqrt X\,\min(A,X^{3/8})^{7/3},\quad
 \sqrt X\,\min(A,X^{1/4})^3 .
```

To show that an arbitrarily small relative increase suffices, we also need the leading constants. We will prove that there are four positive constants $C_1,C_2,D_2,D_3$ such that the following asymptotic equivalents hold as $A,X$ both tend to infinity.

| Class and range | Asymptotic equivalent of the total count |
|---|---:|
| A, $A=o(X^{1/2})$ | $`S_1\sim C_1\sqrt X\, A^2`$ |
| B, $A=o(X^{3/8})$ | $`S_2\sim C_2\sqrt X\, A^{7/3}`$ |
| B, $A/X^{3/8}\to\infty$ | $S_2\sim D_2 X^{11/8}$ |
| C, $A\ge X^{7/22+\delta}$ for fixed $\delta>0$ | $S_3\sim D_3 X^{5/4}$ |

The last row applies at the first scale because $9/28-7/22=1/308>0$. By the [pointwise upper bound for Class C](two-nonmultiple-numerators.md), when $h\ll\sqrt X$ we have $k\ll_\nu X^{7/22+\nu}$. Taking $\nu<\delta$ shows that the entire class is already included. Likewise, the third row includes all of Class B.

At the first scale equate the Class B term $`C_2\sqrt X\,A^{7/3}`$ to the Class C term $D_3 X^{5/4}$ to obtain $A\asymp X^{9/28}$. At the second scale equate the Class A term $`C_1\sqrt X\,A^2`$ to the Class B term $D_2 X^{11/8}$ to obtain $A\asymp X^{7/16}$. Retaining the constants gives
```math
 \boxed{\lambda_1=(D_3/C_2)^{3/7},\qquad
        \lambda_2=(D_2/C_1)^{1/2}.}
 \tag{2}
```
In both cases the remaining class is smaller by a power of the parameter. Replacing $A$ by $xA$ and taking the ratio of the total counts for the two bounds gives (1).

## 3. The range of deficits on a plateau

Fix $d,j$. Take independent variables $y$ and $\theta_e$ uniform on $[0,1]$, where $e$ ranges over the five radicands in the denominators other than $d$. Put
```math
 V_d=\max\left(0,\min\left\{\frac1{\sqrt d},
 \min_{e\ne d}\left(\frac{\sqrt e-\sqrt d}2+
                    \frac{\theta_e}{\sqrt e}\right)\right\}\right),
 \qquad Z_d=\sqrt2\,y V_d .
```
Write
```math
 W_{d,0}=\sqrt{2/d}\,\Pr(V_d>0),\qquad
 W_{d,\beta}=\sqrt{2/d}\,\mathbb E[Z_d^\beta]\quad(\beta>0).
```

For $p\equiv j\bmod d$ consider all candidate minimum sums $T=p/\sqrt d\le\sqrt{2X}$. There are $\sqrt{2X/d}+O(1)$ such candidates. Under the constraint $T(x)<T$, the sum of the numerators on lattice $e$ is at most $\lceil\sqrt e T\rceil-1$, with corresponding baseline
```math
 T^2/2-(\sqrt e/2+\theta_e/\sqrt e)T+O(1),\qquad
 \theta_e=\sqrt e T-\lceil\sqrt e T\rceil+1.
```
For the preceding point with the same denominator take $\theta_d=1$. By the [error bound for the six lattices](../../../01-bounds/error-distribution.md), including other constructions changes at most the constant term. The baseline on the current lattice is $`T^2/2-\sqrt d\,T/2+O(1)`$. Thus the number of nonnegative deficits starting at 0 on this plateau is $\sqrt X Z_d+O(1)$, where $y=T/\sqrt{2X}$. Near the cutoff, $O(1)$ plateaus may be truncated by $X$ or lie just beyond $\sqrt{2X}$. Each affects only the contribution of a single plateau.

By joint equidistribution in the same article, along the chosen residue class the limiting distribution of $y,\theta_e$ is exactly the independent distribution above. We must also decide whether the candidate can be the minimum sum for any target. The inner minimum defining $V_d$ is exactly zero with probability zero. When it is negative and bounded away from zero, sufficiently large candidates cannot be minimum sums. Hence for any height $Y$ tending to infinity with $o(\sqrt X)$, the number of plateaus covering the full interval $0\le h\le C Y$ is $(W_{d,0}+o(1))\sqrt X$ for any fixed $C$. Only $o(\sqrt X)$ plateaus cover part of that interval without covering it all. The sum of the powers of the plateau heights with any positive exponent $\beta$ is $(W_{d,\beta}+o(1))X^{(1+\beta)/2}$.

## 4. Constants for Classes A and B

Use $U_T$ and $\Xi$ from Sections 3 and 4 of the [pointwise leading-term estimates](three-values-estimates-and-limit-laws.md). When the sum of the numerators allows completion with copies of the main numerator and $h\to\infty$, Classes A and B satisfy
```math
 k=h^\rho(f(h)+o(1)),\qquad
 \begin{array}{c|c|l}
 &\rho& f(h)\\ \hline
 \text{A}&1& U_T(h/d)/d\\[0pt]
 \text{B}&3/4&(2d)^{3/4}\Xi_{d,j}(h).
 \end{array}
```
Class A requires $j=s=0$. On integer plateaus the first row applies directly when $2h<p-1$. The leading term for Class B holds throughout the plateau. Both functions $f$ are bounded above and bounded away from zero uniformly on their respective classes, and both are uniform limits of periodic functions. Hereafter $\langle\cdot\rangle_s$ denotes the natural average over $h\equiv s\bmod d$. Equivalently, average each finite truncation over one full common period and take the limit.

First consider the two rows with $Y=A^{1/\rho}=o(\sqrt X)$. By the pointwise lower bound it suffices to consider $h\le C Y$. For integer plateaus we can further discard the $O(Y)$ plateaus with $p\le 3C Y+2$, introducing a relative error of $o(1)$ in the leading term. By Section 3 we can treat the remaining candidates as either covering the whole range or absent, ignoring $o(\sqrt X)$ plateaus. Each plateau contributes at most $O(AY)$.

On a plateau covering the whole range, divide $h$ by $Y$. Fix a residue $s$, sum the counts satisfying the bound for that residue, and divide by $AY$. The limit is
```math
 \frac1d\left\langle\int_0^{f(h)^{-1/\rho}}
               f(h)u^\rho\,du\right\rangle_s
 =\frac1{d(1+\rho)}\left\langle f(h)^{-1/\rho}\right\rangle_s.
 \tag{3}
```
To prove this, first replace $f$ by a finite periodic truncation and use Riemann sums for each residue separately. Since $f$ is bounded away from zero, changing the leading coefficient by at most $\eta$ moves the cutoff by only $O(\eta)$. Thus both the pointwise remainder and the periodic truncation error can be made to tend to zero. This also avoids taking a limit directly through a discontinuous selection criterion.

Write $\mathcal B_d$ for the set of Class B residue cells for denominator parameter $d$. Multiplying by the corresponding numbers of plateaus gives
```math
\begin{aligned}
 C_1 &= \tfrac12\sum_d W_{d,0}\,\mathbb E\big[1/U_T\big],\\[0pt]
 C_2 &= \sum_d \frac{4W_{d,0}}{7d}
             \sum_{(j,s)\in\mathcal B_d}\left\langle f^{-4/3}\right\rangle_s.
\end{aligned}
```
In the first formula $\mathbb E$ is the periodic average over all positive integers. When the bound no longer restricts Class B, for a plateau of height $Y$ replace the upper limit of integration in (3) by 1. The count for each residue is then $(4\langle f\rangle_s/(7d)+o(1))Y^{7/4}$. The total contribution of small heights is negligible. Section 3 gives
```math
 D_2=\sum_d \frac{4W_{d,7/4}}{7d}
            \sum_{(j,s)\in\mathcal B_d}\left\langle f\right\rangle_s .
```

## 5. The constant for Class C

This class has just two distinct numerators $b,c$ not divisible by the lattice parameter, with multiplicities $u,v$. The bounded off-lattice corrections have negligible effect on the total. Write
```math
 q_b=b^2\bmod d,\qquad
 F_b(u)=q_b u^2+(b(b-d)-q_b)u,\qquad
 G=F_b(u)+2(bc\bmod d)uv+F_c(v).
```
By the deficit identity, $j$ is the remainder of $bu+cv$ modulo $d$, and
```math
 h=(G+j(d-j))/(2d).
```
This is always an integer since $G\equiv(bu+cv)^2-d(bu+cv)\pmod{2d}$. Thus $j$ and $s=h\bmod d$ depend only on the four variables modulo $2d^2$.

Fix $1\le i,l<d$. Take $b,c,u,v$ to have independent uniform residues modulo $2d^2$. Conditional on $b\equiv i,c\equiv l\bmod d$, write $\pi_{d,i,l}$ for the probability of belonging to Class C. This already sums over all qualifying $j$. Let $V_{d,i,l}$ be the volume of the following four-dimensional region, with all four variables positive,
```math
 q_i a^2+2(il\bmod d)az+q_l z^2+x^2a+y^2z\le2d.
```
Then
```math
 D_3=\sum_d\frac{W_{d,3/2}}{2d^2}
       \sum_{1\le i,l \lt d}\pi_{d,i,l}\,V_{d,i,l}.
 \tag{4}
```

Indeed, for a plateau of height $Y$ set $b=Y^{1/4}x,c=Y^{1/4}y,u=Y^{1/2}a,v=Y^{1/2}z$. After division by $Y$, the leading part of the deficit condition is precisely the inequality above, and the lattice-point count has normalization factor $Y^{3/2}$. Since
```math
 F_b(u)\ge (u^2+b^2u)/2-O(1),
```
each numerator and its multiplicity admit at most $O(Y^{3/4})$ choices, of which only $O(Y^{3/4}/D)$ have $b>D Y^{1/4}$. After removing these tails, we may use Riemann sums on a bounded region for each residue separately. Both the boundary of the region and the diagonal $b=c$ have measure zero. Finally let $D$ tend to infinity. Completion with copies of the main numerator is feasible since $bu+cv=O(Y^{3/4})=o(p)$. Negative deficits give only a bounded contribution. In (4), $d^{-2}$ comes from the residues of $b,c$ and $1/2$ removes double counting under interchange. Compute first for each fixed $j$, then combine the results since $W_{d,3/2}$ is independent of $j$. To check positivity directly, take $d=2$ with odd $b,c$ and the residue classes of $u=v=1$. Then $j=0$, and choosing $b\equiv1,c\equiv3\bmod8$ gives $s=1$.

**Reducing the fourfold integral.** For fixed $a,z$, first integrate over $x,y$ to obtain the area of a quarter ellipse. Then set $z=a r$ and integrate out $a$ to get
```math
 V_{d,i,l}=\frac{\pi(2d)^{3/2}}6
  \int_0^\infty\frac{dr}{\sqrt r\sqrt{q_i+2(il\bmod d)r+q_l r^2}}.
```

## 6. How a majority class determines the medians

Consider each of the four asymptotic equivalents in Section 2 separately, drawing uniformly from the optimizers counted in that row. In the table, “typical” means that for any fixed small $\delta>0$ we can choose positive lower and upper constants depending on $\delta$ so that all the estimates hold simultaneously for at least a proportion $1-\delta$ of the sample. Here $Y$ is the scale of the deficit in the row.

| Class of sampled optimizer | $Y$ | Typical number of exceptions $E$ | Typical largest coordinate $L$ |
|---|---:|---:|---:|
| A, count bound active | $A$ | $Y$ | $1$ |
| B, count bound active | $A^{4/3}$ | $Y$ | $Y^{1/4}$ |
| B, entire class included | $\sqrt X$ | $Y$ | $Y^{1/4}$ |
| C, entire class included | $\sqrt X$ | $\sqrt Y$ | $Y^{1/4}$ |

In every row $h\ll Y$. For optimizers with $h\le\eta Y$ use the respective per-plateau upper bounds $O(1+(\eta Y)^{2})$, $O(1+(\eta Y)^{7/4})$ and $O(1+(\eta Y)^{3/2})$, multiply by the $O(\sqrt X)$ plateaus, and compare with Section 2. The proportion can be made arbitrarily small. Hence a typical $h$ has order $Y$. By the [relation between total count and deficit](fixed-restricted-counts.md), $\log N$ has order $Y^{1/3}$.

Now consider the sampled optimizer itself. On each plateau we can use the following crude bounds to discard atypical values, again comparing the result with the totals in Section 2.

- A numerator $d\ell$ divisible by the lattice parameter and its positive multiplicity $v$ satisfy $v\ll Y/\ell^2$. There are $O(Y)$ choices in all, of which only $O(Y/D)$ have $\ell>D$. For fixed $D$ there are at most $O(D\eta Y)$ choices with $v<\eta Y$.
- A numerator $b$ not divisible by the lattice parameter and its positive multiplicity $u$ admit $O(Y^{3/4})$ choices in total. Section 5 handles $b>D Y^{1/4}$. There are at most $O(\eta Y^{3/4})$ choices with $b<\eta Y^{1/4}$, and at most $`O(\sqrt\eta\,Y^{3/4})`$ with $u<\eta\sqrt Y$. For the last bound use $\sum_{u\le\eta\sqrt Y}\sqrt{Y/u}$.

In Class A the main contribution uses two numerators divisible by the lattice parameter. Other combinations give at most $O(Y^{7/4})$ optimizers per plateau, and Section 4 has already excluded the final part of integer plateaus. In Class B the main contribution uses one divisible and one nondivisible numerator. The contribution from two nondivisible numerators is at most $O(Y^{3/2})$ per plateau. Class C uses two nondivisible numerators. Multiplying the number of excluded choices for one numerator by the total number of choices for the other gives a negligible proportion. First take $D$ large and then $\eta$ small.

In Classes A and C each of the two exceptional numerators already has multiplicity of the order in the table. Removing any one positive value leaves at least one exceptional numerator, and removing the main value gives the upper bound. In Class B we must also exclude the possibility that the divisible numerator is itself a mode and the main value occurs very few times. For fixed $b,u,\ell$ the number of copies of the main value is $(p-bu)/d-\ell v$. Requiring this to be less than $\eta Y$ leaves only $O(1+\eta Y)$ choices of $v$. Even after summation over $\ell\le D$ these account for a negligible proportion. Thus a typical Class B optimizer also has at least two distinct positive values each occurring on the order of $Y$ times. The assertions about the largest coordinate follow directly from the same cutoffs.

When $t\ne1$, the limiting share of the majority class strictly exceeds one half. Choosing $\delta$ small enough ensures that optimizers in the typical range of that class alone comprise more than half the total. Every median must therefore lie in the indicated range. Substituting $A=tA_i$ gives the three columns in Section 1.

## 7. The relative increase needed for the second jump can tend to zero

**Quantitative result.** For sufficiently large $X$ we can choose two integer bounds $A_-<A_+$ both asymptotic to $A_2$ and satisfying
```math
 \frac{A_+-A_-}{A_-}=O(X^{-1/100}).
```
Use subscripts for the medians of the corresponding samples. Even with such a small relative increase in the bound we still have
```math
 \frac{k_+}{k_-}\gg X^{1/20},\qquad
 \frac{E_-}{E_+}\gg X^{3/80},\qquad
 \frac{L_-}{L_+}\gg X^{1/10},\qquad
 \frac{(\log N)_-}{(\log N)_+}\gg X^{1/60}.
 \tag{5}
```
Section 1 compares two fixed factors $t_-<1<t_+$. Here both factors tend to 1. We locate the point where Class A actually reaches half the sample and choose one bound on either side. This avoids any requirement on the rate of convergence to $\lambda_2$. Equation (5) asserts only the existence of such a pair of bounds, and the exponents may admit improvement.

### Growth of the Class A count over short intervals

Write $`Y=X^{7/16},\,Z=\sqrt X,\,\eta=X^{-1/100},\,z=X^{1/80}`$. At $A\asymp Y$, Classes B and C and all remaining small classes are already fully included. Let $B$ be their combined count and $a_X$ the first bound at which the Class A count reaches $B$. By Section 2, $a_X\sim A_2$. Take $A_\pm=a_X\pm\lceil\eta Y\rceil$.

We estimate the Class A counts on either side of $a_X$. Consider only integer plateaus with $p\in[Z/2,Z]$. By the estimate for a strict upper bound in Section 3, every such plateau contains the range $h\asymp Y$, and $2h<p-1$. Let $U_0$ be the constant obtained from $U_T$ by retaining only terms with $g_{bc}=1$. If $h$ has no prime factor at most $z$, then
```math
 U_T(h)=U_0+O_\nu(X^{-1/80+\nu})\quad(\nu>0).
```
Indeed, for each $g>1$ the sum of the coefficients with $g_{bc}=g$ is at most
```math
 g\left(\sum_{g\mid T_b}1/T_b\right)^2\ll_\nu g^{-1+\nu}.
```
Here we use the congruence estimate in [Section 4 of the pointwise leading-term estimates](three-values-estimates-and-limit-laws.md). The remaining $g$ are divisors of $h$ exceeding $z$, of which there are $X^{o(1)}$. The leading term for integer plateaus gives $k=U_0h+o(\eta Y)$, where $U_0\ge1$.

Take the values of $h$ for which $U_0h$ lies in the middle third of $(A_-,a_X)$ or of $(a_X,A_+)$, respectively. Each interval has length of order $\eta Y$. The elementary estimate below guarantees that in each there are at least a constant times $\eta Y/(\log X)^8$ values of $h$ having no prime factor at most $z$. Their $k$ still lie strictly inside the respective open intervals. Each such $h$ corresponds to a count of order $Y$ on every chosen integer plateau. Thus on either side the share of the majority class exceeds one half by at least
```math
 c\,\eta/(\log X)^8 .
 \tag{6}
```
On the left use $S_1(a_X-1)<B$, and on the right use $S_1(a_X)\ge B$. The total count has order $ZY^2$. On the left the majority here initially comprises all classes other than A. Class C and the remaining classes have share only $O(X^{-1/8})$, so Class B alone still has the margin in (6) after they are removed.

### An elementary sieve for short intervals

Group the primes up to $z$ into intervals $(y_i,y_i^2]$, where $y_i=z^{1/2^{i+1}}$ and the indices run from $i=0$ through the last interval with $y_i\ge4$. All remaining primes are less than 16 and can be sieved out directly. For each interval,
```math
 \sum_{y_i \lt p\le y_i^2}\frac1p\le4,\qquad
 V_i=\prod_{y_i \lt p\le y_i^2}(1-1/p)\ge e^{-5}.
```
The first bound follows from $n=\lfloor y_i^2\rfloor$ and $\sum_{p\le n}\lfloor n/p\rfloor\log p\le\log(n!)\le n\log n$. The second uses $p\ge5$. The product of the $V_i$ and the factors for the remaining small primes is at least a constant times $(\log X)^{-8}$.

For a given integer let $H_i$ be the number of primes in interval $i$ dividing it. Use the even-order inclusion–exclusion upper bound
```math
 P_i=\sum_{j=0}^{14+2i}(-1)^j\binom{H_i}{j},\qquad
 Q_i=\binom{H_i}{15+2i}.
```
Then $0\le P_i-\mathbf1_{H_i=0}\le Q_i$. Hence the indicator of passing all the intervals is at least $\prod_i P_i-\sum_i Q_i\prod_{j\ne i}P_j$. Multiply this by the indicator of passing the remaining small primes.

Evaluate each divisibility condition using its density $1/d'$, multiplying the densities of coprime factors. The mean of $P_i$ is at least $V_i$ and that of $Q_i$ is at most $4^{15+2i}/(15+2i)!$. The total relative deduction is at most
```math
 e^5\sum_{i\ge0}\frac{4^{15+2i}}{(15+2i)!}<0.13 .
```
On an actual interval the rounding error for each divisor is at most 1. Within each product in the expansion the divisors are distinct, and the largest divisor is bounded by a fixed constant times
```math
 z^{1+\sum_{i\ge0}(14+2i)2^{-i}}=z^{33}.
```
The total error is $O(z^{33}\log\log X)=o(\eta Y/(\log X)^8)$ since $33/80<7/16-1/100$. This proves the required lower bound.

### From differences in counts to differences in medians

The margin in (6) stays positive as long as the total proportion discarded is $O(1/z)$.

- Class B on the left. Discard optimizers with $h<Z/z$, losing a proportion $O(z^{-7/4})$. Also exclude optimizers with two nondivisible numerators, whose proportion is $O(Z^{-1/4})$. In the notation of Section 6 the condition $b<Z^{1/4}/z$ costs a proportion $O(1/z)$. Suppose the multiplicity of the divisible numerator satisfies $v<Z/z^2$ or there are fewer than $Z/z^2$ copies of the main value. Fix the nondivisible numerator and its multiplicity. For given $\ell$ the number of possible $v$ is at most a constant times $\min(Z/\ell^2,1+Z/z^2)$. Summing over $\ell$ gives at most $O(Z/z)$, so the loss is again $O(1/z)$. The remaining optimizers thus make up more than half the sample and satisfy $k\ll Z^{3/4}$, $E\ge Z/z^2$, $L\gg Z^{1/4}/z$ and $\log N\gg(Z/z)^{1/3}$.
- Class A on the right. Discard optimizers with $k<Y/z$, losing a proportion $O(z^{-2})$. Exclude plateaus with $p\le C Y$ at a cost of $O(Y/Z)$, taking $C$ sufficiently large. On the remaining plateaus the share of optimizers using a nondivisible numerator or just one exceptional numerator is at most $O(Y^{-1/4})$. Those with some $\ell>z$ have share $O(1/z)$. Thus more than half the sample simultaneously satisfies $k\ge Y/z$, $E\ll Y$, $L\ll z$ and $\log N\ll Y^{1/3}$.

Taking ratios gives (5).

## 8. Estimates and numerical checks for the two critical scales

### Estimating the critical scales using finite periods

Write $U=\tfrac12\sum W_{d,0}$. Since $U_T\ge1$ and its mean is $8-4\zeta(2)$,
```math
 U/(8-4\zeta(2))\le C_1\le U .
```
For each Class B cell let $f_2$ denote the part of $f$ obtained by retaining only $\ell=2$. It is a positive constant, and $\langle f\rangle_s=2f_2$. Indeed, once the conditions modulo $2d^2$ are given, put $h=s+dn$. The additional condition modulo $T_\ell$ specifies exactly one residue of $n$. Averaging over all lifts of $(b,u)$ and $n$ gives $1/T_\ell$ times the original contribution. Now use $\sum_{\ell\ge2}1/T_\ell=2$.

Thus $D_2$ can be computed directly. In the formula for $C_2$ replace $f$ by $f_2$ to obtain $V$. By convexity,
```math
 2^{-4/3}V\le C_2\le V .
```
Hence the coefficient of the first critical scale lies between $(D_3/V)^{3/7}$ and $2^{4/7}$ times that value. The second lies between $\sqrt{D_2/U}$ and $\sqrt{8-4\zeta(2)}$ times that value.

**Numerical scales only.** The two pairs of endpoints are approximately 0.1543, 0.2293 and 0.2367, 0.2821. These values come from numerical quadrature. They give neither the exact coefficients nor error estimates for finite $X$. Equations (1) through (6) are independent of these decimals.

The following code uses midpoint quadrature. To compute $\pi_{d,i,l}$, first fix the residues of the four variables $b,c,u,v$ modulo $d$. Add multiples of $d$ to each variable. Then $j$ is unchanged and the increment in $h\bmod d$ is a linear form in the four multipliers with coefficients $bu,cv,bj+(q_b(d-1)+b(b-d))/2,cj+(q_c(d-1)+c(c-d))/2$, respectively. This follows by direct expansion using the fact that $n(n-1)$ is even. Hence $h$ is uniform in the residue class determined by the corresponding greatest common divisor.

~~~python
from math import gcd,sqrt,gamma,pi,prod
from collections import Counter
from functools import lru_cache
ds=1,2,3,5,6,7
def category(d,j,e):
    if j==e==0:return 'a'
    if d!=6:return 'b' if j else 'c'
    if j in (1,5) or j in (2,4) and not e%2 or j in (0,3) and e in (0,2,3,5):return 'b'
    return 'c'
def F(b,u,d):
    return u*(b*(b-d)+(u-1)*(b*b%d))
def part(d):
    W=2*d*d; r=Counter()
    for b in range(W):
        if not b%d:continue
        I=gamma(.25)*gamma(1.5)/gamma(1.75)/2/(b*b%d)**.25
        for u in range(W):
            j=b*u%d
            g,m=divmod(F(b,u,d)+j*(d-j),2*d)
            assert not m
            if category(d,j,g%d)=='b':
                r[j,g%d]+=(2*d)**.75*I/W**2
    return r

def prob(d,b,c):
    def coeff(b,j):
        return b*j+((b*b%d)*(d-1)+b*(b-d))//2
    val=0
    for u in range(d):
        for v in range(d):
            j=(b*u+c*v)%d
            e,m=divmod(F(b,u,d)+2*(b*c%d)*u*v+F(c,v,d)+j*(d-j),2*d)
            assert not m
            g=gcd(d,b*u,c*v,coeff(b,j),coeff(c,j))
            val+=sum(g for k in range(d) if (k-e)%g==0 and category(d,j,k)=='c')
    return val/d**3

def integ(f,r=1):
    return sum(f(r*(i+.5)/N) for i in range(N))*r/N
def mass(d,beta):
    def P(z):
        return prod(min(1,max(0,1+e/2-sqrt(e)*(z+sqrt(d)/2))) for e in ds if e!=d)
    if not beta:return sqrt(2/d)*P(0)
    return sqrt(2/d)*2**(beta/2)/(1+beta)*integ(lambda y:beta*y**(beta-1)*P(y),1/sqrt(d))

@lru_cache(None)
def volume(d,q,r,t):
    return pi/3*(2*d)**1.5*integ(lambda x:1/sqrt(q+2*t*x*x+r*x**4)+1/sqrt(r+2*t*x*x+q*x**4))
def main():
    a=b=c=e=0
    for d in ds:
        f=part(d); z=mass(d,0)
        aa=z/2
        bb=z*4/(7*d)*sum(l**(-4/3) for l in f.values())
        ee=mass(d,1.75)*8/(7*d)*sum(f.values())
        cc=mass(d,1.5)/(2*d*d)*sum(prob(d,i,j)*volume(d,i*i%d,j*j%d,i*j%d) for i in range(1,d) for j in range(1,d))
        a+=aa;b+=bb;c+=cc;e+=ee
    print('U, V, D3, D2',a,b,c,e)
    print('Endpoints for the first scale', (c/b)**(3/7),(2**(4/3)*c/b)**(3/7),'Endpoints for the second scale',sqrt(e/a),sqrt(e/a*(8-4*pi*pi/6)))
N=16384
main()
~~~

### Exact computation of the plotted medians

The plots in the [offline reader](../../../reader.html#page/turnover) count individual optimizers in the sample space. Counts for the four classes come from [counting by plateau](../../../lab/math_ai/theory/three_counts.py). Positive offsets and negative deficits form a separate group labeled Other. The ordinary lattices include the extra optimizers at their critical points. The three medians are computed by [enumerating numerators and multiplicities](../../../lab/math_ai/theory/three_shapes.py). For even sample sizes we take the lower of the two middle values in sorted order. In both examples the two middle values agree.

1. For the first 381 targets use the table listing the counts for all real optimizers individually. Thereafter include positive offsets using the [table of equality cases at right endpoints](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and add the off-lattice optimizers associated with the square-root-of-2 lattice using the [critical-case formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md).
2. Given $d,p$, write $G=p^2-dp-2dM$. After removing the numerator $d$, use at most two distinct numerators. Apply the formula for $G$ in Section 5, with unused slots contributing zero. For each choice, indexed by the residue of the total numerator and by $G$, store the required sum of numerators, largest multiplicity, total multiplicity and largest numerator. After adding copies of the main numerator we can calculate $E,L$. On integer plateaus first use $d=1$ to generate integer optimizers containing 1, then use $d=4$ to generate integer optimizers without 1 and optimizers containing nonintegral half-integers.
3. The enumeration bounds follow from $F_b(u)\ge u(u-1-\lfloor d^2/4\rfloor)$ whenever $q_b>0$. For a divisible numerator $b>d$ we have $F_b(u)\ge u(b-d)^2$. The only case requiring separate treatment is $d=4,b=2$. The other numerator must be odd and occur at least twice. The cross term together with $F_2(u)$ is then at least $4u$.
4. Group by count and accumulate separate frequencies of $E$ and $L^2$. Merge in increasing order of $k$ and take medians. Compare squared values using integer arithmetic throughout. When the website is generated the two algorithms must agree on the number of targets for each count.
