# Counting targets with minimum exception count two

Consider only targets $M$ admitting an exact optimizer, a vector with $T(x)=g(M)$ and $\Phi(x)=M$. Delete zero entries and then all occurrences of a most frequent positive value. Let $E(M)$ be the minimum number of remaining entries over all exact optimizers. We count the targets satisfying $E(M)=2$. Two exceptions together with the mode give at most three distinct positive values, so this is equivalent to $R_3(M)=2$ under the [restriction to at most three values](three-values-coverage-increments.md). All logarithms are natural.

**Theorem.** For every $0<\epsilon<1/4$,
```math
\boxed{\displaystyle
\#\{1\le M\le X:E(M)=2\}
=C_2\,\frac X{\sqrt{\log X}}
-B_7\,\frac X{(\log X)^{3/4}}
+O_\epsilon\left(\frac X{(\log X)^{1-\epsilon}}\right).}
\tag{1}
```

Here $C_2\approx2.887434673167$ and $B_7\approx0.000433877$. In particular the leading term gives an asymptotic equivalent. **The second term comes entirely from the lattice with denominator √7.** Some sums of two squares have all their representations on the coordinate axes modulo 7, while others have them all on the diagonals. When a row requires the other position, neither changing signs nor interchanging coordinates can help. We prove that none of the other denominators incurs a loss of the same order.

Set $`D=\{1,2,3,5,6,7\}`$, $a_d=(\sqrt d-1)/2$, and $c=\sqrt2-1/2$. Use the lattice proportions in the [distribution of the minimum-sum error](../../../01-bounds/error-distribution.md) and the Landau–Ramanujan constant
```math
J_d(x)=\sqrt d\int_{\max(x,a_d)}^c
\prod_{e\in D\setminus\{d\}}[1-\sqrt e(t-a_e)]_0^1\,dt,\qquad
K=\frac1{\sqrt2}\prod_{\ell\ {\mathrm{prime}},\ \ell\equiv3\ (4)}(1-\ell^{-2})^{-1/2}.
```
Brackets denote truncation to $[0,1]$. An integral is zero if its lower limit is at least its upper limit. The exact leading constant is
```math
\boxed{\displaystyle
C_2=\sqrt2 K\left(
2J_1(0)+3J_1(1/2)+2J_2(0)
+\frac{14}{3}\big(J_3(0)+J_6(0)\big)
+\frac{142}{25}J_5(0)+\frac{62}{7}J_7(0)\right).}
\tag{2}
```

The second coefficient is $B_7=10\cdot 2^{3/4}K_7 J_7(0)$, with the product for $K_7$ given in (9).

On integer plateaus the range of large deficits contributes $3J_1(1/2)$. The coefficient $1$ comes from integer optimizers with mode 2 and $2$ from optimizers with two nonintegral half-integers. Counting only sums of two triangular numbers misses both contributions.

Equation (1) also gives the count for a minimum of three exceptions. By the [one-exception count](minimum-one-exception.md), there are $O(X^{3/4})$ targets with $E\le1$. The [large-deficit theorem for three-term constructions](four-values-suffice-for-minimum-exceptions.md) and the [count of targets without exact optimizers](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md) show that targets with $E\ge4$ or no exact optimizer together number $O(\sqrt X)$. Passing to the complement changes the deduction for the denominator √7 into a positive correction,
```math
 \#\{1\le M\le X:E(M)=3\}
 =X-C_2\,\frac X{\sqrt{\log X}}
 +B_7\,\frac X{(\log X)^{3/4}}
 +O_\epsilon\left(\frac X{(\log X)^{1-\epsilon}}\right).
```

We first give pointwise tests, then count the targets. In counting we can estimate the total number lost to directional constraints. In deciding a single case we must retain those constraints.

## 1. Possible modes in the pointwise test

First determine the minimum sum from the [general formula](../../01-minimum-sum/minimum-sum-formula.md). The following pointwise results apply to all zero-offset plateaus for $M\ge381$. Write
```math
T=g(M)=p/\sqrt d,\qquad p=dn+j,\quad 0\le j \lt d,\qquad
H_d(p)=d\binom n2+nj,\quad h=H_d(p)-M .
```
The deficit $h$ may be negative. Each positive-offset plateau contains only one or two targets, accounting for $O(\sqrt X)$ targets in all. We may neglect them in (1).

Set $`\Delta=T^2-2M=\sum_i x_i^2+2\sum_{i<k}\{x_ix_k\}`$. Consider the candidate $u/\sqrt2$ strictly below $T$, with $u=\lceil\sqrt2T\rceil-1$. By $M\ge H_2(u)+1$ and $H_2(u)\ge u(u-2)/4$,
```math
\Delta\le\sqrt8\,T-7/2,\qquad T>28. \tag{3}
```

**With at most two exceptions, the mode $x$ must have integral square.** Suppose $x^2$ is nonintegral. Multiply every copy of $x$ by $1-\epsilon$ and divide the other entries by $1-\epsilon$. For sufficiently small positive $\epsilon$, the products of modal entries have unchanged floors. Cross products are unchanged and the floors of the other products cannot decrease. If the modal entries summed to more than $T/2$, the total would strictly decrease, contradicting optimality. Thus the other entries, at most two in number, sum to at least $T/2$. This implies $\Delta\ge T^2/8$, contrary to (3).

By the [classification over the reals](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), integer plateaus use the half-integer lattice and the others have denominator $\sqrt d$. At $d=2$ there are also [two off-lattice solutions](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) with multiplicities $8$ and either $p/4-3$ or $p/4-5$. All exceed 2 when $T>28$, so these solutions are excluded. The mode on an integer plateau must therefore be a positive integer. On the other lattices it must be a positive integer multiple of $\sqrt d$ since $d$ is squarefree.

- If $x\ge3$ then $\Delta\ge3T-9/2$, because every exception $y$ satisfies $y^2-3y\ge-9/4$. This contradicts (3).
- For $d=2$ we must still rule out $x=\sqrt8$. The same argument gives $\Delta\ge\sqrt8 T-4$. But the [preceding candidate on the lattice with denominator √2](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) gives $M\ge H_2(p-1)+3$, forcing $\Delta\le 2p-15/2$.
- On an integer plateau, mode 1 with any nonintegral entry requires exactly two nonintegral half-integers. Their two edges to each 1 add 2 to $\Delta$. Again $\Delta\ge3T-9/2$.

Thus on noninteger plateaus we need only consider mode $\sqrt d$. Integer plateaus allow three cases, namely integer solutions with mode 1 or 2 and solutions with mode 2 and two nonintegral half-integers.

**After choosing at most two exceptions, the sum constraint holds automatically.** Use two slots, filling unused slots with zero. If their entries sum to $W$ and the main value is $x$, insert $(T-W)/x$ copies of the main value. Congruences ensure this is an integer. Use the expansion of the objective as an algebraic identity even before proving this integer nonnegative. Products among the main entries and between them and either slot are integral, so
```math
\Delta=x(T-W)+y^2+z^2+2\{yz\}\ge x(T-W)+W^2/2 .
```
If $W>T$, the right side exceeds $T^2/2$, contradicting (3). We can therefore always complete the vector. Conversely, constructing such a vector proves $E\le2$ without having to verify that the main value is a mode.

## 2. Exact criteria by numerator residue and deficit

Let $`\mathcal B=\{u^2+v^2:u,v\in\mathbb Z\}`$, including zero. In every case first test $E\le2$, **then exclude $E\le1$**.

### Noninteger plateaus, $d=2,3,5,6,7$

The two slot numerators $b_1,b_2\ge0$ may include zero or $d$. Enumerate $0\le r\le s<d$ subject to $r+s\equiv j\pmod d$. Prescribe residues $r,s$ for $b_1,b_2$, respectively. Put $R=rs\bmod d$. By the [lattice loss formula](../../02-counts-and-inverse-questions/recurring-counts.md),
```math
b_1(b_1-d)+b_2(b_2-d)+2R=2dh-j(d-j).
```

**Odd $d$.** Put $u=b_1+b_2-d,\ v=b_1-b_2$. The conditions are
```math
\begin{aligned}
u^2+v^2&=4dh+c_{rs}, &c_{rs}&=d^2-2j(d-j)-4R,\\[0pt]
(u,v)&\equiv(j,r-s)\pmod d, & u+d&\ge |v|.
\end{aligned}\tag{4}
```
The right side is odd, so $u,v$ have opposite parity. The recovered values $(d+u\pm v)/2$ are automatically integral.

**Even $d$.** Put $(u,v)=(b_1-d/2,b_2-d/2)$. The conditions are
```math
\begin{aligned}
u^2+v^2&=2dh+c_{rs}, &c_{rs}&=d^2/2-j(d-j)-2R,\\[0pt]
(u,v)&\equiv(r-d/2,s-d/2)\pmod d,& u,v&\ge-d/2 .
\end{aligned}\tag{5}
```

The existence of a valid row in (4) or (5) is equivalent to $E\le2$. With just one slot of numerator $b$, all remaining numerators are $d$. Hence
```math
E\le1\ \Longleftrightarrow
\ \exists b\ge0,\quad b\equiv j\pmod d,\quad H_d(b)=h,
\qquad E=0\ \Longleftrightarrow\ j=h=0 .
```

In particular $d=2$ requires no directional test. Squares modulo 4 determine the parity pattern. We may reorder the coordinates and take nonnegative roots. The pointwise test is

| $j$ | $E\le2$ | Cases $E\le1$ to exclude, with $m$ a nonnegative integer |
|---:|---|---|
| 0 | $h\in\mathcal B$ or $2h+1\in\mathcal B$ | $h=m(m-1)$ |
| 1 | $4h+1\in\mathcal B$ | $h=m^2$ |

Here we use that $n,2n,4n$ either all belong to $\mathcal B$ or all lie outside it.

### Integer plateaus $k=p$

Put $L=2h-k$, $\kappa=k\bmod2$, and $t=h-\lfloor k/2\rfloor$. Then $E\le2$ is equivalent to at least one of the following conditions.

| Main value and two slots | Pointwise criterion |
|---|---|
| A. 1 and two integers | $4h+1\in\mathcal B$ |
| B. 2 and two integers | $L+2\in\mathcal B$ |
| C. 2 and two nonintegral half-integers | $4t+1=u^2+v^2$ with $u,v\ge0$, $u\equiv k\pmod2$, $v\le u+1$ |

Case A is a sum of two triangular numbers. Both roots in a two-square representation of $8h+2$ must be odd. Take their absolute values, add 1 to each and divide by 2 to obtain the two entries. In B use slots $y,z$, so $L+2=(y-1)^2+(z-1)^2$. Conversely, take nonnegative roots and add 1 to each. Then $y+z\equiv L\equiv k\pmod2$.

In C write the two entries as $a+1/2,b+1/2$, where $a,b$ are nonnegative integers. Completion by twos requires $a+b+1\equiv k\pmod2$. The [half-integer loss formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) reduces to
```math
L=a(a-1)+b(b-1)-\kappa,\qquad
4t+1=2(L+\kappa)+1=(a+b-1)^2+(a-b)^2 .
```
Take $u=|a+b-1|,\ v=|a-b|$ to obtain the stated condition. Conversely use $a,b=(u+1\pm v)/2$. We cannot freely interchange $u,v$ here.

Finally, C cannot occur with a single exception. Using only one slot in A and B yields
```math
E\le1\ \Longleftrightarrow\ h\text{ is a nonnegative triangular number or }L+1\text{ is a square},
\qquad E=0\ \Longleftrightarrow\ h=0\text{ or }L=0 .
```

### Three targets where simpler tests give the wrong answer

- **Target 967**, $k=45,\ h=23$. Cases A and B require 93 and 3, respectively, and both fail. In C take $(u,v)=(1,2)$, using 21 twos together with $5/2,1/2$. Hence $E=2$.
- **Target 1,343**, $k=53,\ h=35$. Cases A and B require 141 and 19, and both fail. For C the only nonnegative roots up to order are given by $37=1^2+6^2$. The minimum sum is odd, so $u=1$ is forced, but $6>1+1$. A vector of 39 ones together with $8,4,2$ works, giving $E=3$.
- **Target 4,299**, $d=5,\ p=210,\ j=0,\ h=6$. The right sides in (4) are $145,129,141$. Only $145=8^2+9^2$ is a sum of two squares. Its row requires both coordinates divisible by 5, yet $25\nmid145$. Taking 38 copies of the numerator 5 and $3,7,10$ works, so $E=3$.

The [error bound of 3](../../01-minimum-sum/minimum-sum-formula.md) verifies minimality in all three cases. For each target, range over $e\in D$. Take the largest numerator $\lceil T\sqrt e\rceil-1$ giving a sum strictly below $T$, then maximize the objective over the six elementary families. The three maxima are $961,1335,4294$, respectively. Adding 3 to each still leaves it below the target.

## 3. Three counting tools

We need only fixed moduli. We use the [corollary on page 35 of Mitsui's paper](https://www.jstage.jst.go.jp/article/jjm1924/26/0/26_0_1/_pdf#page=35) and [Kai's modern formulation, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816#page=2). Over $\mathbb Q$ these give the prime number theorem in a fixed reduced residue class. Over $\mathbb Q(i)$ they give angular equidistribution of Gaussian primes in every fixed invertible residue class, with limiting mass proportional to arc length. More precisely, for norm at most $Y$ and weight the logarithm of the norm, the error $O(Y\exp(-c_0\sqrt{\log Y}))$ is uniform in the angular interval. The constant $c_0>0$ may decrease with the modulus. Partition the sector into finitely many convex sets and take scale $\sqrt Y$ in the original theorem. The coordinate axes contain only $O(\sqrt Y)$ points. We derive the two-square counts, overlap bounds, and directional results used below.

### 1. Sums of two squares in a fixed arithmetic progression

Write $b(n)=1_{\mathcal B}(n)$. This section counts positive integers only. Set $e_p=2$ for primes $p\equiv3\pmod4$ and use 1 otherwise. Put
```math
\lambda_q=\prod_{p\mid q}(1-p^{-e_p}),\qquad
G_q=\{a\in(\mathbb Z/q\mathbb Z)^\times:a\equiv1\pmod{\gcd(4,q)}\}.
```
For $a\in G_q$,
```math
\sum_{\substack{n\le Y\\n\equiv a\ (q)}}b(n)
=\frac{K\lambda_q}{|G_q|}\frac Y{\sqrt{\log Y}}+O_q(Y/\log Y).
\tag{6}
```
This includes $q=1$, for which $|G_1|=1$. Compare the leading term with the [classical formula in Gorodetsky, Section 1A](https://arxiv.org/pdf/2111.12662#page=1).

**Derivation.** Unique factorization in the Gaussian integers gives $b(n)=1$ if and only if the exponent of each prime is a multiple of $e_p$. Put $\Lambda_b(p^k)=e_p\log p$ for $k\ge1,\ e_p\mid k$ and zero elsewhere. Expanding prime by prime gives
```math
b(n)\log n=\sum_{md=n}b(m)\Lambda_b(d).
```
For each $a\in G_q$ the sum of $\Lambda_b$ in this residue class up to $y$ is
$y/(2|G_q|)+O_q(y\exp(-c_0\sqrt{\log y}))$. Indeed, among first powers only odd primes congruent to $1\bmod4$ and the prime 2 occur. The Chinese remainder theorem gives one reduced class modulo $\operatorname{lcm}(4,q)$, whose totient is $2|G_q|$. Higher powers are absorbed by the error.

Put $B_q(Y)=\sum_{m\le Y,(m,q)=1} b(m)$ and $U_q(Y)=\sum_{m\le Y,(m,q)=1}b(m)/m$. For fixed $m$ satisfying $b(m)=1$ and coprime to $q$, we have $a/m\in G_q$. Thus multiplying the left side of (6) by $\log Y$ gives
```math
\frac{Y}{2|G_q|}U_q(Y)+O_q(Y).
```
The change of weight costs at most $\sum_{n\le Y}\log(Y/n)=O(Y)$. The prime number theorem errors are summable after grouping by $2^j\le Y/m<2^{j+1}$.

Sum over $G_q$. Put $V(t)=\int_1^{e^t}B_q(y)y^{-2}dy$. Then $U_q(e^t)=V(t)+O(1)$ and almost everywhere $V'(t)=V(t)/(2t)+O_q(1/t)$. Integrating $(V(t)/\sqrt t)'=O_q(t^{-3/2})$ gives $U_q(e^t)=A_q\sqrt t+O_q(1)$. To identify the constant, write $F_q(s)=\sum_{(n,q)=1}b(n)n^{-s}$. Then
```math
F_1(s)^2=\frac{\zeta(s)L(s,\chi_4)}{1-2^{-s}}
\prod_{p\equiv3\ (4)}(1-p^{-2s})^{-1},
\qquad F_q(s)=F_1(s)\prod_{p\mid q}(1-p^{-e_p s}).
```
Since $L(1,\chi_4)=\pi/4$ we have $F_q(1+z)\sim\sqrt\pi K\lambda_q/\sqrt z$. On the other hand the same function equals $z\int_0^\infty U_q(e^t)e^{-zt}dt$, so $A_q=2K\lambda_q$. Substitution gives (6).

### 2. Two distinct translates have lower-order overlap

For a fixed nonzero integer $a$,
```math
\#\{n\le Y:n,n+a\in\mathcal B,\ n\ge1\}\ll_a Y/\log Y .
\tag{7}
```

Here is a short sieve argument. For $p\equiv3\pmod4,\ p\nmid a$ forbid the residues modulo $p^2$ for which $p$ divides $n$ or $n+a$ exactly once. The forbidden proportion is $\eta_p=2(p-1)/p^2$. Let $B$ denote the size of the set being counted and form its exponential sum $S(\alpha)=\sum_n e^{2\pi i n\alpha}$.

Take squarefree products $d\le Y^{1/4}$ of these primes, including 1. Subtract $\eta_p$ from the indicator of each forbidden set, then multiply over $p\mid d$. On the set being counted this product is identically $\prod(-\eta_p)$, and the sum of the squared moduli of its Fourier coefficients is $\prod\eta_p(1-\eta_p)$. All local zero frequencies have been removed, so the reduced denominator of each frequency has exactly the prime factors of $d$. Apply Cauchy–Schwarz and sum over the disjoint frequency sets to obtain
```math
B^2\sum_{d\le Y^{1/4}}\prod_{p\mid d}\frac{\eta_p}{1-\eta_p}
\le\sum_\alpha |S(\alpha)|^2\ll YB .
```
Here $d$ ranges only over these products. On the right, denominators are at most $\sqrt Y$, so the frequencies are separated on the circle by at least $1/Y$. Bounding the value at each point by the mean plus the total variation on an interval of length $1/Y$ about it gives the upper bound $Y\int_0^1|S|^2+2\int_0^1|SS'|\ll YB$.

The sum on the left is bounded below by a positive constant times $\log Y$. Restrict to $p\le Y^{1/16}$. Before truncating $d$ the product is $\prod(1-\eta_p)^{-1}\asymp_a\log Y$. After normalization this corresponds to independently including each prime $p$ with probability $\eta_p$, giving $\mathbb E\log d=\sum\eta_p\log p=(\log Y)/16+O_a(1)$. Both estimates follow by partial summation from the prime number theorem. Truncating at $Y^{1/4}$ retains at least half the weight and proves (7).

### 3. Establish the residue first, then choose the direction

**Direction lemma.** Fix $`\ell\in\{3,5,7\}`$. Apart from $O_\epsilon(Y/(\log Y)^{1-\epsilon})$ sums of two squares in $1\le N\le Y$, the following holds. For every residue $`z_*\bmod 2\ell`$ already realized by a representation $`|z_*|^2=N`$ and any prescribed open arc of length $\pi/2$, a congruent representation $z=u+iv$ exists with argument in that arc. The exceptions are counted by **distinct $N$**.

The qualification “already realized” is essential. The next section determines when the congruence is soluble. In particular, equal norms modulo 7 alone do not guarantee a global representation in the prescribed class.

**Swapping factors at fixed norm.** Put $R=\mathbb Z[i]/\ell$ and $`G=\{\gamma\in R^\times:\gamma\bar\gamma=1\}`$. For each $p^k\parallel N$ in $N$ with $p\equiv1\pmod4,\ p\ne\ell$, choose a Gaussian prime $\pi_p$ of norm $p$. Starting from $`z_*`$, write all the factors for these $`p`$ as $`\bar\pi_p^k`$, retaining the unit and all untouched factors. Call the result $`z_0`$. Unique factorization lets us recover $`z_*`$ by replacing selected copies of $\bar\pi_p$ with $\pi_p$. Each swap preserves the residue modulo 2 and has the following effect modulo $\ell$ and on the argument.
```math
(g_p,\theta_p)=(\pi_p/\bar\pi_p\bmod\ell,\ 2\arg\pi_p).
```

Swap each factor independently with probability $1/2$. Denote the combined multiplier and rotation by $(g,\theta)$. Fix a sequence of swaps recovering $`z_*`$ with multiplier $`g_*`$. Then $`\Pr(g=g_*)\ge2^{1-|G|}`$. Indeed, each new random swap changes the support $S$ in the finite group to $S\cup g_p S$. If the support stays fixed, the smallest positive probability cannot decrease. If it grows, the new smallest positive probability is at least half the old one. The support grows at most $|G|-1$ times.

**Estimating only nonzero angular frequencies.** For a complex character $\chi$ of the finite abelian group $G$ and an integer $m$,
```math
A_{\chi,m}=\mathbb E[\chi(g)e^{im\theta}]
=\prod_{p^k\parallel N,\ p\equiv1\ (4),\ p\ne\ell}
\left(\frac{1+\chi(g_p)e^{im\theta_p}}2\right)^k .
```
The trigonometric polynomial
```math
P(t)=(1+\cos t)^3(\cos t-1/\sqrt2)
```
is nonpositive for $|t|\ge\pi/4$ in the principal range and has circular mean $(5/2)(3/4-1/\sqrt2)>0$. Let $t_0$ be the center of the target arc minus $\arg z_0$. If no representation qualifies, then $`\mathbb E[1_{g=g_*}P(\theta-t_0)]\le0`$. After expansion, the zero angular frequency contributes the mean of $`P`$ times $`\Pr(g=g_*)`$, bounded below by a fixed positive constant. Only finitely many other terms remain and their coefficients are uniformly bounded. Hence for any fixed positive integer $v$,
```math
\sum_{\chi,\ 1\le |m|\le4}|A_{\chi,m}|^{2v}\gg_{\ell,v}1 . \tag{8}
```
This holds for every initial choice of the $\pi_p$. Excluding $m=0$ deliberately lets us count losses due solely to impossible congruences separately.

**Summing over integers.** For each $p$ independently average the initial choice uniformly over the eight Gaussian primes of norm $p$. Fix $(\chi,m)$ and put $f(N)=b(N)\mathbb E_{\pi}|A_{\chi,m}|^{2v}$, setting it to zero off the sums of two squares. This is a multiplicative function with values in $[0,1]$. For the split primes above,
```math
f(p)=\frac18\sum_{|\pi|^2=p}
\left|\frac{1+\chi(\pi/\bar\pi\bmod\ell)e^{2im\arg\pi}}2\right|^{2v}.
```
In every invertible residue class the angular mean is $\rho_v=4^{-v}\binom{2v}v$ since $m\ne0$. The Gaussian prime theorem stated at the start of this section and partial integration against the fixed trigonometric polynomial give
```math
\sum_{p\le Y}f(p)\log p
=\tfrac12\rho_v Y+O_{\ell,v}(Y\exp(-c_1\sqrt{\log Y})).
```
The factor $1/2$ comes from the condition $p\equiv1\bmod4$. Averaging over the eight primes avoids bias from fixing a particular associate. Inert rational primes satisfy $b(p)=0$. Their Gaussian norms are $p^2$, so their contribution to the error is only $O(\sqrt Y\log Y)$.

Thus $\sum_{p\le Y}f(p)/p=\tfrac12\rho_v\log\log Y+O_{\ell,v}(1)$. The Euler product gives $\sum_{n\le Y}f(n)/n\ll(\log Y)^{\rho_v/2}$. Expand $\log n$ by the exact prime powers dividing the integer and relax the summation conditions to obtain
```math
\sum_{n\le Y}f(n)\log n
\le\sum_{a\le Y}f(a)\sum_{p^k\le Y/a}k\log p
\ll Y(\log Y)^{\rho_v/2}.
```
Count $n\le\sqrt Y$ separately and divide the remaining bound by $\tfrac12\log Y$. Since $\rho_v\to0$, choose the moment so that $\rho_v/2<\epsilon$. Averaging (8) over the initial choices and summing over $N$ proves the direction lemma.

## 4. Coefficients for each denominator and the required subtraction

Let $h$ range over $0\le h<Y$, initially ignoring the actual plateau length. On noninteger plateaus fix $d,j$. Write $K\beta_{d,j}$ for the coefficient of $Y/\sqrt{\log Y}$ in the count of distinct $h$ attainable with two slots. The table lists distinct values of $c_{rs}$ exactly as in (4) and (5), **without reducing modulo the step size**. For example, at $d=6,j=1$ the rows $(0,1),(3,4)$ both give 13 and count only once.

| $d$ | $j$ | Distinct $c_{rs}$ | $\beta_{d,j}$ |
|---:|---|---|---:|
| 2 | 0 | 0, 2 | 2 |
| 2 | 1 | 1 | 2 |
| 3 | 0 | 1, 9 | $10/3$ |
| 3 | 1, 2 | 1, 5 | $16/3$ |
| 5 | 0 | 9, 21, 25 | $22/5$ |
| 5 | 1, 4 | 1, 5, 17 | 6 |
| 5 | 2, 3 | 5, 9, 13 | 6 |
| 6 | 0 | 8, 12, 14, 18 | $10/3$ |
| 6 | 1, 5 | 5, 13 | $16/3$ |
| 6 | 2, 4 | 2, 4, 8, 10 | $16/3$ |
| 6 | 3 | 5, 9 | $10/3$ |
| 7 | 0 | 25, 29, 37, 49 | $50/7$ |
| 7 | 1, 6 | 17, 29, 33, 37 | $64/7$ |
| 7 | 2, 5 | 5, 13, 25, 29 | $64/7$ |
| 7 | 3, 4 | 9, 13, 17, 25 | $64/7$ |

### Which congruence classes can be attained before imposing a direction?

Denote the right side of (4) by $N$. It is odd, with no prescription on which coordinate is odd. Also denote the right side of (5) by $N$. Here $N\bmod4$ determines the parity pattern, and for odd values the identity of the odd coordinate matters. First check $N\in\mathcal B$. We discuss only $N>0$ since zero changes the count by a bounded amount.

- **Modulo 3 or 5.** Vectors of a given nonzero norm differ by one of the units $\pm1,\pm i$. The norm kernel has $3+1=4$ elements modulo 3 and $5-1=4$ modulo 5. The four units are distinct in either case. Modulo 3 the only vector of norm zero is zero. For norm zero modulo 5 use $\mathbb Z[i]/5\simeq\mathbb F_5\times\mathbb F_5$, where conjugation interchanges the two components. For a nonzero vector we can put all factors above 5 on $2+i$ or all on $2-i$ to prescribe the vanishing component, then adjust the other by a unit. The zero vector requires precisely $25\mid N$. Thus for $d=5$ impose $25\mid N$ only in the row $c_{rs}=25$. The row $c_{rs}=5$ does not require it.
- **Modulo 6.** If $N$ is even the two coordinates have the same parity, leaving all four units available modulo 3. When it is odd only $c_{rs}=9,13,5$ remain. For 9 both residues modulo 3 vanish. For 13 we have $N\equiv1\pmod3$ and exactly one coordinate vanishes modulo 3. For $j=1$ the alternatives for $(u,v)\bmod6$ are $(3,4),(0,1)$, and for $j=5$ they are $(3,2),(5,0)$. Each pair covers both parities for the vanishing coordinate, allowing swaps and sign changes. For 5 we have $N\equiv2\pmod3$ and both coordinates are nonzero modulo 3. Order them by parity, then choose their signs independently.
- **Modulo 7.** When $7\mid N$ only the zero vector is possible. Otherwise $\mathbb Z[i]/7$ is $\mathbb F_{49}$. The norm kernel $G$ has order 8, of which the units account for half. Suppose $N$ has a prime divisor $p\equiv1\pmod4$ that is a nonsquare modulo 7. Replace one Gaussian prime factor of norm $p$ by its conjugate, or conversely. The multiplier $g=\pi/\bar\pi$ satisfies $g^4=p^{-3}=-1\bmod7$ since $\bar\pi=\pi^7$. Together with the units this covers the entire norm fiber. The next subsection treats the remaining case.

We can now apply the direction lemma to every residue already attained. For (4) take $|\arg z|<\pi/4$ to obtain $u>|v|$. In (5) when $d=6$ choose the first quadrant and take $\ell=3$. When only an odd prime modulus matters, retain the residue modulo 2 of any representation already found. For $d=2$ we have a pointwise equivalence.

### Why there is exactly one negative secondary term

Let $\mathcal T$ consist of positive sums of two squares coprime to 14 whose prime divisors congruent to $p\equiv1\bmod4$ are all squares modulo 7. For $N\in\mathcal T$, the residue $N\bmod7$ must be one of $1,2,4$. The eight representations modulo 7 split into two sets of four.

- On the axes, $uv=0$.
- On the diagonals, $u=\pm v$.

Both occur because 2 is a square modulo 7. Each set is a single orbit under the units. **For a fixed $N\in\mathcal T$ the integer representations can occupy only one of the two sets.** Unique factorization shows that all changes of representation come from multiplication by units and exchanges of conjugate prime factors. Each exchange now has $g^4=1$, so the multiplier itself is one of the images $\pm1,\pm i$ of Gaussian units modulo 7.

Label the two sets by $+1,-1$, respectively. The Gaussian product of two diagonal vectors lies on an axis, so these labels respect multiplication in $\mathcal T$. Combining the label with $N\bmod7$ gives six classes. Define
```math
\begin{aligned}
P_7(s)&=\prod_{\substack{p\equiv1\ (4)\\p\bmod7\in\{1,2,4\}}}(1-p^{-s})^{-1}
\prod_{\substack{p\equiv3\ (4)\\p\ne7}}(1-p^{-2s})^{-1},\\[0pt]
K_7&=\frac1{\Gamma(1/4)}\lim_{s\downarrow1}(s-1)^{1/4}P_7(s)>0 .
\end{aligned}\tag{9}
```
For each class the count up to $Z$ is
```math
\frac{K_7}{6}\frac{Z}{(\log Z)^{3/4}}+O(Z/\log Z). \tag{10}
```

**Equal distribution among the six classes.** First consider allowed primes to the first power. All eight Gaussian primes over the same rational prime have the same label. Among the 48 invertible residues modulo 7 each class has exactly 4. By the Gaussian prime theorem the logarithmically weighted prime sum for each class is $Z/24+O(Z\exp(-c_2\sqrt{\log Z}))$, a proportion $4/48$ of the primes congruent to $1\bmod4$. The six classes together have density $1/4$.

Follow the proof of (6), replacing $b$ by $1_{\mathcal T}$ and retaining only prime powers from the Euler product in (9). Once $m\in\mathcal T$ is fixed, the class of the other factor is determined because the six classes form a group under multiplication. Write $U(Z)=\sum_{m\le Z,m\in\mathcal T}1/m$. The count in a single class times $\log Z$ is $ZU(Z)/24+O(Z)$. Summing as before gives $V'(t)=V(t)/(4t)+O(1/t)$ and hence $U(e^t)=A t^{1/4}+O(1)$. Also $P_7(1+z)=z\int_0^\infty U(e^t)e^{-zt}dt$, whence $A=K_7\Gamma(1/4)/\Gamma(5/4)=4K_7$. Positivity of the limit in (9) follows directly by taking logarithms. Partial summation with the prime number theorem above gives $\frac14\log(1/(s-1))$ plus a term tending to a finite limit for the first powers. Higher powers converge absolutely. This proves (10).

**Subtracting column by column.** For $d=7$, equation (4) prescribes $(u,v)\equiv(j,r-s)$. In each column with $`c_{rs}\bmod7\in\{1,2,4\}`$ the prescribed vector belongs to just one of the two orbits. We must remove the class of $\mathcal T$ with the same residue and opposite label. Each column contains a single unordered residue pair. Interchanging the two numerators merely negates $v$ and cannot change the label. All numbers in $\mathcal T$ are congruent to $1\bmod4$, so a residue modulo 7 fixes the residue modulo 28. Thus for $N=28h+c_{rs}$ apply (10) with $Z=28Y+O(1)$. Each column loses
```math
\frac{28}{6}K_7\,\frac{Y}{(\log Y)^{3/4}}+O(Y/\log Y).
```
There are three such columns for $j=0$ and two each for $j=1,\ldots,6$, totaling 15. Averaging over the seven residues gives the secondary coefficient $(15/7)(28/6)K_7=10K_7$. The remaining columns incur no such loss.

**This obstruction can determine the minimum number of exceptions.** Take $p=2172,\ d=7,\ j=2,\ h=29$, corresponding to target $`335\,856`$. At smaller sums the objective in the six elementary families is at most $`335\,830`$, still below the target after adding 3. The four right sides in (4) are $817,825,837,841$. The first three have prime factors $19,3,3$, respectively, to odd exponents. The last, $841=29^2$, belongs to $\mathcal T$ and has the axial representation $(29,0)$, so all its representations are axial modulo 7. But the column $(r,s)=(0,2)$ requires $(u,v)\equiv(2,-2)$, on a diagonal. Taking 305 copies of the numerator 7 together with $2,15,20$ reaches the target exactly, giving $E=3$.

### Reproducing the leading terms in the table

First take the union over residue pairs giving the same $c_{rs}$, counting each right side only once. For different $c_{rs}$ the right sides differ by a fixed nonzero shift. By (7) each pair overlaps for only $O(Y/\log Y)$ values of $h$. Thus we can add both leading and secondary terms column by column.

**Weights by row.** All weights below have the common factor $K$ removed. Applying (6) gives the following coefficients.

- For $d=2$ the weights of $h,2h+1,4h+1$ are $1,1,2$, respectively.
- For $d=3,7$ we have $N=4dh+c_{rs}\equiv1\pmod4$. If $d\nmid c_{rs}$ the weight is $2(1+1/d)$. Otherwise $c_{rs}=d^2$, so impose $d\mid h$ and test $N/d^2=4(h/d)+1$. The weight is $2/d$.
- For $d=5$ the weight when $5\nmid c_{rs}$ is 2. For $c_{rs}=5$ divide out 5 and test $4h+1$ directly. The weight is again 2. For $c_{rs}=25$ require $5\mid h$, giving weight $2/5$.
- For $d=6$, according as $c_{rs}$ modulo 4 is $1,2,0$, divide $12h+c_{rs}$ by $1,2,4$, respectively, leaving step sizes $12,6,3$. If $3\nmid c_{rs}$, equation (6) gives weights $8/3,4/3,4/3$. If $3\mid c_{rs}$ first impose $9\mid12h+c_{rs}$, restricting $h$ to one residue modulo 3. Divide out 9 to get $2/3,1/3,1/3$ in the same way.

Thus the averages $\bar\beta_d=d^{-1}\sum_j\beta_{d,j}$ over residues for $d=2,3,5,6,7$ are, respectively,
```math
2,\quad 14/3,\quad142/25,\quad14/3,\quad62/7 .
```

In summary let $\nu_{d,j}$ be zero for $d\ne7$ and, for $d=7$, take values $3,2,2,2,2,2,2$ in order of $j=0,\ldots,6$. For fixed denominator and residue, the number of parameters in $0\le h<Y$ for which the noninteger-plateau tests of Section 2 require **exactly two slots at minimum** is
```math
K\beta_{d,j}\frac Y{\sqrt{\log Y}}
-\frac{14}{3}\nu_{d,j} K_7\frac Y{(\log Y)^{3/4}}
+O_\epsilon\left(\frac Y{(\log Y)^{1-\epsilon}}\right).
```
This already excludes the $O(\sqrt Y)$ values of $h$ attainable in a single slot. For a given minimum sum apply the result only within the actual range covered by its plateau.

### Combining the three branches on an integer plateau

Count A throughout the range in $h$ with weight 2. For B and C it suffices to count $t=h-\lfloor k/2\rfloor\ge0$, losing at most a bounded number of boundary terms.

- B requires $2t+2-\kappa\in\mathcal B$. For even $k$ divide by 2 and test $t+1$. For odd $k$ test $2t+1$. Both weights are 1.
- In C, $4t+1$ is odd. The direction lemma allows the first coordinate to have parity $\kappa$ and the second the opposite parity. Choose $|\arg z|<\pi/4$ and replace the second coordinate by its absolute value to ensure $v\le u+1$. Modulo 3 use the residue of any existing representation. The weight is 2.
- Doubling the right side in B preserves representability and gives a difference of $3-2\kappa\ne0$ from the right side in C, so (7) applies.

The difference between A and either other branch varies with $k$. Here count all pairs $(h,k)$ directly. For targets up to $X$, the three integers being tested are all $O(\sqrt X)$. The integers tested in A and B determine $h,k$. Those tested in A and C allow at most two choices of $k$. By (6) the two overlaps together contribute
```math
O\left(\left(\frac{\sqrt X}{\sqrt{\log X}}\right)^2\right)
=O(X/\log X) .
```

Finally, the one-slot test in Section 2 gives at most $O(1+\sqrt p)$ targets with $E\le1$ per plateau, hence $O(X^{3/4})$ overall. The leading term computed here therefore counts targets whose **minimum is exactly two**.

## 5. Summing over plateaus for $M\le X$

Write $F(T^-)$ for the maximum of $\Phi(x)$ subject to $T(x)<T$. For each candidate $p/\sqrt d$ put
```math
Y_p=(H_d(p)-F(T^-))_+,\quad T=p/\sqrt d,\quad
Y_p(x)=\big(Y_p-T(x-a_d)_+\big)_+ .
```
Here $`(v)_+=\max(v,0)`$. The nonnegative deficits on this plateau are precisely $0\le h<Y_p$. Candidates outside the range of the minimum-sum function automatically contribute zero. On integer plateaus use $Y_k(1/2)$ for the large-deficit range. Rounding costs only a bounded number of terms. Each plateau has at most two negative deficits. It suffices to sum to $p\le\sqrt{2dX}$. Since $g(M)=\sqrt{2M}+O(1)$, only $O(1)$ relevant candidates lie beyond that point, giving error $O(\sqrt X)$.

**Plateau lengths retain the same proportions within fixed residue classes.** For the cases $x=0$ or $d=1,x=1/2$ needed here, there exists $\delta>0$ such that
```math
\sum_{\substack{p\le\sqrt{2dX}\\p\equiv j\ (d)}}Y_p(x)
=\frac{J_d(x)}d X+O(X^{1-\delta}).
\tag{11}
```

Indeed, among the six elementary families the largest numerators giving sums strictly below $T$ are $\lceil T\sqrt e\rceil-1$. Subtract 1 on the same lattice and $`\{T\sqrt e\}`$ for other denominators. The error bound of 3 and $2H_e(b)=b^2/e-b+O(1)$ give
```math
Y_p(x)=T\left(\min\left(a_d+\frac1{\sqrt d},
\min_{e\ne d}\left(a_e+\frac{\{T\sqrt e\}}{\sqrt e}\right)\right)
-\max(a_d,x)\right)_++O(1).
```
Along $p=dn+j$ the five fractional parts have increments $\sqrt{de}$. These increments and 1 are linearly independent over the rationals, as division by $\sqrt d$ reduces the assertion to linear independence of six squarefree radicals. For any threshold $t$, the condition that the minimum exceeds $t$ describes a box. Its volume is $\prod_{e\ne d}[1-\sqrt e(t-a_e)]_0^1$ for $t<c$ and zero for $t\ge c$ because $\min_e(a_e+1/\sqrt e)=c$.

The error in the proportion for a box among the first $P$ values of $n$ is uniformly $O((\log(2P)/P)^{1/15})$. Apply the first proof in [Section 6 on the distribution of minimum-sum errors](../../../01-bounds/error-distribution.md). The increments are still algebraic integers in the same number field of degree 16. Changing the signs of the four generating radicals independently shows that a nonzero frequency is at distance at least a constant times its height to the power −15 from the nearest integer. The initial phase contributes only a factor of modulus 1. Apply partial summation in $T$, then integrate over $t$ and use $\sum T=X/\sqrt d+O(\sqrt X)$ on this residue class to get (11).

For $0\le Y\le C\sqrt X$ and $\alpha=1/2,3/4$ uniformly replace $Y/(\log Y)^\alpha$ by $2^\alpha Y/(\log X)^\alpha$. Absorb $Y<3$ in a constant and bound $3\le Y<X^{1/4}$ trivially. For the rest apply the mean value theorem and boundedness of $v|\log v|$ on $0<v\le C$. The error per plateau is $O(\sqrt X/(\log X)^{1+\alpha})$. The direction lemma costs at most $O_\epsilon(\sqrt X/(\log X)^{1-\epsilon})$ per plateau, and there are $O(\sqrt X)$ plateaus.

Substituting in (11) gives contributions $\bar\beta_d J_d(0)$ from the noninteger lattices and $2J_1(0)+3J_1(1/2)$ from the integer lattice in the leading term. Multiply the sum by $\sqrt2 K$. For the secondary term subtract only $10K_7 J_7(0)$ times $2^{3/4}$. This proves (1) and (2).

## 6. A short verification

The following code uses only the Python standard library. Generate the constants in (4) and (5) from residue pairs and compute the weights after merging identical right sides. Integrate by polynomial expansion between successive breakpoints. The last line gives the sum of the lattice proportions, the proportion of the large-deficit range on integer plateaus, the expression in parentheses in (2), and $C_2$, in that order.

~~~python
from fractions import Fraction as F
from math import sqrt, fsum
D=1,2,3,5,6,7
beta={1:F(2)}
loss=[]
for d in D[1:]:
    B=[]
    for j in range(d):
        C=set()
        for r in range(d):
            s=(j-r)%d
            C.add((2*d*d-4*j*(d-j)-8*(r*s%d))//(2 if d%2 else 4))
        def weight(c):
            if d==2:return 2 if c%2 else 1
            if d==5:return F(2,5) if c==25 else 2
            l=3 if d==6 else d
            return (2 if c%2 else 1)*F(1 if c%l==0 else l+1,l)
        if d==7:loss.append(sum(c%7 in (1,2,4) for c in C))
        B.append(sum(map(weight,C),F(0)))
    beta[d]=sum(B)/d
    print(d, *map(str,B), '=>',beta[d])
a={e:(sqrt(e)-1)/2 for e in D}
c=sqrt(2)-.5
def J(d,x=0):
    b=max(a[d],x)
    cuts=sorted({b,c}|{u for u in a.values() if u>b})
    tot=0
    for l,r in zip(cuts,cuts[1:]):
        P=[1]
        for e in D:
            if e!=d and a[e]<=l:
                s=sqrt(e)
                P=[x*(1-s*(l-a[e]))-s*y for x,y in zip(P+[0],[0]+P)]
        tot+=fsum(x*(r-l)**(i+1)/(i+1) for i,x in enumerate(P))
    return tot*sqrt(d)
assert loss==[3,2,2,2,2,2,2]
K=0.7642236535892207
A=fsum(beta[d]*J(d) for d in D)+3*J(1,.5)
print(fsum(J(d) for d in D), J(1,.5), A, sqrt(2)*K*A)
~~~

The last line is approximately $1,\ 0.059441557056,\ 2.671632352703,\ 2.887434673167$.

**Computing the secondary term.** Let $\chi_4,\chi_7$ be the nonprincipal real characters modulo 4 and 7, respectively, and set $\chi_{28}=\chi_4\chi_7$. Remove the Euler factors at 2 and 7 from $\zeta(s)L(s,\chi_4)L(s,\chi_7)L(s,\chi_{28})$, then divide $P_7(s)^4$ by the resulting product. Checking the remaining prime factors according to the two character values gives
```math
(\Gamma(1/4)K_7)^4
=\frac{12}{49} L(1,\chi_4)L(1,\chi_7)L(1,\chi_{28})
\left(
\frac{\prod_{p\equiv1\ (4),\,\chi_7(p)=-1}(1-p^{-2})}
{\prod_{p\equiv3\ (4),\,p\ne7}(1-p^{-2})}
\right)^2 .
```
Here $12/49=(1-1/2)(1-1/7)(1+1/7)(1-1/2)$. The code evaluates the three $L$-values by finite Fourier sums. For these three primitive characters, set $w_a=\exp(2\pi ia/q)$. Then $\sum_a\chi(a)w_a^n=\chi(n)\sum_a\chi(a)w_a$, as one can verify directly for $n\bmod q$. Multiply by $r^n/n$, sum, and let $r\uparrow1$ to obtain the logarithmic formula used in the code. Truncating the product in parentheses at $Y$ gives a logarithmic tail of absolute value at most $\sum_{n>Y}-\log(1-n^{-2})=\log(1+1/Y)$.

~~~python
from math import exp, gamma, isqrt, log1p
from cmath import exp as cexp, log as clog, pi
def chi4(n): return (0,1,0,-1)[n%4]
def chi7(n): return (0,1,1,-1,1,-1,-1)[n%7]
def L(q,chi):
    z=[(chi(a),cexp(2j*pi*a/q)) for a in range(1,q)]
    return (-sum(c*clog(1-w) for c,w in z)/sum(c*w for c,w in z)).real
B=12/49*L(4,chi4)*L(7,chi7)*L(28,lambda n:chi4(n)*chi7(n))
Y=10**6
sieve=bytearray(b'\1')*(Y+1)
for p in range(2,isqrt(Y)+1):
    if sieve[p]:sieve[p*p::p]=bytes((Y-p*p)//p+1)
r=fsum((int(p%4==1 and chi7(p)<0)-int(p%4==3))*log1p(-1/(p*p))
       for p in range(3,Y+1,2) if sieve[p] and p!=7)
K7=(B*exp(2*r))**.25/gamma(.25)
print(K7,10*2**.75*K7*J(7))
~~~

Run this after the preceding block to obtain $K_7\approx0.201004$ and $B_7\approx0.000433877$. The secondary coefficient is very small. The asymptotic formula gives no effective threshold suitable for finite tables.
