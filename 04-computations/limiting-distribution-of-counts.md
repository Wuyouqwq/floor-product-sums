# Limiting distribution of exact optimizer counts under uniform sampling over targets

**Sampling scheme.** Draw an integer $M$ uniformly from $1,\ldots,X$. Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$, and let $N(M)$ count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and deletion of zeros. For example, the [targets 214, 215 and 216](exact-results-through-381.md) lie on one plateau with counts 11, 11 and 6, respectively. Uniform sampling over these targets gives 216 with probability $1/3$. Uniform sampling over the 28 solutions gives it probability $6/28$. We use natural logarithms throughout.

**Limit theorem.** A typical $N(M)$ grows on the scale $\exp(\text{constant}\cdot M^{1/6})$. The coefficient of $M^{1/6}$ in the exponent has the following limiting distribution. Put
```math
\ell(M)=\log\max(1,N(M)),\qquad Z_M=\ell(M)/M^{1/6}.
```
As $X\to\infty$, $Z_M$ converges in distribution to a continuous random variable $Z$. Its mean is approximately **2.9958870605**, its standard deviation approximately **0.8967105638**, and its support is $[0,5.5347503431\ldots]$. The table gives quantiles of the limiting distribution, obtained by integration in Section 4.

| Quantile | 10% | 25% | 50% | 75% | 90% |
|---|---:|---:|---:|---:|---:|
| $Z$ | 1.761067 | 2.403499 | 3.066032 | 3.634985 | 4.097273 |

For example, let $z_{10},z_{90}$ be the exact 10th and 90th percentiles. Among the first $X$ targets, the proportion satisfying
```math
\exp(z_{10}M^{1/6})\le N(M)\le\exp(z_{90}M^{1/6})
```
tends to 80%. The leading coefficient in the logarithm of the maximum count is precisely the right endpoint of this distribution. The coefficients for typical targets do not concentrate near that endpoint.

**Zero counts.** When [no exact optimizer exists](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md), $N(M)=0$. Under the convention $\log 0=-\infty$, from $X=58{,}324$ onward the direct average of $\log N(M)/M^{1/6}$ is $-\infty$. Our definition takes $\ell(M)=0$ when $N(M)=0$. Alternatively one can sample only targets with $N(M)>0$. Since only $O(\sqrt X)$ targets satisfy $N(M)=0$, both conventions yield the same limiting distribution and finite limiting mean.

**Uniform sampling over solutions** concentrates the corresponding targets near the upper limit, and the probability that $g(M)$ is integral tends to 1. The mean count at the sampled target is about one eighth of the global maximum count. See [Weighting targets by their solution counts](../03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/pooled-counts-and-limit-laws.md).

**Outline of the proof.** Section 1 estimates the count on each lattice. Section 2 derives the count distribution from the joint law of the lattice index and the error in the minimum sum. Section 3 gives the mean and the two tail probabilities. The argument is independent of the old candidate table.

## 1. Estimating the count on a prescribed lattice

Put
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\quad C=3(A/2)^{2/3},\quad
S=\{1,2,3,5,6,7\}.
```
First consider a minimum sum $T=g(M)=p/\sqrt d$ with $d\in S$. By the [classification of real optimizers](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), when $T=k$ is integral we must also use $d=4,\ p=2k$ to include half-integral solutions with nonintegral coordinates. Let $N_d$ count exact optimizers on the $1/\sqrt d$ lattice, counting only solutions with an odd numerator for $d=4$. Write
```math
p=dn+j,\quad 0\le j \lt d,\qquad H_d(p)=d\binom n2+nj,
\qquad H=H_d(p)-M.
```
Put $u_+=\max(u,0)$. Each lattice above satisfies the following **pointwise estimate**.
```math
\boxed{\quad
\log\max(1,N_d)
=C\big(p^2-dp-2dM\big)_+^{1/3}+o(M^{1/6}).
\quad} \tag{1}
```
Since $p^2-dp-2dM=2dH-j(d-j)$, we can equally use $(2dH)_+$ in the leading term.

**Upper bound.** Write the lattice numerators as positive integers $b_i$ with sum $p$. Exact expansion gives
```math
p^2-dp-2d\Phi
=\sum_i b_i(b_i-d)+2\sum_{i \lt k}(b_i b_k\bmod d). \tag{2}
```
For each $b<d$ with $b^2\bmod d>0$, the individual terms and the terms from equal pairs for $m$ occurrences sum to
$m b(b-d)+m(m-1)(b^2\bmod d)$, which is bounded below by a constant depending only on $d$. This applies to every squarefree $d$. For $d=4$ the only exception is numerator 2, and pairing each 2 with any odd numerator offsets its individual contribution of $-4$. Thus
```math
\sum_{b_i>d}(b_i-d)^2\le (p^2-dp-2dM)_++O(1).
```
The multiplicities of small numerators admit at most polynomially many choices. By the [leading logarithmic term for partitions into squares](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), the number $P(Y)$ of unordered lists of positive integers with sum of squares at most $Y$ satisfies $\log P(Y)\sim CY^{1/3}$. Apply this to the shifted large numerators to obtain the upper bound in (1). Here $T=\sqrt{2M}+O(1)$, so $p\asymp\sqrt M$ and $p^2-dp-2dM=O(p)$.

**Lower bound.** When the positive part is bounded the lower bound is automatic. It suffices to consider $H\to\infty$. Set $Y=2dH$. From each partition with sum of squares at most $Y-Y^{9/10}$ delete all parts at most $Y^{3/10}$. The deleted multiplicity lists have at most $(Y+1)^{Y^{3/10}}$ possibilities, whose logarithm is $o(Y^{1/3})$. Thus there remain
```math
\exp\big((C+o(1))Y^{1/3}\big)
```
distinct multisets of large numerators. Each has at most $Y^{2/5}$ entries with sum at most $Y^{7/10}$.

To each multiset add between $d-1$ and $2d-2$ copies of numerator 1 to make the remaining sum divisible by $d$, then add the requisite copies of $d$. This is always possible. The basic vector of numerator sum $p-1$ satisfies $T<g(M)$, hence $H_d(p-1)<M$, giving
```math
H\le H_d(p)-H_d(p-1)-1 \lt p/d .
```
In (2) the added copies of $d$ contribute nothing to the right-hand side, and the pairwise remainders among the other entries sum to $O(Y^{4/5})$. The right-hand side of (2) is at most $Y-Y^{9/10}+O(Y^{4/5})$ and at least $-O(1)$. Thus the current vector has $\Phi=M+h$ with $0\le h\le H+O(1)$.

Write $h=6dq+dr+s$ with $0\le r<6,\ 0\le s<d$. Merge disjoint groups of numerators as follows.

| Merge | Number of groups merged | Decrease in $\Phi$ per group |
|---|---:|---:|
| Four copies of $d$ into one $4d$ | $q$ | $6d$ |
| Two copies of $d$ into one $2d$ | $r$ | $d$ |
| One $d$ and one 1 into $d+1$ | $s$ | 1 |

The product of a numerator $d$ with any outside numerator divided by $d$ is integral. Thus the change in $\Phi$ comes only from the original pairs within the group. The sum of the copies of $d$ used by the merges is
```math
d(4q+2r+s)=2h/3+O(1)\le 2p/3+O(1)
```
This is less than the sum $p-o(p)$ supplied by the added copies, even for $d=1$ with $H$ close to $p$. We reserved at least $s$ ones. When $d=4$ the reserved ones either remain unchanged or become 5s, so an odd numerator is guaranteed.

Merging leaves $T$ unchanged and makes $\Phi$ exactly $M$. All new numerators are at most $4d$, whereas for sufficiently large $Y$ every retained large numerator exceeds $4d$. Hence the resulting vector uniquely determines the original multiset of large numerators, with no double counting. This proves (1).

## 2. From the error in the minimum sum to the count distribution

Put
```math
L(M)=\frac{1+\sqrt{1+8M}}2,\quad W_M=g(M)-L(M),\quad
a_d=\frac{\sqrt d-1}2,\quad c=\sqrt2-\frac12 .
```
By the [joint distribution of the minimum-sum error and lattice index](../01-bounds/error-distribution.md), apart from $O(\sqrt X)$ targets every minimum sum has the form $p/\sqrt d$ with $d\in S$. Under uniform sampling over targets the limiting joint law of the lattice index and the error is as follows.

Take six independent uniform random variables $U_d\in[0,1]$ and let
```math
Y_d=a_d+U_d/\sqrt d,\qquad W=\min_{d\in S}Y_d,\qquad
D=\operatorname*{argmin}_{d\in S}Y_d.
```
The minimum is almost surely unique. Write $q_e(t)=[1-\sqrt e(t-a_e)]_0^1$, where brackets denote clipping to $[0,1]$. Then
```math
J_d(x):=\Pr(D=d,\ W>x)
=\sqrt d\int_{\max(x,a_d)}^c\prod_{e\in S,\ e\ne d} q_e(t)\,dt , \tag{3}
```
Take the integral to be zero if the lower limit is at least the upper limit. Each plateau here has weight proportional to the number of targets it contains.

**Two types of solutions on integral plateaus.** For the same $T=p/\sqrt d$ we have
```math
p^2-dp-2dM=2dT(W_M-a_d)-dW_M(W_M+1).
```
By the [bound on counts on a plateau](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), the number of solutions outside the seven lattices is bounded by a polynomial of fixed degree in $T$, so its logarithmic contribution is $O(\log T)$. Among the seven lattices only $d=1,4$ can share a minimum sum. In that case $T=k$ is integral. The expressions in (1) before taking positive parts are, for integral solutions and half-integral solutions with nonintegral coordinates respectively,
```math
k^2-k-2M,\qquad 4(k^2-2k-2M).
```
When the two counts are added, the leading term of the logarithm is the larger of the two leading terms. Thus put
```math
f_d(t)=
\begin{cases}
\max(t,4t-2),&d=1,\\[0pt]
d(t-a_d),&d=2,3,5,6,7 .
\end{cases}
```
On integral plateaus the two leading logarithmic terms agree at error $2/3$. If the error stays a fixed positive distance from $2/3$, integral solutions dominate below this threshold and half-integral solutions with nonintegral coordinates dominate above it. The latter case has limiting proportion $`J_1(2/3)\approx1.036283\%`$ among all targets. On a finite plateau the transition can deviate from $2/3$, so one must compare the exact counts directly.

For targets where the two counts are close, [Proportions of the two types on integral plateaus](proportions-on-integer-plateaus.md) gives a finer count of order $X^{5/6}$.

By (1) and $T/\sqrt M\to\sqrt2$, on lattice $d$ we have
$Z_M=B[f_d(W_M)]_+^{1/3}+o(1)$, where
```math
B=3\sqrt2\,(A/2)^{2/3}\approx4.6773866007.
```
Combining (3) with the zero density of the exceptional targets gives
```math
\boxed{\displaystyle Z_M\ \xrightarrow{\ \mathrm{d}\ }\ Z=B\,f_D(W)^{1/3}.}
```
More explicitly, given $z\ge0$ put $v=(z/B)^3$. Then
```math
\boxed{\displaystyle
\Pr(Z>z)=J_1\big(\min(v,1/2+v/4)\big)
 +\sum_{d\in S\setminus\{1\}}J_d(a_d+v/d).} \tag{4}
```

Every branch is a continuous strictly increasing function of the error, so $Z$ has no atoms. The right endpoint comes from the half-integral branch for $d=1$, since
$4c-2>\max_{d\ne1} d(c-a_d)$. Substitution gives
```math
B(4c-2)^{1/3}=C(16-8\sqrt2)^{1/3},
```
which agrees with the leading coefficient for the logarithm of the maximum count. Since $Z>0$ almost surely, $N(M)$ tends to infinity in probability. More precisely, for every $\epsilon>0$,
```math
\Pr\left(\exp(M^{1/6-\epsilon})\le N(M)
            \le\exp(M^{1/6+\epsilon})\right)\longrightarrow1.
```

## 3. Mean and tail probabilities

The [upper bound on the maximum count](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) guarantees that $Z_M$ is uniformly bounded. Thus all positive moments converge. For $h>0$ we have
```math
\lim_{X\to\infty}\frac1X\sum_{M\le X} Z_M^h
=\mathbb E Z^h
=B^h\sum_{d\in S}\sqrt d\int_{a_d}^c
 f_d(t)^{h/3}\prod_{e\ne d} q_e(t)\,dt .
```
Taking $h=1$ gives the mean $\mu=2.9958870605\ldots$. To find the mean without dividing by $M^{1/6}$, use partial summation with $\sum_{M\le X}Z_M=\mu X+o(X)$ to obtain
```math
\boxed{\displaystyle
\frac1X\sum_{M\le X}\ell(M)
\sim\frac67\mu X^{1/6}
\approx 2.5679031947\,X^{1/6}.}
```

Formula (4) also gives the asymptotic probabilities at both ends of the distribution. Let $Z_0$ be the sum of the zero-offset plateau coefficients in the [plateau frequency table](plateau-and-mixed-radical-frequencies.md), taking only residue 0 for each lattice. Thus
```math
Z_0=\sum_{d\in S}\sqrt{\frac2d}\prod_{e\ne d}q_e(a_d) .
```
Note that only one of the $d$ residues for each lattice is used here. Immediately to the right of each $a_d$ the integration interval has length $v/d$, and multiplication of the density factor $\sqrt d$ by $1/d$ gives $1/\sqrt d$. Thus
```math
\Pr(Z\le z)\sim\frac{Z_0}{\sqrt2\, B^3}\,z^3
\approx0.01851008\,z^3\qquad(z\downarrow0).
```
Put $`z_*=B(4c-2)^{1/3}`$. In a sufficiently small left neighborhood of this point only the half-integral branch on integral plateaus contributes. Since $`q_2(c-u)=\sqrt2\,u`$ and the other factors are positive at $c$,
```math
\Pr(Z>z_*-u)
\sim \frac{\sqrt2}{2}\prod_{e\in S\setminus\{1,2\}}q_e(c)
\left(\frac{3z_*^2}{4B^3}\right)^2 u^2
\approx0.000247097\,u^2\qquad(u\downarrow0).
```
Both tail estimates concern the limiting distribution. They do not directly apply to intervals that shrink as $X$ grows.

## 4. Verification using only the Python standard library

Split the integral at $a_d$, $2/3$ and $c$. On each interval write $u=f_d(t)=m(t-b)$. After this substitution the density is a polynomial $P(u)$ of degree at most five. Multiply each term by $u^{h/3}$ and integrate. Below we use $T(n)=(2+1/(2n)+1/(8n^2))/\sqrt n$ to approximate the tail of $\zeta(3/2)$ starting at term $n$. Here $T(n)$ denotes only this tail approximation. Expanding $T(n)-T(n+1)=n^{-3/2}+O(n^{-11/2})$ gives a tail error of $O(n^{-9/2})$.

The following code runs independently. Its first line of output gives $B$, the right endpoint, the mean, the standard deviation and the coefficient of the unnormalized mean. The second gives the five quantiles, the third the limiting proportion for which half-integral solutions with nonintegral entries dominate, and the last gives $Z_0$ and the two tail coefficients. The program evaluates the piecewise integrals without random simulation or access to the historical archive.

~~~python
from math import sqrt, pi, fsum, prod
S = (1, 2, 3, 5, 6, 7)
a = {d:(sqrt(d)-1)/2 for d in S}
c = sqrt(2)-1/2
n = 10000
zeta = fsum(k**(-1.5) for k in range(1,n)) + (2+0.5/n+0.125/n**2)/sqrt(n)
B = 3*sqrt(2)*(sqrt(pi)*zeta/4)**(2/3)
cuts = sorted([*a.values(), 2/3, c])
rows = []
for d in S:
    for l,r in zip(cuts,cuts[1:]):
        if l < a[d]:
            continue
        m,b = (4,0.5) if d==1 and l>=2/3 else (d,a[d])
        P = [sqrt(d)/m]
        for e in S:
            if e != d and a[e] <= l:
                u,v = 1-sqrt(e)*(b-a[e]), -sqrt(e)/m
                P = [u*x+v*y for x,y in zip(P+[0],[0]+P)]
        rows.append((m*(l-b),m*(r-b),P,d,m))

def integral(z=0, h=0, test=lambda d,m:True):
    v = (z/B)**3
    terms = []
    for l,r,P,d,m in rows:
        if v >= r or not test(d,m):
            continue
        for j,t in enumerate(P):
            s = 1+j+h/3
            terms.append(t*(r**s-max(l,v)**s)/s)
    return B**h*fsum(terms)

top = B*(4*c-2)**(1/3)
def quantile(p):
    l,r = 0,top
    for _ in range(60):
        t = (l+r)/2
        if integral(t)>1-p:
            l=t
        else:
            r=t
    return (l+r)/2

mu = integral(h=1)
assert abs(integral()-1)<1e-12
print(B, top, mu, sqrt(integral(h=2)-mu**2), mu*6/7)
print([quantile(p) for p in (0.1,0.25,0.5,0.75,0.9)])
print(integral(test=lambda d,m:m==4))

def q(e,t):
    return min(1,max(0,1-sqrt(e)*(t-a[e])))
Z0 = fsum(sqrt(2/d)*prod(q(e,a[d]) for e in S if e!=d) for d in S)
right = sqrt(2)/2*prod(q(e,c) for e in S if e>2)*(3*top**2/(4*B**3))**2
print(Z0, Z0/(sqrt(2)*B**3), right)
~~~


[Three terms for the logarithm of the maximum count](../03-unrestricted-dimension/03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) · [Counts recurring on different plateaus](../03-unrestricted-dimension/02-counts-and-inverse-questions/recurring-counts.md) · [Minimum sums and candidate corrections through one trillion](corrections-through-one-trillion.md)
