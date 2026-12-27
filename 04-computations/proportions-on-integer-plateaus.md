# Proportions of the two types of exact optimizers on integral plateaus

The minimum sum for [M = 580,653](../reader.html#score/580653) and [M = 580,652](../reader.html#score/580652) is $1{,}079$. Decreasing $M$ by 1 raises the proportion of exact optimizers with nonintegral coordinates from 49.78% to 50.20%.

| Target $M$ | Integral solutions | Half-integral solutions with nonintegral coordinates | Proportion of the latter |
|---:|---:|---:|---:|
| 580,701 | 322,866,609,566 | 134,030,366,086 | 29.33% |
| 580,675 | 456,582,207,724 | 307,383,162,521 | 40.24% |
| 580,653 | 609,209,096,897 | 603,778,392,209 | 49.78% |
| **580,652** | **617,175,271,162** | **622,242,677,660** | **50.20%** |
| 580,647 | 658,558,680,137 | 722,934,125,071 | 52.33% |

The table counts only exact optimizers with $T(x)=g(M)$ and $\Phi(x)=M$, ignoring permutations and zeros. When $g(M)$ is integral we divide these solutions into integral solutions and half-integral solutions with nonintegral coordinates, called type 1 and type 2 respectively. Both counts in the table increase as $M$ decreases. The left endpoint of this plateau is $580{,}647$. Other integral plateaus may be too short for type 2 to attain a majority.

**Two sampling schemes.** In the first row each integer $k$ has equal weight regardless of the length of the plateau $g(M)=k$. In the last two rows each target $M$ has equal weight. Section 2 proves these limits.

| Sampling range | Event | Asymptotic result |
|---|---|---:|
| Integers $1\le k\le K$ | Some $M$ has $g(M)=k$ and a type 2 majority | Limiting proportion approximately $`14.9540\%`$ |
| Integers $1\le M\le X$ | $g(M)$ is integral and type 2 has a majority | Limiting proportion approximately $`1.0363\%`$ |
| Integers $1\le M\le X$ | $g(M)$ is integral and each type accounts for at least 40% | Count approximately $`0.0237424\,X^{5/6}`$, proportion tending to zero |

Convergence is slow. For example, $12\le k\le1240$ gives 1,229 plateaus. The 111 targets with a type 2 majority lie on just 18 of them. The 307 targets for which each type accounts for at least 40% lie on 39 plateaus.

## 1. Limiting curve for the type 2 proportion on integral plateaus

Fix an integer $k\ge12$. For smaller $k$ see the [table for the first 381 targets](exact-results-through-381.md). Measure distance $\ell$ to the left from the right endpoint of the plateau $g(M)=k$, so that
```math
M=\binom k2-\ell,\qquad X_\ell=P_k(\ell),\quad
Y_\ell=H(2\ell-k),\quad \beta_\ell=\frac{Y_\ell}{X_\ell+Y_\ell}.
```
Here $P_k$ and $H$ are the integral count and the type 2 count, respectively, in the [formulas for the two types](../03-unrestricted-dimension/03-growth-and-records/adjacent-ratios-and-records.md). The function $H(L)$ corresponds to `half_part(L)` in the [counting program](../lab/math_ai/theory/counts.py) and is denoted by $J(L)$ in some proofs. Write $F(k^-)$ for the maximum of $\Phi(x)$ under $T(x)<k$. The integer range corresponding to the plateau is
```math
0\le\ell\le D(k)=\binom k2-F(k^-)-1.
```
First compare the two counting formulas on $3k/5\le\ell\le3k/4$, then check whether the crossing lies in $[0,D(k)]$. We extend the formulas beyond the plateau only to locate the crossing. Actual targets are counted only within the plateau.

Let $c_k$ be the first integer $\ell$ in the extended interval above satisfying $Y_\ell\ge X_\ell$. For sufficiently large $k$ such a $c_k$ exists, and $Y_\ell>X_\ell$ for every $\ell>c_k$ in that interval. Put
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
u=\left(\frac{3A}{8k}\right)^{1/9},\quad
\alpha=\left(\frac8{3A}\right)^{2/3},\qquad
s_k=\frac1{6u^6}=\frac{\alpha}{6}k^{2/3}.
```
For every fixed real $z$,
```math
\boxed{\displaystyle \beta_{c_k+\lfloor z s_k\rfloor}
\longrightarrow \frac{1}{1+e^{-z}}.} \tag{1}
```
Thus the increase in $\ell$ needed for $\beta_\ell$ to rise from 10% to 90% is approximately $2s_k\log9$. This change is observable at actual targets only if the plateau contains the whole interval. The limiting curve also does not guarantee an integer point with $\beta_\ell=1/2$.

**Location of the crossing.** The [three-term estimates on a plateau](../03-unrestricted-dimension/03-growth-and-records/pointwise-bounds.md) give
```math
c_k=\frac{2k}3+\tau k^{8/9}+\xi k^{7/9}
       +O(k^{2/3}\log k),\quad
\tau\approx0.534686,\quad \xi\approx0.674910 .
```
To locate the crossing with error smaller than the width of the transition region, use the [asymptotic equivalent with its constant](../03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/relative-error-bounds.md) and the [next correction term](../03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations). Put
```math
\psi_d(w)=\log\mathcal B_d(w)+c_{1,d}(A/(2w))^{1/9}.
```
The root $x_k$ of the real equation $\psi_4(8x-4k)=\psi_1(2x)$ in $[3k/5,3k/4]$ satisfies
```math
|c_k-x_k|=O(k^{4/9}).
```
Indeed, the difference function has opposite signs at the endpoints, and its derivative is
$8(A/(2(8x-4k)))^{2/3}-2(A/(4x))^{2/3}+O(k^{-7/9})\asymp k^{-2/3}$, positive throughout. The logarithmic error in each branch is $O(k^{-2/9})$. Allowing for rounding gives the stated bound.

**Changes between consecutive proportions.** Put $\Lambda_\ell=\log(Y_\ell/X_\ell)$. For $\ell=c_k+O(k^{2/3}\log k)$, [formula (1) for adjacent ratios](../03-unrestricted-dimension/03-growth-and-records/adjacent-ratios-and-records.md) gives
```math
\begin{aligned}
\log(X_{\ell+1}/X_\ell)&=2u^6(1-\tau k^{-1/9}+O(k^{-1/6})),\\[0pt]
\log(Y_{\ell+1}/Y_\ell)&=8u^6(1-5\tau k^{-1/9}+O(k^{-1/6})),\\[0pt]
\Lambda_{\ell+1}-\Lambda_\ell
&=s_k^{-1}(1-\tfrac{19}3\tau k^{-1/9}+O(k^{-1/6})).
\end{aligned} \tag{2}
```
In the first two lines substitute $W=2\ell,8\ell-4k$, respectively. In the second line $4\tau$ comes from the shift in $W$ and a further $\tau$ from $4L_4(3A/8)^{1/9}/(9A)=\tau$. The sum cutoff in the integral branch affects only an exponentially small proportion. Since $\Lambda_{c_k-1}<0\le\Lambda_{c_k}$ we have $\Lambda_{c_k}=O(1/s_k)$. Summing successive increments gives (1).

Given $0<a<b<1$, put $B=\log\frac{b(1-a)}{a(1-b)}$. If the plateau contains this transition interval, the number of integers $\ell$ satisfying $a\le\beta_\ell\le b$ is
```math
s_k B\left(1+\frac{19}3\tau k^{-1/9}+O_{a,b}(k^{-1/6})\right). \tag{3}
```
Given $0<\rho<1$, choose the integer $\ell$ minimizing $|\beta_\ell-\rho|$. The error is $O_\rho(k^{-2/3})$. Section 2 shows that infinitely many plateaus contain the corresponding transition interval, so every such $\rho$ can be approximated by proportions at actual targets.

## 2. Summing over all integral plateaus

Put $v=2/3,\ c=\sqrt2-1/2$ and use the tail probability from the [distribution of the minimum-sum error](../01-bounds/error-distribution.md),
```math
R(x)=\prod_{d=2,3,5,6,7}[1+d/2-\sqrt d(x+1/2)]_0^1,
\quad f=R(v),\quad f'=R'(v),\quad I=\int_v^c R(t)\,dt.
```
Numerically, $f=0.14954018\ldots,\ f'=-1.51969378\ldots,\ I=0.01036283\ldots$. The following three formulas also give the direction of the deviation from the leading term.

1. Among $1\le k\le K$, the number of integers $k$ for which some target $M$ has $g(M)=k$ and a type 2 majority is
   $`\displaystyle fK+\frac98\tau f'K^{8/9}+O(K^{7/9}).`$
2. Among $1\le M\le X$, the number of targets for which $g(M)$ is integral and type 2 has a majority is
   $`\displaystyle IX-\frac9{17}\tau f(2X)^{17/18}+O(X^{8/9}).`$
3. Among $1\le M\le X$, the number of targets for which $g(M)$ is integral and $a\le\beta_\ell\le b$ is
   $`\displaystyle \boxed{\displaystyle B\left(Q_0X^{5/6}+Q_1X^{7/9}+O_{a,b}(X^{3/4})\right),} \tag{4}`$
   where
   $`\displaystyle Q_0=\frac{\alpha 2^{5/6}}{10}f\approx0.02927802,\qquad Q_1=\frac{3\alpha 2^{7/9}}{28}\tau(f'+19f/3)\approx-0.06179848.`$

The second coefficient is negative and the exponent is only $1/18$ below that of the leading term. In computationally accessible ranges the sum of the two terms can even be negative, so use the exact recurrence for finite counts. To require at least 40% of each type, take $B=2\log(3/2)$ in item 3.

**Proof.** Put $V_k=D(k)/k$ and take the threshold $b_k=v+\tau k^{-1/9}$. By Section 1, the crossing, the endpoints of any fixed interval of proportions and the endpoints of the log-convex region used in Section 3 all equal $b_k+O(k^{-2/9})$ after division by $k$. On a given plateau the numbers of targets satisfying $\beta_\ell>1/2$ and $\beta_\ell\ge1/2$ differ by at most 1. When counting plateaus, ties between the two counts at an endpoint also fall in the boundary bands below.

Divide $N\le k<2N$ into equal subintervals of length at most $\sqrt N$. By (1) of the [error bound for plateau frequencies](../01-bounds/frequencies-and-counting-errors.md), on each subinterval and for any fixed threshold $x$, replacing $\mathbf1_{V_k>x}$ by $R(x)$ introduces an error of $O_\epsilon(N^\epsilon)$ in the sum. On each subinterval $b_k$ varies by $O(N^{-1/2-1/9})$. Include both this variation and the unknown $O(N^{-2/9})$ in the boundary band. Since $R$ has bounded slope, the boundary bands over all subintervals contain at most
```math
O(N^{1-2/9}+\sqrt N\, N^\epsilon)=O(N^{7/9})
```
integers $k$. For weights $k^p$ with fixed $p\ge0$, partial summation increases the error by at most a factor $O_p(N^p)$. Integrating the same tail estimate allows us to replace the positive part $`(V_k-b_k)_+`$ by $`\int_{b_k}^cR`$. These bounds hold for any upper cutoff.

Thus item 1 requires summing $R(b_k)=f+\tau f' k^{-1/9}+O(k^{-2/9})$ and item 2 requires summing $k\int_{b_k}^cR=kI-\tau f k^{8/9}+O(k^{7/9})$. For item 3 multiply (3) by $R(b_k)$ and sum. When the plateau endpoint truncates the transition interval, bounding by its full length gives an error $O(N^{7/9+2/3})$, smaller than the accumulated error $O(N^{3/2})$ from (3) itself. In the last two items take the upper limit for $k$ to be $\sqrt{2X}$. Rounding and the last incomplete plateau together affect $O(\sqrt X)$ terms. Summing over the intervals $[N,2N)$ gives the three formulas.

## 3. Strictly log-convex triples

Consider three consecutive positive integer targets on the same plateau, with respective exact optimizer counts $a,b,c$, all positive. Among $1\le M\le X$ the number of such triples satisfying the strict inequality $b^2<ac$ is
```math
\boxed{\displaystyle \left(\frac{Q_0}{3}+o(1)\right) X^{5/6}\log X .} \tag{5}
```
Compared with the number of targets for which each type accounts for at least 40%, the leading term has an additional logarithmic factor.

By (8) of the [curvature theorem for the sum of the two counts](../03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md), if the endpoints of the integral plateau do not truncate the strictly log-convex interval, it contains
```math
u^{-6}(\log(1/u)+O(1))=\alpha k^{2/3}(\tfrac19\log k+O(1))
```
triples. For triples with $\ell<3k/5$ or $\ell>3k/4$, as $\ell\to\infty$ the ratio of the smaller branch to the dominant one decays exponentially, while the margin of strict log-concavity of the dominant branch decays only as a power. Thus each plateau has at most a bounded number of exceptions in these ranges. By the same curvature theorem, counts on the other standard lattices are also eventually strictly log-concave, and the relative effect of at most two extra solutions off the lattice decays exponentially. Positive-offset plateaus contain at most two targets. Thus all other sources together contribute only $O(\sqrt X)$ triples.

Summing as in Section 2, the leading term is $\alpha f/9$ times the leading term of $\sum_{k\le\sqrt{2X}}k^{2/3}\log k$, which simplifies to (5).

## 4. Verification examples

Both snippets below run independently in the project root and require only the standard library of Python 3.11 or later. Neither uses the historical archive. The first reproduces the opening table of five targets.

~~~python
import sys
sys.path.insert(0, "lab")
from math_ai.theory import prices as P, counts as C
for M in (580701, 580675, 580653, 580652, 580647):
    lo, hi, cost, _ = P.query(M)
    assert P.grid(cost) == (1, 1079)
    h = hi-M
    x, y = C.triangular(1079, h), C.half_part(2*h-1079)
    print(M, x, y, round(100*y/(x+y), 2))
~~~

The second checks the 1,229 plateaus for $12\le k\le1240$. A single call to `half_series(1024)` computes $H(-1),H(0),\ldots,H(1024)$, so use index $L+1$ to look up $H(L)$. Subtract from the total triangular partition count those partitions whose corresponding coordinates sum to more than $k$ to obtain the integral count. See the [recurrence at the end of the article on changes in count by step length](../03-unrestricted-dimension/proofs/02-counts-on-a-plateau/injections-and-step-sizes.md). The four final numbers are the numbers of plateaus and targets with a type 2 majority, followed by the numbers of plateaus and targets for which each type accounts for at least 40%.

~~~python
import sys
from itertools import accumulate
sys.path.insert(0, "lab")
from math_ai.theory import prices as P, counts as C
K = 1240
def parts(start, weight):
    a = [1]+[0]*K
    for j in range(start, K+1):
        w = weight(j)
        if w>K: break
        for i in range(w, K+1):
            a[i] += a[i-w]
    return a
T = parts(2, lambda j:j*(j-1)//2)
S = list(accumulate(parts(3, lambda j:j*(j-2))))
H = C.half_series(1024)
dom, near = set(), set()
x1 = x2 = 0
for k in range(12,K+1):
    lo,hi,price,_ = P.query(k*(k-1)//2)
    assert P.grid(price)==(1,k) and 2*(hi-lo)-k<=1024
    for h in range(k//2,hi-lo+1):
        L = 2*h-k
        x,y = T[h]-(S[L-1] if L>0 else 0), H[L+1]
        if x<y:
            dom.add(k)
            x1 += 1
        if 2*x<=3*y and 2*y<=3*x:
            near.add(k)
            x2 += 1
print(len(dom), x1, len(near), x2)
assert (len(dom), x1, len(near), x2) == (18, 111, 39, 307)
~~~

[Log-concavity and local convexity of counts on a plateau](../03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md) · [Limiting distribution of exact optimizer counts](limiting-distribution-of-counts.md) · [Conjectures and progress](../conjectures-and-results.md)
