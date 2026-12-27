# Minimum number of exceptions for integer minimum sum and largest coordinate 2

Suppose $k=g(M)$ is an integer and put
```math
h=\binom k2-M,\qquad L=2h-k=k(k-2)-2M.
```
We consider only $L>0$. By the [classification of largest coordinates](../../04-structure/smallest-possible-largest-coordinate.md), the least possible largest coordinate among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ is 2. After deleting zeros, define the number of exceptions of a vector as its number of entries minus the multiplicity of a mode. Denote the minimum number of exceptions among exact optimizers with largest coordinate 2 by $E_b(M)$.

Here the **largest coordinate must be 2**. Requiring **at most two distinct positive values** instead gives a different quantity $R_2$. With neither restriction the minimum is $E$. An example below separates all three.

**Pointwise result.** Along any sequence of targets in this range with $L\to\infty$, we have
```math
\boxed{\displaystyle E_b(M)\sim\sqrt{2L}.}
```
This also controls the worst case. Elementary counting and the prime number theorem alone give the same leading term for a set of $L$ of density one. To cover every sufficiently large $L$ we also use a published version of Duke's equidistribution theorem. This step yields no practical starting threshold.

## 1. Accounting for changes of mode

By the [half-integer formula for all optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), no all-integer solution exists in this range under the bound of 2 on the largest coordinate. Let $2v-s,s,u,w$ be the respective multiplicities of $1/2,3/2,1,2$. For $k\ge29$ we need only check
```math
L=v(v-2)+s(2v-s)+(2v-1)u,\quad
v\ge1,\quad 0\le s\le2v,\quad u\ge0. \tag{1}
```
All parameters are integers, with $w=(k-v-s-u)/2$. Indeed, $L\equiv v+s+u\equiv k\pmod2$ and
```math
v+s+u\le L+6,\qquad L<(2\sqrt2-2)k-2.
```
The first inequality follows from (1) and the second from a basic vector of strictly smaller sum on the lattice associated with √2. Thus the remaining sum is nonnegative and can be filled with copies of 2.

Define the auxiliary quantity $F_2(L)=\min(2v+u)$, minimizing subject only to (1). This counts every entry other than 2 as an exception. The actual minimum is
```math
\boxed{\displaystyle E_b(M)=\min\big\{F_2(L),(k-L)/2\big\}\quad(k\ge29,\ L>0).} \tag{2}
```

With 1 as the repeated value there are $w+2v=(k+3v-s-u)/2$ exceptions. Since $L\ge u-1$ and $3v-s\ge1$, the minimum is $(k-L)/2$, attained at $v=1,s=2,u=L+1$. Taking the more frequent of the two noninteger values as the repeated value gives $w+u+\min(s,2v-s)$ exceptions. Twice the difference between this count and $(k-L)/2$ is
```math
L-v-s+u+2\min(s,2v-s)\ge v(v+2u-5).
```
We need check only $v+2u<5$. Direct substitution shows that the only triples $(v,u,s)$ with negative difference and $L>0$ are $(2,1,4),(3,0,6),(4,0,8)$, corresponding to $L=3,3,8$. For $k\ge29$ the resulting counts of exceptions still exceed $F_2(3)=4$ or $F_2(8)=6$, respectively. This proves (2).

For instance, target [967](../../../reader.html#score/967) has $k=45,\ h=23,\ L=1$. Taking $v=s=u=1$ in (1) gives $w=21$, with one copy each of $1/2,1,3/2$ as the remaining entries. If $2v+u\le2$, the only possibility is $v=1,u=0$, which gives $L=-1$ or 0 on substitution. Thus $F_2(1)=3$, and (2) gives $E_b=3$. Relaxing the restriction on the largest coordinate allows us to replace these three entries by $1/2,5/2$, as in the [criterion for two exceptions](minimum-two-exceptions.md). By the [classification for at most two distinct positive values](../../04-structure/minimum-number-of-distinct-values.md), every exact optimizer for this target has at least three distinct positive values. Hence $E=2,\ R_2=\infty$.

## 2. An integer equation for the minimum number of exceptions

Write
```math
n=2L+1,\quad m=2v-1,\quad l=m+2u,\quad a=s-v.
```
Then (1) becomes exactly
```math
ml-2a^2=n,\qquad 1\le m\le l,\qquad 2|a|\le m+1. \tag{3}
```
Since $n$ is odd, $m,l$ are automatically odd. Conversely, take $v=(m+1)/2,\ u=(l-m)/2,\ s=v+a$. The quantity to minimize is $1+(m+l)/2$. The arithmetic–geometric mean inequality gives
```math
F_2(L)\ge1+\lceil\sqrt n\rceil .
```
If $n$ is an odd square, the choice $m=l=\sqrt n,\ a=0$ attains the bound.

For another form convenient for computation put $j=(m+l)/2$. Then
```math
F_2(L)=1+\min\{j\ge1:j^2-n=u^2+2a^2,\ u\ge0,\ j-u\ge1,\ 2|a|\le j-u+1\}. \tag{4}
```

For example, at $L=14$ the lower bound is 7 but $F_2(14)=16$. In (1), $v$ ranges only from 1 to 4. The cases $v=2,3$ are impossible modulo 3 and modulo 5, respectively. For $v=4$, adding a nonnegative multiple of 7 to the base value 8 cannot give 14, and the other base values are at least 15. The choice $v=1,s=1,u=14$ works. This example occurs at $M=1733$. Indeed, for sums strictly below 60 the six basic families give an objective of at most 1729, still below the target after adding 3. Taking one $1/2$, one $3/2$, fourteen ones and twenty-two twos gives sum 60 and objective 1733, with the minimum of 16 exceptions.

## 3. Approaching the lower bound for every large $L$

We need the following integer representation. For every fixed $\epsilon>0$, each sufficiently large positive odd integer $n$ admits a representation
```math
ml-2a^2=n,\qquad
|m/\sqrt n-1|,\ |l/\sqrt n-1|,\ |a|/\sqrt n<\epsilon. \tag{5}
```
Interchange $m,l$ if needed to put them in increasing order. Taking $\epsilon<1/3$ then ensures the last condition of (3) automatically. Thus
```math
\frac{F_2(L)-1}{\sqrt{2L+1}}\longrightarrow1.
```
Also $(k-L)/2>(3-2\sqrt2)k/2$, so for all sufficiently large $k$ the minimum in (2) is attained by $F_2(L)$, even when $L$ stays bounded.

### The external theorem and parity check for (5)

We invoke [Einsiedler, Lindenstrauss, Michel and Venkatesh, §§4.1–4.2 and Theorem 4.6](https://math.huji.ac.il/~elon/Publications/ELMV3.pdf#page=16). See also [Aka's Bourbaki lecture, pp. 42–43](https://www.bourbaki.fr/TEXTES/Exp1185-Aka.pdf#page=42). Take the split quaternion algebra $M_2(\mathbb Q)$ and $G=\mathrm{PGL}_2$, and write $\mathbb A$ for the adele ring of the rationals. The result we use states that if the discriminants of translated orbits of anisotropic maximal tori tend to infinity, every weak-star limit of the orbit probability measures is still a probability measure and is invariant under right translation by the image of $\mathrm{SL}_2(\mathbb A)$. There is no squarefreeness assumption on the odd part of the discriminant. We impose the required real and mod 2 conditions simultaneously in a single open set.

Put
```math
J_n=\begin{pmatrix}0&-n\\2&0\end{pmatrix},\qquad
J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
```
Let $T_n$ be the torus stabilizing $J_n$ under conjugation. Since $J_n^2=-2nI$, it is the multiplicative group of an imaginary quadratic field modulo scalars and is therefore anisotropic. Take all finite components of $g_n$ to be the identity and its real component to be $\operatorname{diag}(\sqrt{n/2},1)$. Then $g_{n,\infty}^{-1}J_ng_{n,\infty}=\sqrt{2n}J$.

Consider $T_n(\mathbb A)g_n$ in $G(\mathbb Q)\backslash G(\mathbb A)$. By the rank-one definition in the cited paper, the tensor used to compute the discriminant is $J_n^{\otimes2}/B(J_n,J_n)$, where $B$ is the Killing form. The denominator is $-16n$ and the numerator is primitive at every prime because $\gcd(n,2)=1$. Thus the product of the norms at the finite places has order $n$. At the real place the tensor is fixed after conjugation, so the discriminant does tend to infinity.

At the real place take $\Omega$ to be an arbitrarily small open neighborhood of $\operatorname{diag}(1/\sqrt2,1)$ restricted to positive determinant. At the finite places take
```math
K=\prod_p K_p,\qquad
K_p=G(\mathbb Z_p)\ \ (p\ne2),\qquad
K_2=\ker\big(G(\mathbb Z_2)\to G(\mathbb F_2)\big).
```
**Every such limiting measure assigns positive measure to the image of $\Omega\times K$ in the quotient.** To see this, choose any point of the support with representative $g$. Left multiplication by a rational diagonal matrix $\gamma$ can make $\det(\gamma g)$ positive at the real place and give it even valuation at each finite place. Simply multiply a diagonal entry by the finitely many primes with odd valuation and choose the sign. Now choose $h$ in $\Omega\times K$ whose determinant at each place is in the same square class as that of $\gamma g$. This is automatic at the real place. At each finite place use $\operatorname{diag}(\eta_p,1)$, taking $\eta_p$ to be the corresponding unit representative. At 2 every unit is 1 modulo 2. Thus $(\gamma g)^{-1}h$ belongs to the image of $\mathrm{SL}_2(\mathbb A)$, so the image of $h$ in the quotient also lies in the support. This proves positivity on the open set. If infinitely many orbits avoided it, a weak-star convergent subsequence of their measures would give a contradiction.

Hence for all sufficiently large $n$ there exist $\gamma\in G(\mathbb Q),t\in T_n(\mathbb A)$ such that $h=\gamma t g_n\in\Omega\times K$. Put $V=\gamma J_n\gamma^{-1}$. At every finite place $V=h_pJ_nh_p^{-1}$, so $V$ is an integer matrix congruent to $J_n$ modulo 2. Since its trace is zero, we may write
```math
V=\begin{pmatrix}2a&-m\\2l&-2a\end{pmatrix}.
```
The determinant condition $2n$ gives precisely the equation in (3). At the real place $`V/\sqrt n=\sqrt2\,h_\infty J h_\infty^{-1}`$, which by taking $\Omega$ sufficiently small can be made arbitrarily close to $`\left(\begin{smallmatrix}0&-1\\2&0\end{smallmatrix}\right)`$. This proves (5).

## 4. An independent density-one proof

For the statistical conclusion alone we can dispense entirely with the orbit theorem of the preceding section. Using only the prime number theorem and elementary estimates, we prove that for every fixed $\epsilon>0$,
```math
\#\{L\le X:F_2(L)>1+(1+\epsilon)\sqrt{2L+1}\}
=O_\epsilon(\sqrt X\log(2X)). \tag{6}
```

Fix a small $0<\delta<1/4$ and first consider odd integers $Y\le n\le(1+\delta)Y$. For each prime $p\in[(1-\delta)\sqrt Y,\sqrt Y]$, if
```math
n\equiv-2a^2\pmod p,\qquad 0\le a\le\delta p,
```
then $m=p,\ l=(n+2a^2)/p$ satisfies (3) and
```math
\frac{m+l}{2\sqrt n}
=1+\frac{(\sqrt n-p)^2+2a^2}{2p\sqrt n}\le1+4\delta^2.
```

Let $\mathcal B$ be the set of odd integers missed by all these primes and put $`B=\#\mathcal B`$. Modulo each such prime the set misses at least $\delta p$ distinct residue classes. Write $S(t)=\sum_{n\in\mathcal B}e^{2\pi i nt}$ and let $b_r$ count occurrences of each residue. By orthogonality and the Cauchy–Schwarz inequality,
```math
\sum_{h=1}^{p-1}|S(h/p)|^2=p\sum_r b_r^2-B^2\ge\delta B^2.
```
On the other hand, the points $h/p$ on the circle have mutual distances at least $1/Y$. Center disjoint intervals of length $1/Y$ at these points. Bound the central value of $|S|^2$ by its average over the interval plus the integral of the absolute value of its derivative. Summing gives
```math
\sum_{p,h}|S(h/p)|^2\le Y\int_0^1|S|^2+2\int_0^1|SS'|\ll YB,
```
since $\int|S|^2=B,\ \int|S'|^2\ll Y^2B$. The prime number theorem gives at least a constant multiple of $\sqrt Y/\log Y$ primes, so $B\ll_\delta\sqrt Y\log Y$. Choose $4\delta^2\le\epsilon$ and sum over intervals in geometric progression with ratio $1+\delta$ to obtain (6).

### The relative error tends to zero while the additive error typically tends to infinity

For $0\le H\le\sqrt X$ we also have
```math
\#\{1\le L\le X:F_2(L)-1-\sqrt{2L+1}\le H\}
\ll\frac{(H+1)X}{\sqrt{\log(2X)}}. \tag{7}
```
Thus for every $H(X)=o(\sqrt{\log X})$, the additive error exceeds $H(X)$ for almost all $L\le X$. The pointwise leading term cannot be sharpened to a uniform constant additive error.

By (4), $j\ll\sqrt X$ and $j^2-n$ has the form $u^2+2a^2$ with size at most $O((H+1)\sqrt X)$. We derive the required upper bound on the count. If a prime $p\equiv5,7\bmod8$ divides $u^2+2a^2>0$, then $-2$ is a nonsquare modulo $p$, forcing $p$ to divide both $u,a$. Repeating the argument shows that the exponent of this prime must be even.

Let $f(m)$ be 1 if all such primes have even exponent in $m$ and 0 otherwise. Take $\sigma=1+1/\log Y$ with $Y\ge3$. Use the real character $\chi$ modulo 8 with values $1,1,-1,-1$ on the odd classes $1,3,5,7$, respectively, and 0 on even numbers. The Euler product gives
```math
\left(\sum_{m\ge1}\frac{f(m)}{m^\sigma}\right)^2
=\frac{\zeta(\sigma)L(\sigma,\chi)}{1-2^{-\sigma}}
\prod_{p\equiv5,7\bmod8}(1-p^{-2\sigma})^{-1}\ll\log Y .
```
Here $L(\sigma,\chi)=\sum_{m\ge1}\chi(m)m^{-\sigma}$ is uniformly bounded since the character sums to zero over each period. Hence $\sum_{m\le Y}f(m)/m\ll\sqrt{\log Y}$. Expand $\log m$ over the exact prime powers $p^\nu\parallel m$, relax the summation restrictions and use $\sum_{p^\nu\le T}\nu\log p\ll T$ to obtain
```math
\sum_{m\le Y} f(m)\log m
\le\sum_{r\le Y}f(r)\sum_{p^\nu\le Y/r}\nu\log p
\ll Y\sqrt{\log Y}.
```
Count $m\le\sqrt Y$ separately and divide the remaining bound by $\tfrac12\log Y$. Thus only $O(Y/\sqrt{\log Y})$ integers up to $Y$ have the form $u^2+2a^2$, with the same bound if zero is included. Multiplying by the number of candidates for $j$ gives (7).

## 5. Uniform sampling over targets

Choose a target $M$ uniformly from $1,\ldots,X$. Let $\mathcal I$ denote the set of targets for which $g(M)=k$ is an integer and $L>0$. Put
```math
a_d=(\sqrt d-1)/2,\quad c=\sqrt2-1/2,\qquad
J_1(x)=\int_{\max(x,0)}^c\prod_{d\in\{2,3,5,6,7\}}
  [1-\sqrt d(t-a_d)]_0^1\,dt,
```
taking the integral to be zero if the lower limit is at least the upper limit. Brackets denote truncation to $[0,1]$. By the [distribution of the minimum-sum error](../../../01-bounds/error-distribution.md), $J_1(x)$ is the limiting proportion of targets with integer minimum sum and error $W=k-(1+\sqrt{1+8M})/2$ exceeding $x$. Since
```math
L=(2W-1)k-W(W+1),\qquad k=\sqrt{2M}+O(1),
```
equation (2) and the leading term give, for $z\ge0$,
```math
\boxed{\displaystyle
\lim_{X\to\infty}\Pr\!\left(M\in\mathcal I,
\           E_b(M)/M^{1/4}>z\right)
=J_1\left(\frac12+\frac{z^2}{4\sqrt2}\right).} \tag{8}
```
More precisely, the normalized quantity tends to zero when $L$ stays bounded, and when $L\to\infty$ its square is $4\sqrt2(W-1/2)+o(1)$. The distribution has no atoms. Equation (6) alone also suffices to deduce (8), since each $L\ll\sqrt X$ corresponds to at most $O(\sqrt X)$ values of $k$, giving a total of $O_\epsilon(X^{3/4}\log X)$ exceptional targets.

This set accounts for approximately **5.94415571%** of all targets. Under uniform sampling within this set, the limiting median of $E_b(M)/M^{1/4}$ is about **0.673232911** and the limiting mean is about **0.674151531**. Integrating the right-hand side of (8) over $z\ge0$ and dividing by $J_1(1/2)$ gives the mean. The pointwise upper bound makes the normalized quantity bounded, so the means also converge.

The right endpoint $`z_*=\sqrt{8-4\sqrt2}\approx1.530733729`$ also gives the worst-case coefficient,
```math
\max_{\substack{M\le X\\M\in\mathcal I}}E_b(M)
\sim z_*X^{1/4}.
```
The upper bound follows from $W<c$ and the pointwise leading term. For the lower bound, fix any $0<\eta<1$ and $`0<z<z_*`$. Apply (8) at $`X`$ and $`(1-\eta)X`$ and subtract. This gives a target in the final interval with normalized value exceeding $`z`$. Now let $`\eta\downarrow0,\ z\uparrow z_*`$.

## Reproducing the calculation

The code below uses only the Python standard library. The first part enumerates (1). The second splits the integral in (8) at its breakpoints and expands the polynomial in $t-1/2$. The output gives $F_2(14)$, $F_2(62087)$, the proportion of targets in the set, the right endpoint of the distribution, the median and the mean.

~~~python
from math import isqrt, sqrt, fsum

def fewest(L):
    best = L+2
    for v in range(1, 2+isqrt(L+1)):
        for s in range(v+1):   # The other half follows by symmetry between s and 2v-s.
            u,r = divmod(L-v*(v-2)-s*(2*v-s), 2*v-1)
            if u >= 0 and not r:
                best = min(best, 2*v+u)
    return best

print(fewest(14), fewest(62087))   # 16, 381
S=(2,3,5,6,7)
a={d:(sqrt(d)-1)/2 for d in S}
c=sqrt(2)-.5
cuts=sorted([.5,*[x for x in a.values() if x>.5],c])
R=[]
for l,r in zip(cuts,cuts[1:]):
    p=[1]
    for e in S:
        if a[e]<=l:
            k=1-sqrt(e)*(.5-a[e])
            p=[k*x-sqrt(e)*y for x,y in zip(p+[0],[0]+p)]
    R.append((l-.5,r-.5,p))
def T(z=0,h=0):
    u=z*z/(4*sqrt(2))
    return fsum(x*(r**s-max(l,u)**s)/s for l,r,p in R if u<r
              for j,x in enumerate(p) for s in [j+1+h/2])*(4*sqrt(2))**(h/2)
P=T()
top=sqrt(8-4*sqrt(2))
x=0;y=top
for i in range(64):
    m=(x+y)/2
    if T(m)>P/2:x=m
    else:y=m
print(P,top,m,T(h=1)/P)
~~~
