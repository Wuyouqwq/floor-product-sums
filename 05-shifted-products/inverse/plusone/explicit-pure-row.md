# An explicit exclusion for a nearly pure noninteger row

Use the row construction in [All 32 switching patterns, Section 1](inverse-switches.md). Costs below are normalized, so $Q=\sqrt{(d-c)/(1-c)}$ and $f(v)=\lfloor(1-c)v+c\rfloor$. Put $C(k)=k(k-1)/2$.

**Proposition.** Suppose $k\ge10^8$, $M=C(k)+2$, $`0<ck\le4`$ and $`d\in\{2,3,5,6,7\}`$. For $p=p_d$ assume
```math
H_d(p)-M\ge10^{-4}k,\qquad M-H_d(p-1)\ge10^{-4}k .
```
Every vector of sum $S\le k+1$ and score $B\ge M$ containing at least $(1-10^{-5})k/\sqrt d$ copies of $Q$ satisfies
```math
S\ge\frac{Q}{d}\left(p-\frac{cW_d}{d-c}\right).
```
Equality requires one of the retained choices of this row. In particular, a strict improvement over the six curves is impossible under the stated concentration hypothesis. No optimality assumption on the given vector is needed.

**Proof.** Recall $j=p\bmod d$,
```math
H_d(p)=\frac{p(p-d)+j(d-j)}{2d},\qquad
B_n=\frac{p(p-d)-n(n-d)}{2d}.
```
Let $N$ be the largest $n\le p$ congruent to $p$ modulo $d$ with $B_n\ge M$. Since $`B_{N+d}<M`$,
```math
(N+d/2)^2\gt 2d(H_d(p)-M)+(d/2-j)^2\ge40000 .
```
In particular $`N>196\ge4d^2`$, and the basic choice in this row gives $W_d\ge(d-1)N$.

Assume $S$ is at most the proposed lower bound. Remove all $m$ copies of $Q$ and on the remaining tail put
```math
t_i=Qy_i=b_i+e_i,\quad b_i=f(t_i),\quad
E=\sum e_i,\quad W=\sum b_i,\quad q=dm+W,\quad X=dS/Q.
```
Here $e_i\ge0$, and $W\le Q(S-mQ)\le3(10^{-5}k+1)$. The losses against the $m$ copies give $`2mE\le S^2-2B<3k`$, so $`E<4`$. Bounding the tail score by $(W+E)^2/(2d)$ gives
```math
B-H_d(q)\le W/2+WE/d+E^2/(2d)
\lt  10^{-4}k .
```
Thus $q\ge p$. On the other hand $`X\le p-cW_d/(d-c)<p`$. With $`\gamma=1-d/Q^2=c(d-1)/(d-c)<c`$,
```math
0\lt q-X=\gamma W-(1-\gamma)E\lt cW\lt 0.00013.
```
It follows that $q=p$ and $`E<0.001`$.

### Splitting with a numerical error bound

Write $a_i=(i-c)/(1-c)$ for $i\ge1$ and $a_0=0$. Replace an entry with label $b=dh+r$, $`0\le r<d`$, by $h$ main copies and, for $`r>0`$, one $a_r/Q$. Its new cost in units of $1/Q$ is $`h a_d+a_r\le a_b\le t_i`$, with strict inequality for $`b>d`$. The main-to-tail scores are preserved. Between two replacement groups the score is $`\lfloor b_i b_j/d\rfloor`$, since for $`1\le r,s<d`$,
```math
(1-c)a_r a_s/a_d+c=rs/d+c(d-r)(d-s)/(d(d-c)),
```
and the correction is less than $1/d$.

If an old tail pair loses $L\ge1$ points in this operation, the integer gap gives
```math
L\le dL-(d-1)\le d f(y_i y_j)-b_i b_j
\le b_i e_j+b_j e_i+e_i e_j.
```
Two labels at most $d$ therefore cannot lose. If $`b_i>d\ge b_j`$, then $`b_j e_i+e_i e_j\le(d+E)E<1/2`$, so $`L\le2b_i e_j`$. For two larger labels use the displayed bound directly. Writing $`R=\sum_{b_i>d} b_i`$, total losses are at most $2RE+E^2$. If $`R>0`$, these are smaller than $R/(d+1)$, covered by the new internal scores $dC(h)+hr\ge b/(d+1)$ for $`b>d`$. For $R=0$ there are no losses.

### Only two residual totals can survive

After splitting, let $L$ denote the number of residual labels $`i\in\{1,\ldots,d-1\}`$, counted with multiplicities $m_i$, and let $n=\sum i m_i$. Then $n\equiv p\pmod d$, and the new sum in units of $Q/d$ is $p-c(dL-n)/(d-c)$. The cost comparison and the new score $B'\ge M$ give
```math
dL-n\ge W_d\ge(d-1)N,\qquad
B'=B_n+F,\quad F=\sum_{\text{residual pairs}}\lfloor ij/d\rfloor .
```
In particular $n\ge N$. We have
```math
\sum_{i,j}(ij\bmod d)m_i m_j\ge L^2.
```
For prime $d$ all coefficients are at least one. For $d=6$ this holds outside the block $2,3,4$, whose contribution is at least $`2(m_2+m_4)^2+3m_3^2\ge(m_2+m_3+m_4)^2`$. Including diagonal terms thus gives $2dF\le n^2-L^2$.

Put $u=n-N$. Since $L\ge N+u/d$ and $`B'>B_{N+d}`$,
```math
p(p-d)-N(N+d)\lt 2dB'\le p(p-d)+dn-L^2,\qquad
u(2N/d-d)+u^2/d^2\lt 2dN .
```
As $`N>4d^2`$, this yields $`u<8d^2/7\le56`$. Only labels at least $2$ contribute to $F$, and their total is at most $2(n-L)\le 2(1-1/d)u$. If $u\ge2d$, comparison with $B_{N+d}$ gives the contradiction
```math
Nu\le(u-d)(2N+u)\lt 2dF\le4(1-1/d)^2u^2\lt 3u^2\lt Nu .
```
Hence $n=N$ or $N+d$. For $n=N$ all labels are $1$. For $n=N+d$ the nonunit labels have total excess $n-L\le d-1$ and pass the row's score test. Both cases were enumerated in defining $W_d$. Consequently $dL-n=W_d$, so the original cost was exactly the stated bound. No splitting could have saved cost. This excludes labels above $d$, nonmain label-$d$ entries, positive label-zero entries and residuals above their thresholds, proving the equality assertion.
