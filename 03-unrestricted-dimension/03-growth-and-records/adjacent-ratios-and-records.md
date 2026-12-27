# Ratios of exact optimizer counts at adjacent targets and the location of records

[M = 60](../../reader.html#score/60) and [M = 59](../../reader.html#score/59) both have minimum sum 12 and nine exact optimizers. Separating the integral vectors from the rest gives $4+5$ for the former and $3+6$ for the latter. The totals agree, but the two counts move in opposite directions.

Starting with adjacent targets on the same plateau, we address three questions in turn.

| Question | Result needed |
|---|---|
| When the target decreases by 1, does the count rise, fall, or stay constant? | The [exact criterion for changes](../02-counts-and-inverse-questions/largest-one-step-drop.md) covers all plateaus. |
| By what factor does each count change? | Section 1 derives successive ratios on a fixed lattice. Section 2 uses them to prove that on a plateau with sufficiently large integral minimum sum, the counts change order at most once. |
| Where is the maximum count attained for $M\le X$? | The [global maximum theorem](three-term-asymptotic-for-the-log-maximum.md) first determines the form of the minimum sum. We narrow the possibilities to left endpoints, and the [record spacing theorem](frequency-of-records.md) then compares plateaus. |

## Exact results for integral minimum sums and the location of records

Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$ and $F(T^-)$ the maximum, under $T(x)<T$, of $\Phi(x)$. The count $N(M)$ includes only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Suppose the minimum sum on a plateau is an integer $k$. Write $\ell$ for the distance from the target to the right endpoint and put
```math
N_k(\ell)=N\left(\binom k2-\ell\right),\qquad
0\le\ell\le\binom k2-F(k^-)-1.
```

**The following holds for all such integers $k$.** Whenever $n-1,n$ are both in this range, $N_k(n)\ge N_k(n-1)$. The [combinatorial proof](../proofs/02-counts-on-a-plateau/monotonicity-on-integer-plateaus.md) gives the following necessary and sufficient condition for equality
```math
\boxed{\left(n\in\{1,2,4,5,7,8,11,14,17\},\quad n<\lfloor k/2\rfloor\right)
\quad\text{or}\quad(k,n)=(12,7).}
```
The opening example is the last exception. From the successive ratios we recover the nine possible equality cases for sufficiently large $k$ and compare the growth rates of the two classes.

Combining this with the [global maximum theorem](three-term-asymptotic-for-the-log-maximum.md) shows that for sufficiently large $X$, **every** target attaining $\max_{M\le X}N(M)$ is of the form
```math
\boxed{M=F(k^-)+1,\qquad g(M)=k\in\mathbb Z.}
```
Thus each new record occurs at the left endpoint of a plateau with integral minimum sum. The [record spacing theorem](frequency-of-records.md) further shows that for sufficiently large $X$ only one target attains the maximal count, and determines the spacing of records. Among smaller targets, 2,711 and 2,712 set consecutive records, with the latter in the interior of a plateau. No numerical threshold for “sufficiently large” is known.

**Why estimate the ratio separately?** The [pointwise three-term expansion](pointwise-bounds.md) gives $\log N$ with error $O(\log\ell)$. Yet the logarithms of successive counts may differ by only order $\ell^{-2/3}$, so subtraction alone cannot determine the sign. We fix the residue multiplicities, express a decrease of 1 in the target as a change from $E$ to $E+1$ in the value of an integer random variable, and compare the probabilities directly.

## 1. Successive ratios on the seven lattices

Let $1\le d\le7$ and $0\le j<d$. Count multisets $(a_i)$ of positive integers, none equal to $d$, satisfying
```math
\sum_i a_i\equiv j\pmod d,\qquad
W=\sum_i a_i(a_i-d)+2\sum_{i \lt i'}(a_i a_{i'}\bmod d).
```
For $d=4$ take only $j=0,2$ and require an odd numerator. Write $B_{d,j}(W)$ for the number of admissible multisets. As the parameter tends to infinity along $W\equiv j(j-d)\pmod{2d}$, put
```math
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad t=(A/(2W))^{1/9}.
```
With $`P_*=L_d/3`$ from (3) of the [pointwise estimate](pointwise-bounds.md), we have
```math
\boxed{\displaystyle
\frac{B_{d,j}(W+2d)}{B_{d,j}(W)}
=1+2d\,t^6
\left(1-\frac{4P_*}{3A}t+O_d(t^{3/2})\right).} \tag{1}
```
We use the omitted numerator $d$ to complete the sum. For original numerator sum $p$ we have $W=p(p-d)-2dM$. Lowering the target by 1 on a fixed plateau therefore increases $W$ by exactly $2d$. For $d=1$, $B_{1,0}(2\ell)$ counts triangular-number partitions without a sum constraint. The case $d=4$ counts half-integral solutions with a nonintegral entry and, together with $d=1$, applies to integral minimum sums. Each of the other five values of $d$ corresponds to a class of nonintegral minimum sums.

### 1. Fixing the residue multiplicities

Write $a=r+dq$ with $0\le r<d$. For $r=0$ we require $q\ge2$, and otherwise $q\ge0$. Denote the multiplicity of each pair $(r,q)$ by $n_{r,q}$ and define $m_r=\sum_q n_{r,q}$ only for $r\ne0$. Put
```math
H_{rs}=rs\bmod d,\quad P(m)=m^{\mathsf T}Hm,\quad
b_r=r(d-r)+H_{rr},\qquad
e_{r,q}=d\binom q2+rq .
```
Once we fix $m$ satisfying the residue conditions, it suffices to impose
```math
V=\sum_{r,q}e_{r,q}n_{r,q}=E,\qquad
E=\frac{W-P(m)+b\cdot m}{2d}. \tag{2}
```
The congruence makes the right side an integer. Increasing $W$ by $2d$ increases $E$ by exactly 1.

For squarefree $d$ we have $P(m)\ge\sum m_r^2$. For $d=4$ put $h=m_1+m_3\ge2$. Then
```math
P(m)-b\cdot m=h(h-4)+4m_1m_3+4(h-1)m_2\ge-4+4m_2.
```
Thus $m$ admits only polynomially many choices and $E=O_d(W+1)$. The sum of all numerators is also $O_d(W+1)$, since for $q\ge2$ a single numerator is $O_d(e_{r,q})$. For sufficiently large $p\equiv j\pmod d$ we can complete every multiset to $p$ with copies of $d$. Taking $M=(p(p-d)-W)/(2d)$, we obtain from (4) of the pointwise estimate
```math
\log B_{d,j}(W)=\frac{3A}{2}t^{-3}-L_dt^{-2}+O_d(t^{-1}). \tag{3}
```

### 2. Restricting to near-optimal multiplicities

Let $c_d=\pi^2/(4d^2)$ and let $`y^*`$ be the unique minimizer of $P(y)+c_d\sum_{r\ne0}1/y_r$. For $d=1$ there are no marking parameters and all vectors are empty. The following generating function and geometric laws apply to the numerators in (2). Write
```math
Z=\prod_{r,q}(1-\exp(-\sigma e_{r,q}-\eta_r))^{-1},\qquad
\sigma=2d\lambda t^6,\quad\eta_r=t^2\theta_r,\quad \eta_0=\theta_0=0.
```
Take $1/2\le\lambda\le2$. For nonzero residues let $\theta_r$ be bounded above by a fixed constant and below by a fixed positive power $t^C$. As in (7) of the pointwise estimate,
```math
\log Z=\frac{1}{d\sqrt\lambda\,t^3}\sum_{r=0}^{d-1}I(\eta_r)+O_d(\log(1/t)),
\qquad
I(v)=\int_0^\infty-\log(1-e^{-x^2-v})\,dx=A-\pi\sqrt v+O(v).
```
Indeed, $\sqrt{2de_{r,q}}=dq+O_d(1)$. Fixed shifts thus bound the integral sum on both sides, and the first term introduces at most a logarithmic error.

Put $y=t^4m$ and take $\lambda=1$ and $\theta_r=\min(B,c_d/y_r^2)$, using the large fixed constant $B$ for a zero component. Since $m$ has a polynomial bound, these marking parameters meet the conditions. Bounding the number of multisets by $Z\exp(\sigma E+\eta\cdot m)$ for fixed $m$ gives the following upper bound on its logarithm
```math
\frac{3A}{2}t^{-3}
-\left[P(y)-t^4 b\cdot y+
\sum_{r\ne0}\left(\frac\pi d\sqrt{\theta_r}-\theta_r y_r\right)\right]t^{-2}
+O_d(t^{-1}).
```
If truncation occurs, the corresponding summand is at least $\sqrt{c_d B}$, the other terms are nonnegative, and $P(y)-t^4b\cdot y\ge-O_d(t^8)$. Without truncation, all $y_r$ are bounded away from zero and $P(y)$ dominates a constant times $\sum y_r$, so a bounded region suffices. The bracket is then $P(y)+c_d\sum1/y_r+O_d(t^4)$. Near the minimizer it exceeds $L_d$ by at least a constant times $`\|y-y^*\|^2-O_d(t^4)`$, by positive definiteness of the Hessian in logarithmic coordinates.

Comparing with (3) and taking a sufficiently large fixed $D$, we may restrict both levels $W,W+2d$ to
```math
\|t^4m-y^*\|\le D\sqrt t . \tag{4}
```
The discarded proportion at each level is $O_d(e^{-c/t})$, where $c>0$. At the second level we need only multiply the same upper bound by $\exp(\sigma)$. The estimates below are uniform in (4).

### 3. Matching the means of the energy and multiplicities

Take independent $n_{r,q}$ with geometric laws starting at zero and having ratios $\exp(-\sigma e_{r,q}-\eta_r)$. Write $U_r=\sum_q n_{r,q}$, where $r\ne0$. Given $\lambda\in[1/2,2]$, first choose $\theta_r>0$ to make $\mathbb E U_r=m_r$. The mean decreases strictly from infinity to zero, giving a unique continuous solution. Integral comparison gives
```math
\begin{aligned}
\mathbb E U_r&=\frac{\pi}{2d\sqrt{\lambda\theta_r}}t^{-4}+O_d(t^{-3}),\\[0pt]
\mathbb E V&=\frac1{4d^2\lambda^{3/2}t^9}\sum_{r=0}^{d-1} I(\eta_r)+O_d(t^{-6}).
\end{aligned} \tag{5}
```
The first line follows from $-I'(v)=\pi/(2\sqrt v)+O(1)$, initially for $\theta_r$ in a fixed compact subinterval of the positive half-line. Enlarging the interval brackets the required parameter and gives $\theta_r=c_d/(\lambda y_r^2)+O_d(t)$. The second line uses $`\int_0^\infty x^2/(e^{x^2+v}-1)\,dx=I(v)/2`$. The integrand is bounded and unimodal, so shifting by finitely many cells gives a uniformly bounded error in the sum.

Equation (2) gives $E=A t^{-9}/(4d)-P(y)t^{-8}/(2d)+O_d(t^{-4})$. Thus (5) lies on opposite sides of $E$ at the two endpoints. We can choose $\lambda$ so that $\mathbb E V=E$, with $\lambda=1+O_d(t)$. Comparing terms of order $t^{-8}$ gives
```math
\frac{3A}{4}\frac{\lambda-1}{t}
=P(y)-\frac\pi{2d}\sum_{r\ne0}\sqrt{\theta_r}+O_d(t)
=P(y)-c_d\sum_{r\ne0}1/y_r+O_d(t).
```
By (4) and $`c_d\sum1/y_r^*=2P_*`$ we obtain
```math
\sigma=2d\,t^6\left(1-\frac{4P_*}{3A}t+O_d(t^{3/2})\right). \tag{6}
```

### 4. Comparing adjacent lattice points by local probabilities

Under the distribution with means matched as above,
```math
\frac{\Pr(V=E+1,U=m)}{\Pr(V=E,U=m)}=1+O_d(t^{15/2}). \tag{7}
```
We prove this directly, checking in particular for other periodic peaks. Write $\varphi(s,z)$ for the characteristic function of $(V-E,U-m)$, take all frequencies in $[-\pi,\pi]$, and let $[u]$ denote the distance from $u$ to $2\pi\mathbb Z$. The modulus of the characteristic function of a single geometric law with ratio $\alpha$ at frequency $u$ is
```math
\left(1+2\alpha(1-\cos u)/(1-\alpha)^2\right)^{-1/2}.
```

**Controlling the energy frequency.** Take $J=\lfloor t^{-3}\rfloor$. For $J\le q\le2J$ use residue 1, except when $d=1$, when we take residue 0 and $z_0=0$. Write $e_{r,q}=f(q)$ for the corresponding energies. The ratios lie in a fixed compact subinterval of $(0,1)$, so the product of these factors has modulus at most $\exp(-cS)$, where
```math
S=\sum_{J\le q\le2J}[s f(q)+z_r]^2
\gg_d \min(J,J^5s^2). \tag{8}
```
To prove the lower bound, assume $\delta=(S/J)^{1/2}$ is small, since otherwise we are done. For any $1\le h\le J/4$, take second differences at $q,q+h,q+2h$, use the triangle inequality for distance modulo the period, and average over $q$ to get $[dh^2s]\le C\delta$. Write $ds=2\pi a+\epsilon$ with $|\epsilon|\le C\delta$. At the first occurrence of $h^2|\epsilon|>C\delta$ we would have $h^2|\epsilon|\le4C\delta<\pi$, a contradiction. Thus $|\epsilon|\ll\delta/J^2$. For $d>1$ some adjacent difference satisfies $[(dq+1)s]\ll\delta$, hence $|s|=[s]\ll\delta+J|\epsilon|\ll\delta$ and therefore $a=0$. When $d=1$ we have $a=0$ directly. Thus $|s|\ll_d\delta/J^2$, proving (8).

**Controlling the multiplicity frequencies.** For $|s|\ge t^6$, (8) already gives $|\varphi|\le e^{-c t^{-3}}$. Otherwise, for each nonzero residue also take $t^{-2}\le q\le2t^{-2}$, where $1-\alpha\asymp_d t^2$. Each negative log modulus is at least a constant times $\min(1,[z_r+se_{r,q}]^2/t^4)$. By $|z_r|\le[z_r+se_{r,q}]+O_d(|s|t^{-4})$ we can replace the phase by $z_r$ after summation, losing at most $O_d(s^2t^{-14})$ and a constant factor. Equation (8) absorbs this loss, so
```math
|\varphi(s,z)|\le\exp\left(-c\left(s^2t^{-15}+\sum_{r\ne0}\min(t^{-2},z_r^2t^{-6})\right)\right)
\qquad (|s|\le t^6). \tag{9}
```

**Positivity of the integral near the origin.** Write $D_t=t^{15/2+3(d-1)}$. By (9), $`\int |s\varphi|\,ds\,dz=O_d(t^{15/2}D_t)`$. After the change of variables $s=t^{15/2}x,\ z=t^3w$, taking a sufficiently large fixed box makes the integral of the absolute value outside it arbitrarily small relative to $D_t$. Inside the box,
```math
\varphi(s,z)=\exp\left(-\tfrac12\operatorname{Var}(sV+z\cdot U)\right)+o(1)
```
with uniformly bounded variance. Indeed, writing $\mu_p(n)=\mathbb E|n-\mathbb E n|^p$, for $p=2,3$ we have
```math
\sum_{r,q}e_{r,q}^p\mu_p(n_{r,q})\ll_d t^{-6p-3},\qquad
\sum_q\mu_p(n_{r,q})\ll_d t^{-2p-2}\quad(r\ne0).
```
Using $\mu_p\ll_p\alpha/(1-\alpha)^p$, we get the first estimate from $O_d(t^{-6p})\sum_{r,q}e^{-\sigma e_{r,q}/2}$ and the second from $\sum_{q\ge0}(t^2+t^6q^2)^{-p}$. The scaled third absolute central moments therefore sum to $O_d(t)$. Expanding each characteristic function through degree two and multiplying gives the estimate inside the box.

The integral of the real part over the unit box is at least a constant times $D_t$. Enlarge to a fixed large box. The approximating expression inside is nonnegative, and the absolute integral outside can be made smaller than half the preceding lower bound. Fourier inversion gives $\Pr(V=E,U=m)\gg_d D_t$. For $V=E+1$ the integrand merely acquires a factor $e^{-is}$, so $|e^{-is}-1|\le|s|$ gives (7).

Finally, for fixed $m$ the actual multiset count is $Z\exp(\sigma E+\eta\cdot m)\Pr(V=E,U=m)$. The ratio of the next count to this one is $\exp(\sigma)$ times (7). Apply (6) and sum over all $m$ in (4). Other multiplicities constitute an exponentially small fraction, proving (1).

## 2. The two classes for integral minimum sums

Put $P(\ell)=B_{1,0}(2\ell)$ and let $P_k(\ell)$ count those partitions whose numerators sum to at most $k$. Also put
```math
L=2\ell-k,\qquad H(L)=B_{4,\,2L\bmod4}(4L).
```
By the [lattice classification](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) and the [bound on the remaining sum for half-integral solutions](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), on a plateau with integral minimum sum $k\ge12$ we have
```math
N_k(\ell)=P_k(\ell)+H(L).
```
The function $H(L)$ counts only solutions containing a nonintegral entry. It corresponds to `half_part(L)` in the [counting program](../../lab/math_ai/theory/counts.py) and is called $J(L)$ in the [inverse counting proof](../proofs/03-inverse-counts/counts-that-occur-twice.md). It vanishes for $L<-1$. On the plateau $\ell\le k-2$, since a vector of $k-1$ ones satisfies $\Phi(x)=\binom{k-1}2$.

**Integral branch.** Put $T_a=\binom a2$. After deleting all copies of the numerator 1, $\ell=\sum_{a\ge2}T_an_a$. If $\sum_{a\ge2}an_a>k$, then
```math
\sum_{a\ge3}a(a-2)n_a<2\ell-k\le\ell .
```
The other entries and $\ell$ determine the multiplicity of 2. Replacing $a\ge3$ by $a-2$ gives a sum of squares at most $\ell$, so at most $\exp(C\ell^{1/3})$ partitions are excluded, where $C=3(A/2)^{2/3}$. This bound follows by optimizing $\prod_{j\ge1}(1-e^{-s j^2})^{-1}\le e^{A/\sqrt s}$ over $s$. On the other hand, the pointwise estimate gives $\log P(\ell)=C(2\ell)^{1/3}+O(\log\ell)$. Thus the condition on the remaining sum introduces only an exponentially small relative error. Equation (1) gives
```math
\frac{P_k(\ell+1)}{P_k(\ell)}
=1+2^{-1/3}A^{2/3}\ell^{-2/3}+O(\ell^{-5/6}). \tag{10}
```

**Half-integral branch.** When $L\to\infty$, (1) gives
```math
\frac{H(L+2)}{H(L)}
=1+2A^{2/3}L^{-2/3}\left(1-\frac{4L_4}{9A}\left(\frac{A}{8L}\right)^{1/9}+O(L^{-1/6})\right). \tag{11}
```
For $L\ge\ell/3$, since $L<\ell$, the ratio in (11) strictly exceeds that in (10), and both branches increase strictly. For $L<\ell/3$, by (3), $H(L)$ and $H(L+2)$ are smaller than $P_k(\ell)$ by a factor of at least $\exp(c\ell^{1/3})$ because $4\ell/3<2\ell$. Thus the positive increment in (10) suffices. For sufficiently large $\ell$ these conclusions hold uniformly over all plateaus containing that index.

This also shows that for sufficiently large $k$, as $\ell$ increases the branches **change order at most once**, and equality occurs at most once. Integral solutions initially predominate, and once $L\ge\ell/3$ holds, $H(L)/P_k(\ell)$ increases strictly. Some plateaus do not contain a crossover. The [frequency of crossovers](../../04-computations/proportions-on-integer-plateaus.md) gives the changing proportions and the number of plateaus with a crossover. The [curvature at the crossover](../proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md) further compares the rates of growth on consecutive steps.

**Equality at fixed indices.** For bounded $\ell$ and sufficiently large $k$ the half-integral branch vanishes and the integral branch has no sum constraint. Adding one numerator 2 maps level $n-1$ bijectively onto the solutions at level $n$ containing a 2. Thus the counts agree exactly when $n$ cannot be written as a sum of terms $T_a$ with $a\ge3$. The triangular numbers of this kind below 18 are $3,6,10,15$. Each of $18,19,20$ is a sum of threes and tens, and we can repeatedly add 3 thereafter. This gives the nine exceptions stated above.

The [global maximum theorem](three-term-asymptotic-for-the-log-maximum.md) already ensures that for sufficiently large $X$ all maximizing targets have integral minimum sum and that the maximal count tends to infinity. Equality cases with bounded $\ell$ therefore cannot attain the maximum. If a maximizing target could be lowered by 1 within the same plateau, the count would increase strictly, a contradiction. Thus the target must be the left endpoint.

Similarly, by the [bound on the remaining sum within a plateau](../02-counts-and-inverse-questions/recurring-counts.md) and the counting classification for $d=2$, on the other five types of zero-offset plateaus the count also increases strictly at each step in $\ell$ once $\ell$ is sufficiently large. For $d=2$ there are at most two extra solutions, which do not affect the increment estimate from (1).
