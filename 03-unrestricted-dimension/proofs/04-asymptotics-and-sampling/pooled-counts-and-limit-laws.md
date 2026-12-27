# Limiting distributions under uniform sampling of exact optimizers for targets up to X

Write $T(x)$ for the sum of the coordinates and $\Phi(x)$ for the sum of the floored pairwise products. For a target $M$ let $g(M)$ be the minimum sum among vectors satisfying $\Phi(x)\ge M$. A vector with $T(x)=g(M)$ and $\Phi(x)=M$ is an exact optimizer. Denote their number up to permutation and insertion or deletion of zeros by $N(M)$. Write
```math
S_s(X)=\sum_{1\le M\le X}N(M)^s,\qquad
\mathcal N(X)=\max_{1\le M\le X}N(M),\qquad
\Pr_s(M=m)=\frac{N(m)^s}{S_s(X)}\quad(s>0).
```
**Two sampling schemes.** Target 1 has one exact optimizer and target 17 has four. Among just these two targets, uniform target sampling selects 17 with probability $1/2$. Uniformly choosing one of the five solutions gives target 17 with probability $4/5$. Here we include all exact optimizers. The [two schemes with at most three distinct positive values](../../06-random-sampling/sampling-targets-or-optimizers.md) include only solutions meeting that restriction.

Now consider $1\le M\le X$. For $s>0$ targets without exact optimizers have weight zero. Choose a target according to $\Pr_s$ and then sample uniformly among its exact optimizers. Each target–optimizer pair $(M,\mathbf x)$ has probability $N(M)^{s-1}/S_s(X)$. Taking $s=1$ gives each solution probability $1/S_1(X)$. If we first sample uniformly among targets admitting an exact optimizer and then uniformly among their respective solutions, each solution has probability proportional to $1/N(M)$.

**The two limiting distributions differ.** Under uniform target sampling, $M/X$ tends to a uniform law and the share with integral $g(M)$ is approximately [48.8694%](../../../01-bounds/error-distribution.md). Under uniform sampling of exact optimizers, the probability of integral $g(M)$ tends to 1. Almost all sampled solutions are half-integral with a nonintegral entry. The typical target distance from $X$ has order $X^{5/6}$, and the typical minimum sum distance from $\sqrt{2X}$ has order $X^{1/3}$. For a fixed target use the results for its [distinct values](distinct-values-in-random-optimizers.md) and [exceptional entries](multiplicity-of-the-mode.md). Averages across targets do not apply directly.

Sections 1 and 2 first fix $s>0$. Sections 3–5 prove the formulas, with (10) allowing $s$ to vary with $X$. Section 6 studies weights near uniform target sampling and larger weights separately. In particular, for $s\asymp X^{1/12}$ the three independent exponential limits in Section 2 no longer hold.

## 1. Power sums and arithmetic means

Follow the notation of the [minimum sum error distribution](../../../01-bounds/error-distribution.md) and [pointwise counts with explicit constant](relative-error-bounds.md). Put
```math
\begin{gathered}
Y=\sqrt{2X},\quad c=\sqrt2-\tfrac12,\quad b=c-\tfrac12=\sqrt2-1,\qquad
K=8\sqrt2\,b,\quad w=8bY=K\sqrt X,\\[0pt]
A=\tfrac{\sqrt\pi}{2}\zeta(3/2),\quad t=(A/(2w))^{1/9},\\[0pt]
C_V=\sqrt2\prod_{j=3,5,6,7}\frac{(\sqrt j-\sqrt2)^2}{2},\qquad
C_\Sigma=\frac{bC_V}{\sqrt2 A^2}=0.00053573566347\ldots,\\[0pt]
f_4(w)=\tfrac{3A}{2}t^{-3}-L_4t^{-2}+D_4t^{-1},\qquad
B_X=\mathcal C_4\,t^{21/2}\exp(f_4(w)).
\end{gathered}
```
See [Section 1 of the pointwise count](relative-error-bounds.md) for the exact definitions of $L_4,D_4,\mathcal C_4$ and [Part I, (3) of the asymptotic expansion](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) for $c_{1,4}$. Also put
```math
\alpha=\frac{4L_4}{9A},\qquad \delta=\frac{2D_4}{9A},\qquad
\lambda=1-\alpha t+\delta t^2 .
```

**Theorem 1.** For every fixed $s>0$,
```math
\boxed{\displaystyle
S_s(X)=\frac{C_\Sigma\sqrt X}{s^3}\,B_X^s
\left(1+(s c_{1,4}+3\alpha)t+O_s(t^2)\right)
\sim \frac{C_\Sigma\sqrt X}{s^3}\,\mathcal N(X)^s .} \tag{1}
```
In particular, put $t_0=(A/(2K))^{1/9}$. Then
```math
\begin{aligned}
S_1(X)&=C_\Sigma\mathcal C_4 t_0^{21/2} X^{-1/12}
\exp(f_4(K\sqrt X))\\[0pt]
&\qquad{}\times\left(1+(c_{1,4}+3\alpha)t_0X^{-1/18}+O(X^{-1/9})\right).
\end{aligned}
```
Use exact coefficients in the exponent. The prefactor is approximately $1.52966353\times10^{-5}$ and the coefficient of the first correction in parentheses is about $1.83680614$. For integer $X$ compare the same statistic in both schemes, the expected ratio of the count at the sampled target to the maximal count up to the same cutoff.

| Target selection | Mean count at the sampled target | Equivalent after division by $\mathcal N(X)$ |
|---|---:|---:|
| Uniform among $1\le M\le X$, counting zero if no exact optimizer exists | $S_1(X)/X$ | $C_\Sigma/\sqrt X$ |
| Uniform among all exact optimizers | $S_2(X)/S_1(X)$ | $1/8$ |

The second row follows by dividing the instances $s=2,1$ of (1). If the first row is restricted to targets admitting an exact optimizer, the denominator becomes the number of targets with $N(M)>0$. By the [count of targets without exact optimizers](../../../04-computations/plateau-and-mixed-radical-frequencies.md) this differs from $X$ by $O(\sqrt X)$, leaving the leading term unchanged.

## 2. Three independent distances

Denote the left endpoint of the integral plateau $k=g(M)$ by $m_k=F(k^-)+1$, where $F(k^-)$ is the maximum, over vectors with $T(x)<k$, of $\Phi(x)$. Write
```math
D(k)=\binom k2-m_k,\qquad \ell=\binom k2-M,\qquad
h=\frac{1}{8s t^6}\approx0.3175137457\,\frac{X^{1/3}}s .
```
Here $\ell$ is the distance from the target to the right endpoint and $D(k)-\ell=M-m_k$ the distance to the left endpoint. Define
```math
U=\frac{b(Y-k)_+}{h},\qquad
V=\frac{ck-D(k)}h,\qquad
Z=\frac{D(k)-\ell}h . \tag{2}
```
Taking the positive part accommodates a final plateau possibly slightly above $Y$. For nonintegral minimum sums set all three coordinates to $+\infty$.

**Theorem 2.** Fix $s>0$. The probability of a nonintegral minimum sum is $O_s(\exp(-a_s X^{1/6}))$ for some $a_s>0$. Uniformly for all nonnegative reals $u,v,z$,
```math
\boxed{\displaystyle
\Pr_s(U\le u,V\le v,Z\le z)
=(1-e^{-\lambda u})(1-e^{-\lambda v})(1-e^{-\lambda z})
+O_{s,\epsilon}(X^{-1/6+\epsilon}).} \tag{3}
```
Thus the three distances converge to independent mean-one exponential variables $E_1,E_2,E_3$. All rows below **converge jointly**, with repeated occurrences of $E_i$ in the right column denoting the same value. Evaluate quantities involving $k$ only on integral plateaus. The probability of a nonintegral minimum sum tends to zero.

| Quantity | Limit |
|---|---|
| $b(Y-k)/h$ and $b(X-M)/(Yh)$ | Both $E_1$ |
| $(ck-D(k))/h$ | $E_2$ |
| $(M-m_k)/h$ | $E_3$ |
| $(ck-\ell)/h$ | $E_2+E_3$ |
| $(cY-D(k))/h$ | $(c/b)E_1+E_2$ |
| $(cY-\ell)/h$ | $(c/b)E_1+E_2+E_3$ |
| $s\log(\mathcal N(X)/N(M))$ | $E_1+E_2+E_3$ |

Thus for $s=1$ the natural scales of the minimum sum and target are approximately $0.766546 X^{1/3}$ and $1.084060 X^{5/6}$ respectively. In proportional form, $Y(c-D(k)/k)/h$ and $Y(c-\ell/k)/h$ converge to $E_2$ and $E_2+E_3$ respectively. In the latter expression $\ell/k$ may also be replaced by the minimum sum error $k-(1+\sqrt{1+8M})/2$. In the table $cY$ may be replaced by the actual maximal deficit on integral plateaus with $M\le X$.

There is also a pointwise result. Uniformly for fixed $R>0$ and all integers $0\le j\le Rh$,
```math
\Pr_s\big(\exists k\in\mathbb Z_{\ge2}\mathpunct{:} g(M)=k,\ M=m_k+j\big)
=\frac{\lambda}{h}e^{-\lambda j/h}
\left(1+O_{s,R,\epsilon}(X^{-1/6+\epsilon})\right). \tag{3a}
```
Although [all sufficiently late records occur at left endpoints of integral plateaus](../../03-growth-and-records/adjacent-ratios-and-records.md), the probability that a uniformly sampled exact optimizer has such an endpoint as its target is only about $1/h$.

**How many targets reach half the maximal count?** More generally, fix $0<q<1$ and set $r=\log(1/q)$. Then
```math
\begin{aligned}
\#\{M\le X:N(M)\ge q\mathcal N(X)\}
&\sim C_\Sigma\sqrt X\,\frac{r^3}6,\\[0pt]
\Pr_s(N(M)\ge q\mathcal N(X))
&\longrightarrow 1-e^{-sr}\left(1+sr+\tfrac12s^2r^2\right).
\end{aligned} \tag{4}
```
For $q=1/2$ there are approximately $0.00002973553\sqrt X$ such targets, accounting for about $`3.3313\%`$ of all exact optimizers. These are asymptotic values with no effective starting threshold.

## 3. Counting targets without weights

The [left endpoint formula for integral plateaus](../../../01-bounds/error-distribution.md) gives
```math
D(k)=k\min_{j=2,3,5,6,7}\left(\frac{\sqrt j-1}2+
\frac{\{k\sqrt j\}}{\sqrt j}\right)+O(1),\qquad D(k) \lt ck .
```
Every sufficiently large integer occurs as a minimum sum. By [equation (1) of the minimum sum frequency error bound](../../../01-bounds/frequencies-and-counting-errors.md), for any interval $I$ of consecutive integers in $[2,Y]$ and $0\le a\le a_0$ with $a_0$ fixed and sufficiently small,
```math
\#\{k\in I:D(k)/k\ge c-a\}
=|I|\big(C_Va+O(a^2)\big)+O_\epsilon(Y^\epsilon). \tag{5}
```
Subtract at the two endpoints and use $R(c-a)=C_Va+O(a^2)$. Taking left limits replaces strict inequalities by weak ones. The constant $C_V$ comes from the right endpoint density under **uniform sampling of integral plateaus**. Under sampling over all targets the right endpoint density of the minimum sum error is $(1-c)C_V$, differing by a constant factor.

Allow $s$ to vary with $X$ and initially assume $\sqrt Y\le h=o(Y)$. Write
```math
\Omega=\frac{C_V h^3}{bY}=\frac{C_\Sigma\sqrt X}{s^3},\qquad
e_h=\frac hY+\frac{Y^{1+\epsilon}}{h^2}.
```
For each target on an integral plateau place mass $1/\Omega$ at its $(U,V,Z)$, retaining only $M\le X$, to obtain a measure $\nu_h$. Write $Q=[0,u]\times[0,v]\times[0,z]$ and $R_0=1+u+v+z$. Then
```math
\boxed{\displaystyle \nu_h(Q)=uvz+O_\epsilon(R_0^4 e_h).} \tag{6}
```

First suppose $R_0h\le a_1Y$ for a fixed sufficiently small $a_1>0$. All plateaus with $k\le Y$ are complete. The first condition leaves $Y-uh/b\le k\le Y$ and the second requires $D(k)/k\ge c-vh/k$. Replacing the denominator $k$ by each endpoint of the interval and bounding on both sides by (5) gives the following number of plateaus
```math
\frac{uh}{b}\frac{C_V vh}{Y}
+O_\epsilon\left(R_0^3\frac{h^3}{Y^2}+Y^\epsilon\right).
```
Now $D(k)\ge ck-vh>zh$, so each plateau has exactly $\lfloor zh\rfloor+1$ targets satisfying the third condition. Also $g(M)\le Y+O(1)$, so truncated plateaus with $k>Y$ contribute at most $O(zh+1)$ additional targets. Dividing by $\Omega$ gives (6), using $1/h\le h/Y$. For $R_0h>a_1Y$ use $\nu_h(Q)\le X/\Omega\ll (Y/h)^3$ and $uvz\le R_0^3$.

Write $p=U+V+Z$. For $1/2\le l\le 2$ equation (6) gives
```math
\int_Q e^{-lp}\,d\nu_h
=l^{-3}(1-e^{-lu})(1-e^{-lv})(1-e^{-lz})+O_\epsilon(e_h). \tag{7}
```
Indeed, express $e^{-lU}$ as $`\int_U^\infty l e^{-la}\,da`$ and do the same for the other two coordinates. Exchange the integrals and use (6) with each upper limit replaced by the smaller of the original limit and the integration variable. Integrate the polynomial error directly. Any upper limit may be infinite. Provided $e_h=O(1)$, the same argument for every fixed $l>0$ gives $\int(1+p)^j e^{-lp}d\nu_h=O_{j,l}(1)$, since half the exponential decay absorbs the polynomial.

## 4. Variation of the count within the window

**Retaining only the half-integral branch on integral plateaus.** [Section 1 of the three-term estimate for the maximal count](../../03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md) gives the parameter bound for all seven lattices
```math
W_d\le d(\sqrt8-\sqrt d)(Y+O(1)).
```
The coefficient is maximal only at $d=4$, and the additional counts outside the lattices are bounded. Thus for nonintegral plateaus, integral branches on integral plateaus, and half-integral branches with $W_4<3w/4$, each contribution is at most $B_X\exp(-aY^{1/3})$ for a fixed $a>0$. We may decrease $a$ below.

On an integral plateau write
```math
W_4=8\ell-4k=4L,\qquad L=k(k-2)-2M .
```
By the [exact half-integral count](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), for $k\ge12$ this branch has exactly $H(L)$ solutions, where $`H(L)=B_{4,\,2L\bmod4}(4L)`$ is the unrestricted count after deleting numerator 4. For $W_4\ge3w/4$ the integral branch parameter is at most $2Y+O(1)<3w/4$, so
```math
N(M)=H(L)(1+O(e^{-aY^{1/3}})).
```
The following identity splits the distance from the upper bound into three terms corresponding to the coordinates of (2).
```math
\boxed{w-W_4=8\big(b(Y-k)+(ck-D(k))+(D(k)-\ell)\big)=8hp+O(1).} \tag{8}
```

**One extra order of accuracy from fourth differences.** For an asymptotic equivalent alone, $H(L)\sim\mathcal B_4(4L)$ and (8) suffice. The error in (3) requires control of the ratio of counts at two points. Put $t_x=(A/(2x))^{1/9}$ and let $\Delta$ denote the forward difference in integer $L$. We show
```math
\Delta\log H(L)
=4t_x^6(1-\alpha t_x+\delta t_x^2)+O(t_x^9),\qquad x=4L. \tag{9}
```

Equation (9) also follows directly from the [arbitrary-order expansion](lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order). Take $R=8$ and expand at $x$ and $x+4$ separately. Both parities share the coefficients, with combined remainder $O(t_x^9)$. The differences of the logarithmic prefactor and of each positive power term are $O(t_x^9)$. The derivative at the end of this section gives the difference of $f_4$.

We include a proof needing only the first correction and fourth differences. Use Section 2 on [higher differences after interleaving the parities](monotonicity-by-parity.md). Write $T=t_x$ and $a_j=e^{-4jT^6(1-\alpha T)}H(L+j)/H(L)$. Then $\Delta_j^r a_0=O(T^{15r/2})$ for $1\le r\le4$. The interpolation polynomial
```math
P(v)=1+\sum_{r=1}^4\binom vr\Delta_j^r a_0
```
tends uniformly to 1 on $[0,4]$, and $P^{(r)}=O(T^{15r/2})$. Hence $(\log P)^{(4)}=O(T^{30})$. Integrate the fourth derivative over the four-dimensional unit cube. Using $P(j)=a_j$ and the vanishing fourth difference of the linear exponent gives $\Delta^4\log H(L)=O(T^{30})$.

On the other hand, [Part I, (1) of the lattice expansion](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) gives
```math
R(L)=\log H(L)-\log\mathcal B_4(4L)-c_{1,4}t_{4L}=O(T^2).
```
The subtracted smooth part has fourth derivative $O(T^{33})$, so $\Delta^4 R(L)=O(T^{30})$. Take $n=\lfloor T^{-7}\rfloor$. Throughout $0\le j\le3n$ we have $t_{4(L+j)}\asymp T$ and the discrete Taylor expansion gives
```math
R(L+j)=\sum_{r=0}^3\binom jr\Delta^rR(L)+O(n^4T^{30}).
```
The remainder is $O(T^2)$. At $j=0,n,2n,3n$ the cubic on the right is $O(T^2)$. Rescaling the argument to $j/n$ makes every coefficient $O(T^2)$. Comparing $j=1,0$ gives $\Delta R(L)=O(T^2/n)=O(T^9)$. Finally,
```math
f_4'(x)=t_x^6(1-\alpha t_x+\delta t_x^2),\qquad f_4''(x)=O(t_x^{15}).
```
The logarithmic prefactor and $c_{1,4}t_x$ both have first difference $O(T^9)$, proving (9) without differentiating the pointwise remainder.

## 5. Weighted summation and actual records

Put $`H_*=H(\lfloor w/4\rfloor)`$. This unrestricted count serves as a reference. Its parameter need not be attainable for targets up to $`X`$. Fix $`0<\epsilon<1/2`$ and allow
```math
sY^{1/3}\longrightarrow\infty,\qquad 0 \lt s\le Y^{1/6-\epsilon}. \tag{10}
```
Then $`h=o(Y)`$ and $`e_h=o(1)`$. Sum (9) over $`W_4\ge 3w/4`$. By (8) and $`s t^6=1/(8h)`$,
```math
s\log\frac{N(M)}{H_*}
=-\lambda p+O\left(\left(t^3+\frac hY\right)(1+p)^2\right). \tag{11}
```
Specifically, the accumulated error is $O(s t^9(1+hp))$, the variation in the leading slope contributes $O(s t^{15}(1+hp)^2)$, and rounding and the bounded displacement of the final plateau add $O(1/h)$. The slope in (9) is at least a constant times $t^6$ throughout, so both $`(N/H_*)^s`$ and $`e^{-\lambda p}`$ are $`O(e^{-a p})`$. By $`|e^x-e^y|\le |x-y|(e^x+e^y)`$ and the integral bound following (7), replacing $`(N/H_*)^s`$ by $e^{-\lambda p}$ gives total error $O(t^3+h/Y)$ after division by $\Omega$.

The contribution from all other targets divided by $`\Omega H_*^s`$ is at most
```math
O\left(\frac X\Omega e^{-a sY^{1/3}}\right)
=O\left((Y/h)^3e^{-a'Y/h}\right)=O(h/Y).
```
where $`H_*\sim B_X`$. On integral plateaus with $W_4<3w/4$ we have $p\gg Y/h$, so restoring the integral of $e^{-\lambda p}$ gives the same upper bound. Thus by (7),
```math
\boxed{\begin{aligned}
\frac{S_s(X)}{\Omega H_*^s}&=\lambda^{-3}+O_\epsilon(e_h),\\[0pt]
\Pr_s((U,V,Z)\in Q)&=
(1-e^{-\lambda u})(1-e^{-\lambda v})(1-e^{-\lambda z})+O_\epsilon(e_h).
\end{aligned}} \tag{12}
```
For fixed $s$ we have $e_h=O_{s,\epsilon}(Y^{-1/3+\epsilon})$, where $\epsilon$ may be arbitrarily small. The contribution from nonintegral plateaus decays exponentially. In the retained region, even after sampling uniformly among solutions of a given target, the conditional probability of an integral solution is $O(e^{-aY^{1/3}})$.

Applying $`H_*=B_X(1+c_{1,4}t+O(t^2))`$ and $`\lambda^{-3}=1+3\alpha t+O(t^2)`$ gives the expansion in (1). Each of the three integrals supplies one $`\lambda^{-1}`$, accounting for $`3\alpha`$. With the exact normalization $`H_*`$ we can retain another term
```math
\lambda^{-3}=1+3\alpha t+(6\alpha^2-3\delta)t^2+O(t^3).
```
For instance, if we draw two solutions independently and uniformly with replacement, the probability of drawing the same target is
```math
\frac{S_2(X)}{S_1(X)^2}
=\frac{\lambda^3}{8C_\Sigma\sqrt X}\left(1+O_\epsilon(X^{-1/6+\epsilon})\right).
```

**Fixed distance to the left endpoint.** To prove (3a) fix $M=m_k+j$ directly in (6), with $0\le j\le Rh$. Again take only integral plateaus with $j\le D(k)$ and $M\le X$. Put mass $h/\Omega$ at each retained $(U,V)$. The mass of $[0,u]\times[0,v]$ is then
```math
uv+O_{\epsilon,R}((1+u+v)^3e_h).
```
Indeed, all complete plateaus in the small window satisfy $D(k)>Rh$. Use the plateau count from the proof of (6) directly, since truncation affects only $O(1)$ plateaus. The large window contains $O(Y)$ plateaus, giving a normalized bound $O((Y/h)^2)$. Integrate in two dimensions as in (7) and (11), holding the third coordinate fixed at $j/h$. On this layer the normalized contribution of plateaus with smaller parameters is at most $O((Y/h)^2e^{-a'Y/h})$. Thus the total weight of the layer divided by $`\Omega H_*^s/h`$ is $\lambda^{-2}e^{-\lambda j/h}+O_{\epsilon,R}(e_h)$. Divide again by (12).

**Using the actual record.** Write
```math
\Delta_X=w-\max_{m_k\le X,\ g(m_k)=k}(8D(k)-4k).
```
In (5) take $I=[Y-Y^{1/2+\eta},Y]\cap\mathbb Z$ and $a=Y^{-1/2+\eta}$ with error exponent $\eta$, where $0<\eta<1/2$. There are $(C_V+o(1))Y^{2\eta}$ candidates and (8) gives $-O(1)\le\Delta_X\ll_\eta Y^{1/2+\eta}$. By the [location of record minimum sums](../../03-growth-and-records/frequency-of-records.md) the maximal parameter eventually yields the highest record. Apply (11) there too and take $\eta<\epsilon$. Under (10), $\Delta_X/h=o(1)$, so
```math
\boxed{\displaystyle
\frac{S_s(X)}{\Omega\mathcal N(X)^s}
=\lambda^{-3}\exp(s t^6\lambda\Delta_X)\big(1+O_\epsilon(e_h)\big).} \tag{13}
```
This proves the equivalent in (1). For correction terms, switching to the actual record requires retaining $\Delta_X$. For fixed $s$ the term $t^6\Delta_X$ can exceed $t^2$. In the decomposition (8) at the record, $Y-k\ge-O(1)$ and $ck-D(k)\ge0$, so
```math
\max_{m_k\le X,\ g(m_k)=k}D(k)=cY+O_\eta(Y^{1/2+\eta}) .
```
This differs from $cY$ by $o(h)$, justifying the substitution of the actual maximal deficit in Section 2.

**Joint limits and targets with high counts.** Under (10) we have $`s\log(\mathcal N(X)/H_*)=o(1)`$. Equation (11) and tightness give $s\log(\mathcal N(X)/N(M))=p+o_{\Pr_s}(1)$. Also
```math
X-M=Y(Y-k)-\tfrac12(Y-k)^2+k/2+\ell .
```
Since $h=o(Y)$ and $h\to\infty$, the normalized target and minimum sum distances differ by a quantity tending to zero in probability. The minimum sum error $W_M=k-(1+\sqrt{1+8M})/2$ satisfies $2\ell=2kW_M-W_M(W_M+1)$ and $W_M=O(1)$, so $W_M$ may replace $\ell/k$. The other rows follow by adding coordinates in (2).

For the first line of (4) use the coordinates for $s=1$ but **count each target once**. By the exponential bound after (11), targets reaching the prescribed fraction satisfy $p=O_q(1)$. Conversely, on any fixed bounded coordinate region (8) gives $W_4\ge3w/4$, so $\log(\mathcal N(X)/N(M))=p+o(1)$ uniformly. Apply (6) by approximating the simplex $U+V+Z\le r$ with boxes. Its boundary has zero volume and its volume is $r^3/6$. The second line is the distribution function of a sum of three independent exponentials evaluated at $sr$.

## 6. From equal target weights to equal solution weights

**Small weights.** For $s=s_X\ge0$ with $sX^{1/6}\to\tau<\infty$, assign every target weight 1 when $s=0$. Take independent uniforms $T$ and $U_d$ on $[0,1]$ for $`d\in\{1,2,3,5,6,7\}`$. Set
```math
a_d=(\sqrt d-1)/2,\quad Y_d=a_d+U_d/\sqrt d,\quad
W=\min_d Y_d,\quad J=\arg\min_d Y_d,\quad V_0=\min_{d\ne1}Y_d .
```
Use the limiting variables from [sampling a random target](../../../04-computations/limiting-distribution-of-counts.md)
```math
Z_0=3\sqrt2(A/2)^{2/3}
\begin{cases}
\max(W,4W-2)^{1/3},&J=1,\\[0pt]
\big(J(W-a_J)\big)^{1/3},&J\ne1 .
\end{cases}
```
Then
```math
\boxed{\displaystyle \frac{S_s(X)}X\longrightarrow
G(\tau)=\mathbb E\exp(\tau T^{1/6}Z_0).} \tag{14}
```
The joint limit under $\Pr_s$ is obtained by weighting the uniform model above by the density $\exp(\tau T^{1/6}Z_0)/G(\tau)$. Here $M/X$ corresponds to $T$, $g(M)/Y$ to $\sqrt T$ and the lattice and error of the minimum sum to $(J,W)$. On the integral minimum sum event $J=1$, the pair $(D(k)/k,\ell/k)$ corresponds to $(V_0,U_1)$ with $U_1<V_0$.

First use uniform target weights. Applying the known lattice and error distribution on each initial segment $M\le aX$ proves independence of $T$. On integral plateaus also record $D(k)/k$. Within each plateau $\ell/k$ traverses $[0,D(k)/k]$ in steps of $1/k$. For continuous test functions replace the sum on a plateau by $k$ times an integral and $M/X$ by $(k/Y)^2$. Apply partial summation in $k$ with the full-range distribution cited in (5). Since $`k\,dk/X=d((k/Y)^2)`$, this gives exactly the joint measure above on $U_1<V_0$. Finally $\log\max(1,N(M))/X^{1/6}$ is uniformly bounded and converges jointly to $T^{1/6}Z_0$. Targets without exact optimizers account for only $O(X^{-1/2})$, so bounded continuous weights permit passage to the limit.

This also checks the constant independently. Put $`z_*=3(A/2)^{2/3}K^{1/3}`$. By the upper endpoint formula for the random target law above,
```math
\Pr(Z_0>z_*-u)\sim \kappa u^2,\qquad
\kappa=\tfrac12 C_V(3b/z_*)^2 .
```
Integrating also over the independent $T$ gives $`\Pr(T^{1/6}Z_0>z_*-u)\sim(2\kappa/z_*)u^3`$. Thus
```math
G(\tau)\sim\frac{12\kappa}{z_*}\frac{e^{\tau z_*}}{\tau^3},
\qquad \frac{12\kappa}{z_*}=C_\Sigma\qquad(\tau\to\infty).
```
Here we pass to the limit before increasing $\tau$. Equation (6) separately handles windows shrinking with $X$.

**Large weights.** The upper end of (10) cannot be increased in exponent. If $s\ge c_0Y^{1/6}$ for fixed $c_0>0$, then $h=O(\sqrt Y)$ and only boundedly many integral plateaus occur in any fixed square $0\le U,V\le R$. Indeed $|Y-k|=O_R(h+1)$ and by the bound for $j=2$,
```math
1-\{k\sqrt2\}\ll_R (h+1)/Y .
```
If two candidate integers differ by $q$, then $`\|q\sqrt2\|\gg1/q`$, so $q\gg_R Y/(h+1)$. The number of candidates is at most $O_R(1+(h+1)^2/Y)$. Thus the number of support points of $(U,V)$ in the square is uniformly bounded, precluding convergence to the continuous law of two independent exponentials. We make no claim of a universal replacement limit at the critical scale $s\asymp X^{1/12}$.

## 7. A short computation

The following uses only the Python standard library. For $d=4$ the minimizer is $(u,ru,u)$ and stationarity gives $2r^2=2+r$ and $4(2+r)u^3=\pi^2/64$, hence $L_4=24(1+r)u^2$. The code checks $C_\Sigma$ by two independent formulas and recomputes the scales, the half-peak proportion and the numerical coefficients in (1). The last two lines use approximate values of the previously computed lattice constants.

~~~python
from math import sqrt, pi, prod, fsum, log
n = 10000
zeta = fsum(k**(-1.5) for k in range(1, n)) + (2+.5/n+.125/n**2)/sqrt(n)
A, b = sqrt(pi)*zeta/2, sqrt(2)-1
K = 8*sqrt(2)*b
t0 = (A/(2*K))**(1/9)
CV = sqrt(2)*prod((sqrt(j)-sqrt(2))**2/2 for j in (3,5,6,7))
C = b*CV/(sqrt(2)*A*A)
top = 3*(A/2)**(2/3)*K**(1/3)
tail = CV/2*(3*b/top)**2
assert abs(C-12*tail/top) < 1e-16
h0 = 1/(8*t0**6)
print(C, h0, h0/b, sqrt(2)*h0/b)
x = log(2)
print(C*x**3/6, 1-(1+x+x*x/2)/2)
r = (1+sqrt(17))/4
u = (pi*pi/(256*(2+r)))**(1/3)
alpha = 4*24*(1+r)*u*u/(9*A)
C4, c14 = 0.145927540056724, 0.516100887535514
print(C*C4*t0**10.5, (c14+3*alpha)*t0)
~~~

[Pointwise counts](relative-error-bounds.md) · [Maximal counts and record fluctuations](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) · [Uniform target sampling](../../../04-computations/limiting-distribution-of-counts.md) · [Minimum sum frequency errors](../../../01-bounds/frequencies-and-counting-errors.md)
