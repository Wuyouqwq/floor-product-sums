# A billion jumps in the last exceptional row

For a fixed positive shift $c$, sufficiently late unit intervals have at most two jumps. How many can occur in the **very last** interval before that rule takes over?

Here and throughout we count distinct jumps inside $`[k,k+1)`$, omitting the change at the next integer. Write $C(k)=k(k-1)/2$, $Q=\sqrt{(2-c)/(1-c)}$, $\beta=c/(2-c)$ and $L=6-2\sqrt2$. A gain is the maximum minus $C(k)$. Let $N$ count the jumps **after** the gain first reaches two and $G$ denote the greatest gain in the row. Thus the full jump count in the cases below is $2+N$.

| Shift | Last exceptional $k$ | $N$ | First gain above two | $G$ |
|---:|---:|---:|---:|---:|
| $1/65$ | 202 | 1 | 3 | 3 |
| $10^{-3}$ | 3,145 | 3 | 6 | 12 |
| $10^{-6}$ | 3,168,418 | 23 | 31 | 537 |
| $10^{-12}$ | 3,171,572,242,708 | 693 | 288 | 479,844 |
| $10^{-36}$ | 3,171,572,875,253,809,899,441,280,144,675,109,205 | 1,070,704,173 | 1,768,058,487 | 1,146,407,425,706,264,071 |

Each following row has exactly two jumps. In the last example over a billion jumps fit inside an interval of length less than $10^{-27}$ between the first and last extra jumps. The table is reproducible by `python -B cert/pair_witness.py --last 1e-36` and the other rational inputs, using [integer arithmetic](cert/pair_witness.py). The powers $1/4$ and $1/2$ describing the fluctuations of $N$ and $G$ are sharp. Section 4 gives their constants.

## 1. One integer determines all the extra jumps

Assume $`0<c\le1/65`$, $ck\ge3.07$. By [the strip theorem](last-strip.md) the two [stable jumps](stable-formula.md) occur first. All further improvements come from $n$ copies of $Q$ and $\ell$ copies of $1/Q$, with $n,\ell$ nonnegative integers. If $ck\ge L$ there are no such improvements. For the rest of this section take $`ck<L`$.

Let $m=2n+\ell$. Then the cost $T_\ell$ and score $B_\ell$ are

```math
T_\ell=\frac Q2(m-\beta\ell),\qquad
4B_\ell=(m-1)^2-(\ell-1)^2 . \tag{1}
```

Any pair with $T_\ell\le k+1$ and $B_\ell\ge C(k)+3$ has $`T_\ell>k+0.97455`$. Indeed a smaller cost would contradict the strip theorem. Also $`(\ell-1)^2<11k`$ by [the two-index bound](two-value-cutoff.md). Consequently $m$ belongs to

```math
\left(\frac{2(k+0.97455)}Q,\quad
\frac{2(k+1)}Q+\frac{1.73}{k}(1+\sqrt{11k})\right),
```

an interval of length less than one since $k\ge200$. There is **at most one** integer $m$ for all the extra jumps together. It must be
```math
m=1+\left\lceil\sqrt{2k(k-1)+12}\right\rceil . \tag{2}
```
Indeed this is the smallest index permitting the score. At any larger index with cost at most $k+1$, the discount $`\beta\ell<1`$ means the parity choice $\ell=1$ or $2$ at (2) has strictly lower cost and already qualifies.

Set $D=(m-1)^2-2k(k-1)-12$. Let $\ell_0$ be the largest integer at most $1+\sqrt D$ of the same parity as $m$. Let $`\ell_*`$ be the smallest **positive** integer of this parity satisfying $`T_\ell<k+1`$. For even $m$ the choice $2$ is cheaper than $0$ at equal score. If $`\ell_*>\ell_0`$, there are no extra jumps, so $N=0$ and $G=2$. Otherwise their complete list is

```math
\begin{aligned}
N&=1+(\ell_0-\ell_*)/2,\qquad 0\le i\lt N,\\
\ell_i&=\ell_0-2i,\qquad u_i=T_{\ell_0}-k+i\beta Q,\\
G_i&=B_{\ell_0}-C(k)+i(\ell_0-1-i),\qquad G=G_{N-1}.
\end{aligned} \tag{3}
```

The jump locations are equally spaced. After the first extra jump, the next increases in score are $`\ell_0-2,\ell_0-4,\ldots,\ell_*`$. Thus each increase is two smaller than the preceding one in that progression. Formula (3) follows directly by subtracting (1) at neighboring parity choices.

At $c=10^{-12}$ the integers are $`m=4\,485\,280\,479\,684`$, $\ell_0=1386$, $`\ell_*=2`$. The successive gains start at $2,288,1672,3054,\ldots$ and end at $479844$. The first extra jump occurs at $u=0.9999999926696157\ldots$.

## 2. Uniqueness and the scores skipped between jumps

Write $M=C(k)+j$, $3\le j\le k$. For each $i$ every target from one above the preceding gain through $G_i$ has the **same unique minimizer** for the inequality score $\ge M$, up to permutation and zeros. Its normalized coordinates are $(m-\ell_i)/2$ copies of $Q$ and $\ell_i$ copies of $1/Q$. It attains exactly the last score in the group. The others have the same exact-score infimum but no minimum.

Here are the details, including the endpoint $k+1$. Let a vector minimize sum for this target at normalized sum $T\le k+1$. Its positive pair demands make it a minimizer for that record as well, so the tight-edge arguments apply. For $ck\ge L$ use [the stable endpoint classification](tailopt/exact-targets.md). Otherwise, remove $n$ ones and use $m'=k-n$, $Z=T-n$, $`A=\sum f_c(y_i)`$ over the remaining entries as in [the strip proof](last-strip.md). Unless all entries are one we have $A\le m'$ since positive $c$ forces $y=f_c(y)$ only at $y=1$ for positive $y$.

If $A=m'$ and $`T<k+1`$, this is a tail with gain at least three and error below one, impossible. If $A=m'$ and $T=k+1$, the same exclusion follows by perturbation. The mass of entries below one is at most one. The mass above one exceeds one, since there must be a high endpoint. Move to a slightly smaller positive shift, shrink all high entries by a common factor just below one and enlarge all low entries by the reciprocal factor. The total sum decreases. All products with score at least two have slack after decreasing the shift. Unit products between high and low entries are unchanged, and the other positive unit demands persist for a sufficiently small change. This includes demands against a unit anchor. Thus the anchor score remains $m'$ by integrality and the new, smaller sum. This contradicts the [uniform two-point tail bound](maxgain/two-point-bound.md) at the smaller shift.

We are left with $A\le m'-1$. Sections 1–3 of the strip proof apply to $T\le k+1$ and gain at least three, using $m'-A\ge Z-A-1$ when excluding ones. The argument needs only the tight-edge weights and the score lower bound in this case. Thus there are at least $0.914k/\sqrt2$ exact copies of $Q$. The [splitting estimate](two-value-cutoff.md) uses only $T^2-2B_{\rm full}\le3k+1$, which holds also at the endpoint. A label $b\ge3$ would strictly lower the sum when split since $`\lfloor b/2\rfloor\delta<(b-1)\delta`$ for $`\delta=c/(1-c)>0`$. The split score is no smaller. With labels at most two, any coordinate off its threshold would also lower the sum on splitting. Hence every such minimizer consists solely of $Q$ and $1/Q$. This proves uniqueness below $k+1$ by (1)–(3).

At the endpoint the $k+1$ ones always minimize if $`j>G`$. A further minimizer exists precisely when some positive $\ell$ of the required parity has $T_\ell=k+1$ and $B_\ell\ge M$ at (2). There is at most one such choice. In either case the [exact-score approximation lemma](tailopt/exact-targets.md) says the infimum for equality equals the minimum for the inequality. Attainment requires a minimizing list scoring exactly $M$.

**At a rational shift, only the ones can minimize at the integer endpoint in this strip.** Indeed for $`ck<L`$, a second minimizer would have $nQ+\ell/Q=k+1$ with $`\ell>0`$, forcing rational $Q$ since $Q^2$ is rational. Write $`Q=p_0/q_0`$ in lowest terms. Then $p_0$ divides $\ell$, so $q_0\le\ell/Q=S$. Equations (2)–(3) of the strip proof give $`S<2.32+\sqrt{0.0508k}<0.4\sqrt k`$. Thus
```math
0\lt p_0^2-2q_0^2=q_0^2 c/(1-c)\lt 0.16L\cdot65/64\lt 1,
```
a contradiction. For $ck\ge L$ the stable classification applies directly. The other possible endpoint shifts in this strip are quadratic irrationals, by the quadratic equation for $Q$.

For the $10^{-12}$ example, targets $C(k)+3$ through $C(k)+288$ share one minimizing list, and only $C(k)+288$ is attained there. The next 1,384 targets share a different list.

## 3. Along a fixed line $c=\lambda/k$

Fix $`3.07\le\lambda<L`$. As $k$ varies, count rows with equal weight. The limiting fraction with extra jumps is $\sqrt2(L-\lambda)/4$. The set of limit points of $N/\sqrt k$ is $`[0,\sqrt{L-\lambda}/2]`$.

Indeed put $\alpha=\sqrt2$ and $\xi=m-1-\sqrt{2k(k-1)+12}$ for the index in (2). Its values are uniformly distributed on $`[0,1]`$ because the square root is $\alpha(k-1/2)+O(1/k)$ and the nonconstant Fourier sums of the irrational rotation are bounded geometric sums before division by the sample size. Away from the endpoints and the following threshold, (1) gives
```math
\ell_0=\sqrt{2\alpha k\xi}+O(1),\qquad
T_{\ell_0}-k=\frac{\alpha-1}2+\frac\lambda4+\frac{\xi}{\alpha}+O(k^{-1/2}).
```
The same cost expansion holds at $\ell=1$ or $2$. Thus $`0<\xi<\alpha(L-\lambda)/4`$ in the interior gives the full progression and $N/\sqrt k=\sqrt{\xi/\alpha}+o(1)$. Above that range it is empty. The boundary can only shorten the progression and contributes zero limiting frequency. This proves both assertions. On any compact subinterval of the winning range, order $\sqrt k$ jumps are packed into a total width of order $1/\sqrt k$.

## 4. The last exceptional row has a different scale

Now let $k=k_0(c)-1$ and take $c\downarrow0$. The [last-row theorem](two-value-cutoff.md) applies for all sufficiently small $c$. Put $x_1=c^{1/4}N$, $`x_2=\sqrt c\,G`$ and $`M_*=\sqrt{2+\sqrt2/2}`$. The respective sets of limit points are exactly

```math
\boxed{\quad \operatorname{LimPts}(x_1)=[0,M_*],\qquad
 \operatorname{LimPts}(x_2)=[0,M_*^2].\quad}
```

More precisely, use the logarithmic sampling law and notation of [the shortfall proof](last-exception.md), Sections 1–4. Draw $z$ with density $1/(z\log U)$ on $`[1,U)`$, and $(r,v)$ uniformly by area in its region $\mathcal D_z$. Then the joint limiting distribution is the law of
```math
\left(\frac{\sqrt{Lv}}{2},\ \frac{Lv}{4}\right).
```

**Proof.** Write $X=L/c$, $R=\sqrt X$, $A=1/\sqrt L$, $b=\alpha L/4$, $p=1+\alpha$, $U=p^2$. In the shortfall coordinates $w=m-1$, $s=w-\alpha(k-1/2)$, $y=Rs=bAv$ and $x=(X-k)/R=A(r+v)$, up to the horizontal correction $O(R^{-2})$ in that proof. The last candidate has bounded $x,y$ and any limit satisfies $r,v\ge0$. Its available square is
```math
D=w^2-\alpha^2(k-1/2)^2-23/2
 =2\alpha R bA v+O(1)=\sqrt L\,R\,v+O(1).
```

On compact subsets of the interior of the first-point region the candidate is the true last row, and $`\ell_*`$ is 1 or 2 by the strict interior cost test. Hence $N=\sqrt D/2+O(1)$ and $G=D/4+O(1)$. The logarithmic equidistribution of the translated lattices proved there now gives the asserted law. The boundary has area zero.

For individual sequences at the boundary we still have $N\le\sqrt D/2+O(1)$ and $G\le D/4+O(1)$. To bound $v$, use the basis vector $B=(-g,d)$ of the shortfall proof with $`g>0`$, $`d>g`$ and $d\le2+\alpha$. At a phase with $g=0$ use the left-hand limiting basis at that phase, identifying $U$ with $1$. Explicitly, if $D_b$ denotes the other basis vector, use $B-D_b=(-2,p)$ at $z=p$ and $3B-D_b=(-2\alpha,2+\alpha)$ at $z=1$. If a limiting $v$ exceeded $2+\alpha$, subtracting this vector would give a point strictly inside the positive quadrant with smaller coordinate sum. By the strict interior test this would yield a later failure, impossible. This deals also with $r=0$.

Conversely, every $`0<v<2+\alpha`$ occurs in the interior for some open set of phases and translations, in the sense of every neighborhood. Indeed $d$ tends to $2+\alpha$ as $z\uparrow U$ and the width $a-g$ in that region remains positive for $`z<U`$. The logarithmic law therefore supplies subsequences approaching each such value. Taking closures and using $L(2+\alpha)/4=2+\alpha/2$ proves both sharp ranges.

## 5. Joint limits, including rare truncations

The joint limiting **distribution** is supported on a parabola. The joint set of **limit points** fills the region
```math
\boxed{0\le x_1\le M_*,\qquad x_1^2\le x_2\le x_1(2M_*-x_1).}
```

Indeed put $s_0=c^{1/4}\sqrt D/2$ and $`t_0=c^{1/4}\ell_*/2`$. Uniformly on the last row,
```math
x_1=s_0-t_0+o(1),\qquad x_2=s_0^2-t_0^2+o(1).
```
All limits have $`0\le t_0\le s_0\le M_*`$, proving containment. For the reverse inclusion, choose an interior sequence from Section 4 with $s_0$ tending to any prescribed number in $`(0,M_*)`$ and $`\ell_*\in\{1,2\}`$. Fix $k$ at each term and increase the shift towards $L/k$. The ratio of new to old shifts tends to one since $ck\to L$. Each admissible price $(m-\ell)Q/2+\ell/Q$ increases strictly, because $\ell=O(k^{1/4})$ and $m$ has order $k$. They remain strictly ordered and by the uniform bound all must reach $k+1$ by $c=L/k$. Thus $`\ell_*`$ runs through every permitted parity choice before the last jump vanishes. By [monotonicity of the stabilization index](sharp/monotone-start.md), no later row becomes exceptional again. While a jump remains this is still the last row. Selecting a parity choice realizes any limit of $t_0$ from zero to the prescribed limit of $s_0$. Closure gives the boundary.

### A simpler description of the typical law

The vertical coordinate $v$ has the distribution of a product of four independent variables. Take a fair choice between $1$ and $\alpha$, a logarithmically uniform number on $`[1/p,1]`$, a number of density $s/p$ on $`[1,p]`$, and a uniform number on $`[0,1]`$.

To verify this, split the phase as $z=s$ or $ps$ with $`1\le s<p`$. In the two cases respectively let $(\rho,\kappa)=(1,\alpha/p),(\alpha,1/p)$. The [two rectangles](sharp/shortfall-moments.md) have $d=\rho s$, $h=d-e=\kappa s$, $g=\rho(s-1/s)$ and $a-g=\kappa(p^2/s-s)$. For $`t>0`$, integrating the powers of the height gives
```math
\mathbb E[v^t]=\sum_{\rho,\kappa}\int_1^p
\frac{g h^{t+1}+(a-g)d^{t+1}}{2\alpha(t+1)\log U}\frac{ds}{s}
=\frac{(1+\alpha^t)(1-p^{-t})(p^{t+2}-1)}
{p\log U\cdot t(t+1)(t+2)}.
```
This is the product of the four moment formulas. Equality of all moments on a compact interval determines the distribution by polynomial approximation.
