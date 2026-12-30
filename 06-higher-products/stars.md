# When a complete star loses and wins again

[Higher products](README.md) · [The probability theorem](probability.md) · [Original overview in Chinese](zh/discovery.md)

Start with $`n`$ ones and form every product of $`r=n-k`$ distinct entries. Each product earns one point. Now decrease the total slightly. What happens if a few entries grow larger and all the others become slightly smaller? A product survives exactly when it contains **all** the larger entries. A different strategy makes a few entries unusually small. A product can then survive by **omitting at least one** of them.

The two strategies exchange the lead once in the limiting probability problem. With integer numbers of entries, the first strategy can take the lead back. For $`k=2`$ this happens for about $`29.12\%`$ of large integers $`n`$. The return can last two layers starting at $`k=6`$. A return after two consecutive losses becomes possible at $`k=8`$. From $`k=10`$ onward these last two events have exactly the same limiting frequency.

## 1. What counts as a layer

Take integers $`n>k\ge2`$ and $`r=n-k\ge2`$. For a finite list of nonnegative reals write

```math
 F_r(t)=\max_{\sum_i x_i\le t}
    \sum_{|I|=r}\left\lfloor\prod_{i\in I}x_i\right\rfloor,
 \qquad F_r(t-)=\max_{u<t}F_r(u).
```

The length of the list is unrestricted. Let $`g_r(d)`$ be the minimum total needed to score at least $`d`$. For $`0\le h<r`$ put

```math
 B=\binom nk,\qquad D_h=\binom{n-h}k,\qquad
 T_h=r\left(\frac{n-h}{r-h}\right)^{(r-h)/r}.
```

A **complete $`h`$-star** (also called a full star) has $`n`$ designated entries, including $`h`$ centers. Every $`r`$-set among them that contains all the centers scores one point. Every other set scores zero, including sets using any extra entries. Equivalently the successful omitted $`k`$-sets form a complete hypergraph on the $`n-h`$ ordinary entries. This gives the score $`D_h`$.

**Minimum cost.** Let $`z`$ be the geometric mean of the centers for $`h\ge1`$. Average the logarithmic product constraints over all choices of $`r-h`$ ordinary entries. Their geometric mean must be at least $`z^{-h/(r-h)}`$. Applying the arithmetic–geometric mean inequality within each group gives

```math
 \sum_i x_i\ge hz+(n-h)z^{-h/(r-h)}\ge T_h.
```

The minimum is attained by taking $`h`$ copies of $`a^{r-h}`$ and $`n-h`$ copies of $`a^{-h}`$, where $`a=((n-h)/(r-h))^{1/r}`$. Each prescribed product is exactly one. Missing a center reduces it by a factor $`a^{-r}`$. Equality determines the list up to permutation and zero entries. For $`h=0`$ the all-ones list gives $`T_0=n`$.

The costs decrease strictly with $`h`$. For $`1\le h<r`$, layer $`h`$ is the interval $`[T_h,T_{h-1})`$, tested at its **open upper end**. At the excluded endpoint the preceding star already scores more. Use the letters

- **S** if $`F_r(T_{h-1}-)=D_h`$, including a possible tie,
- **N** if $`F_r(T_{h-1}-)>D_h`$.

Let $`h_0`$ be the first N and $`h_1`$ the first layer where a family other than a complete $`h`$-star scores at least $`D_h`$ under the same strict budget. Then $`h_1\le h_0`$. The distinction is real. For $`k=2`$ the difference is one or two for infinitely many $`n`$ in each case, by the [exact pair comparison, §8](zh/proofs/star_pair_second.md).

An S gives a plateau of value $`D_h`$ throughout the layer. Before $`h_1`$, the cost calculation also gives

```math
 g_r(D_h)=T_h,\qquad g_r(D_h+1)=T_{h-1}.
```

The [first plateau theorem, §1](zh/proofs/left_gap.md) gives $`n-T_1\sim(k/n)^2/2`$ when $`k=o(n)`$. The [initial layers theorem, §§1–3](zh/proofs/star_scale.md) proves the full star conclusion whenever $`hk/n`$ is below an absolute positive constant.

## 2. From arbitrary lists to independent draws

Fix $`k\ge2`$ and let $`n\to\infty`$. Use the budget $`t=n-kC/(2n)`$. Define

```math
 \begin{aligned}
 M(C)&=\frac{2}{2+C+\sqrt{C^2+4C(1-1/k)}},&
 v(C)&=\frac{k}{k+C},\\
 P_k(C)&=\max\left\{v(C)^k,\ 1-(1-M(C)/k)^k\right\}.
 \end{aligned}
```

**Transition theorem.** Uniformly for $`C`$ in any fixed compact subinterval of $`(0,\infty)`$,

```math
 \frac{F_r(t)}B=P_k(C)+O_k(n^{-1}),\qquad
 \frac{F_r(t-)}B=P_k(C)+O_k(n^{-1}).
 \tag{1}
```

The constants may depend on the chosen interval. Here is the reduction in [the fixed omission theorem, §§2–4](zh/proofs/star_fixed.md).

### The quadratic probability problem

Here $`M(C)=a_k(C)`$ in the notation of the [IID tail theorem](probability.md). That theorem identifies $`P_k(C)`$ as the largest probability that the sum of $`k`$ independent copies of a centered variable of variance one reaches $`\sqrt{kC}`$. Its equivalent form for nonnegative weights is

```math
 \max_{\mathbb E W^2\le v,\ W\ge0}
   \Pr(W_1+\cdots+W_k\ge k)=P_k(k(1/v-1)),
 \qquad 0<v<1.
 \tag{2}
```

Indeed, write $`\mu=\mathbb EW`$ and $`v'=\mathbb EW^2`$. A constant variable cannot succeed. Otherwise the standardized parameter satisfies

```math
 \frac{k(1-\mu)^2}{v'-\mu^2}
 = k(1/v'-1)+\frac{k(\mu-v')^2}{v'(v'-\mu^2)}
 \ge k(1/v-1).
```

Monotonicity proves the upper bound. Set $`C=k(1/v-1)`$, $`T=1/M(C)-1`$ and $`\lambda=M(C)/k`$. For the first branch use the values zero and one with probability $`v`$ of one. For the second use

```math
 L=\frac{k-1}{k+T-1},\qquad H=k-(k-1)L,\qquad
 \Pr(W=H)=\lambda,\quad \Pr(W=L)=1-\lambda .
```

Both laws have $`\mathbb EW=\mathbb EW^2=v`$. The first needs all ones. In the second a single high weight suffices, with equality at $`H+(k-1)L=k`$.

### Why there are exactly $`n`$ relevant coordinates

For fixed $`\epsilon>0`$, a list of total less than $`n`$ scoring at least $`\epsilon B`$ eventually has exactly $`n`$ entries at least $`1/2`$. Every other entry is absent from every scoring product. On the retained list put $`u_i=\log x_i`$ and $`U=\sum_i u_i`$. Then

```math
 U<0,\qquad |U|+\sum_i u_i^2=O_{k,\epsilon}(1/n).
```

This is the [dimension reduction lemma, §4.1](zh/proofs/star_scale.md). Its proof bounds the loss $`\sum(x_i-1-\log x_i)`$ on the retained entries by $`o(1)`$ using sampling without replacement. Fewer than $`n`$ entries would give $`o(B)`$ points by the elementary symmetric mean bound. More than $`n`$ would force a positive lower bound on the loss by the [relative entropy inequality, §6](zh/proofs/one_gaps.md). A one-sided variance estimate gives the displayed rate. In particular the logarithm of any retained product is at most $`U+\sqrt{k\sum u_i^2}=o(1)`$. All positive scores are one.

### A change of variables that preserves the cutoff

Minimize the total $`t_0`$ on these $`n`$ entries while preserving all successful products. Every entry participates in some success since otherwise the score would be at most $`kB/n`$. This bounds every entry away from zero for each fixed $`n`$ and ensures existence. At the minimum put

```math
 b_i=u_i-U/k,\qquad Y=\sum b_i=-rU/k,\qquad
 a=\log\left(\frac{\sum e^{b_i}}r\right).
```

We have $`0<a=O_k(1/n)`$. The inverse is $`x_i=e^{b_i-Y/r}`$, and a successful omitted set $`K`$ requires $`\sum_{i\in K}b_i\le0`$. The derivative of the log total with respect to $`b_i`$ is $`(e^{b_i-a}-1)/r`$. Decreasing any coordinate is feasible, so $`b_i\le a`$. If $`b_i<-(k-1)a`$, every constraint involving it is slack and increasing it lowers the cost. Consequently

```math
 w_i=1-b_i/a\in[0,k],\qquad
 K\text{ succeeds}\ \Longleftrightarrow\ \sum_{i\in K}w_i\ge k,
 \qquad \sum_i e^{-aw_i}=r.
```

A larger omitted weight therefore corresponds to a smaller original entry. Introduce the exact cost

```math
 L_a(w)=\frac{e^{-aw}-1+aw}{e^{-a}-1+a},
 \qquad Q=\sum_i L_a(w_i).
```

On $`[0,k]`$ we have $`L_a(w)=w^2(1+O_k(1/n))`$, with equality to $`w^2`$ at zero and one. A positive proportion of successes forces $`Q\gg n`$ by averaging and Cauchy–Schwarz. Substitution and minimization over $`a`$ at fixed $`Q`$ give

```math
 r\log(t_0/r)=k-ka+Q(e^{-a}-1+a)
 \ge (Q-k)\log\frac{Q}{Q-k}.
 \tag{3}
```

The right side increases with $`Q`$. Extending the cost formula to real indices, we get $`t_0\ge T_{n-Q}`$. In particular

```math
 t_0<T_{h-1}\quad\Longrightarrow\quad Q<n-h+1 .
 \tag{4}
```

That single unit of slack will matter for equality.

### Finishing the proof of (1)

For $`D`$ comparable to $`n`$,

```math
 n-T_{n-D}=\frac{k^2}{2n}\left(\frac nD-1\right)+O_k(n^{-2}).
```

Thus the empirical law of the weights has second moment at most $`v(C)+O_k(1/n)`$. Independent draws from the list repeat an index with probability at most $`\binom k2/n`$. Conditional on no repetition they give a uniform omitted set. Equation (2) and local Lipschitz continuity now give the upper bound.

For the lower bound take a maximizing law from (2) at $`C'=C+c/n`$ with a sufficiently large fixed $`c`$. Round down its expected number of high weights among $`n`$ entries. With $`v=v(C')`$ both $`\sum w_i`$ and $`\sum w_i^2`$ equal $`nv+O_k(1)`$. Set $`a=k/(nv)`$, $`b_i=a(1-w_i)`$ and use the inverse above. The logarithm of each complementary product is exactly $`a(\sum_{i\in K}w_i-k)`$, preserving every equality at the threshold. Expanding the total $`t'`$ gives

```math
 r\log(t'/r)=k-\frac{k^2}{2nv}+O_k(n^{-2}),\qquad
 n-t'=\frac{kC'}{2n}+O_k(n^{-2}).
```

Choosing $`c`$ large ensures $`t'<t`$. Rounding, conditioning on distinct indices and changing $`C`$ cost only $`O_k(1/n)`$ in probability. This construction also supplies the fixed positive score fraction required in the dimension reduction.

## 3. The last exact stars and their competitors

Write $`C_k`$ for the unique positive crossing of the two probabilities in (1), and put

```math
 q=\frac{k}{k+C_k},\qquad y_k=1-q .
```

At $`T_{h-1}-`$ the budget expansion gives $`C=k((1-h/n)^{-1}-1)+O_k(1/n)`$ when $`h/n`$ stays away from one. The crossing therefore predicts $`h\approx ny_k`$. The error in (1) is of the same order as an entire layer, so a separate argument is needed to prove exact optimality.

**Rigidity before the crossing.** For fixed $`k`$, if $`ny_k-h\to+\infty`$, every list scoring at least $`D_h`$ below $`T_{h-1}`$ eventually gives a complete $`h`$-star. If $`h-ny_k\to+\infty`$ and $`h/n`$ stays away from one, the star eventually loses strictly. The latter follows from (1) because the slopes at the crossing are distinct.

For the first assertion put $`D=n-h`$. The [stability estimate (2)](zh/proofs/iid_uniform.md) applied as in [the fixed omission proof, §4](zh/proofs/star_fixed.md) gives

```math
 \sum_i\operatorname{dist}(w_i,\{0,1\})^2=O_k(1),
 \qquad n^{-1}\sum_i w_i=D/n+o(1).
```

The second probability branch is excluded because its deficit times $`n`$ tends to infinity. The [finite clique lemma, §5](zh/proofs/star_fixed.md) combines this estimate with (4) and at least $`\binom Dk`$ successful sets. Its key count groups weights in $`[1-\delta,2-\delta)`$ into a core, with $`\delta=1/(100k^3)`$. A tangent bound for $`L_a`$ at one and a count of sets using outliers rule out weights at least $`2-\delta`$ and leave a core of size $`D`$ or $`D+1`$.

For size $`D`$, only $`O_k(n^{k-2})`$ core sets can fail. A success using a low weight would cost at least $`k+\delta^2/2`$ on that set by strict convexity. The remaining core costs at least its size minus $`o(1)`$ by averaging. Together these exceed $`D+1`$. For size $`D+1`$, no success uses a low weight, and the core has mean strictly below one. The proof in §5.2 shows that the failing sets are exactly those containing a single vertex of maximum deficit $`1-w_i`$. Deleting it again leaves a complete hypergraph on $`D`$ vertices. Taking complements proves rigidity, since minimizing the total preserved all original successes.

### The second family at integer precision

Consider $`m`$ small centers, $`j`$ large centers and $`N=n-m-j`$ ordinary entries. Require success whenever the omitted set consists of one small center and $`k-1`$ ordinary entries. Under uniform sampling of these prescribed sets the omission probabilities are $`1/m,0,(k-1)/N`$ in the three groups. The minimum cost is

```math
 Q_{m,j}=r\left(\frac m{m-1}\right)^{(m-1)/r}
           \left(\frac N{N-k+1}\right)^{(N-k+1)/r},
 \qquad Q_m=Q_{m,0}.
```

Indeed, average the log constraints and apply weighted arithmetic–geometric mean with weights proportional to the inclusion probabilities. Equality takes each entry to $`Q_{m,j}/r`$ times its inclusion probability. With $`j=0`$ near the crossing, the successes are precisely the omitted sets hitting a small center. Write $`A_m=B-D_m`$ for their number.

For the strict budget $`t=T_{h-1}`$ near the crossing choose $`m`$ near $`n\lambda`$ and the smallest feasible $`j_*`$ by

```math
 Q_{m-1}<t\le Q_m,\qquad j_*=\min\{j\ge0:Q_{m,j}<t\}.
```

From here on evaluate $`M,T,\lambda,L,H`$ at $`C_k`$. Put $`s=1-\lambda`$, $`R=H/L=s/((k-1)\lambda)`$ and $`J_n=\binom{n-m}{k-1}`$. For bounded $`h-ny_k`$ we have $`m-n\lambda=O_k(1)`$ and $`j_*=O_k(1)`$. The best score $`\Omega_h`$ in the two competitor tables satisfies

```math
 \begin{aligned}
 F_r(t-)&=\max\{D_h,\Omega_h\},\\
 \Omega_h&=A_m-J_n\min(1,j_*/R)+O_k(n^{k-2}).
 \end{aligned}
 \tag{5}
```

Using $`m-1`$ small centers costs exactly $`J_n`$ points relative to $`A_m`$. Keeping $`m`$ costs, to first order, the sets containing one small and one large center, about $`mj_*\binom N{k-2}`$. Dividing by $`J_n`$ gives $`j_*/R+O_k(1/n)`$.

The upper bound is the structural part of the [finite comparison, §§3–7](zh/proofs/star_fixed_second.md). At a cost minimum the gradient is a nonnegative combination of the normals of tight product constraints. Normalizing yields a distribution on tight omitted sets with inclusion probabilities $`1-e^{-aw_i}`$. Equation (18) there uses these marginals to show that all but boundedly many entries have exactly two weights. The count and cost inequalities (19)–(20) then leave the two choices $`(m-1,0)`$ and $`(m,j_*)`$.

For fixed $`k`$ the [tables in §§2 and 7.3](zh/proofs/star_fixed_second.md) retain even the corrections of order $`n^{k-2}`$ and smaller. They decide ties for all sufficiently large $`n`$, without an explicit universal starting value. For $`k=2`$ the [graph formulas in §§1–2 and 6](zh/proofs/star_pair_second.md) reduce the comparison near the crossing to rational numbers and quadratic radicals after taking powers.

## 4. Two fractional parts govern the comparison

The following calculation keeps the integer offsets of **both** center counts. Set $`x=h-ny_k`$, $`z=m-n\lambda`$ and define

```math
 \begin{gathered}
 \zeta=1/k,\quad D=s/q=1+\zeta(T-1),\quad X=D^{k-1},\quad
 G=R^2-1,\quad J=\lfloor R\rfloor,\\
 b=L^{-2},\qquad e=\frac{T^2}{3(1-\zeta)},\qquad
 Y=\frac{(k-1)\lambda}{2},\qquad
 A=1-Xb/G>0,\\
 H_0=\frac{(k-1)y_k}{2}+X\left(\frac{b+e}G+Y\right).
 \end{gathered}
```

Write $`[v]_G=v-G\lfloor v/G\rfloor`$. The phase and the comparison function are

```math
 \begin{aligned}
 u&=[b(x-1)-e-Gn\lambda]_G,\\
 \mathcal H(u)&=H_0+Xu/G-X\min\left(1,\frac{\lfloor u\rfloor+1}R\right),
 \qquad 0\le u<G,\\
 S_h&=Ax+\mathcal H(u).
 \end{aligned}
 \tag{6}
```

Away from the jumps and zero, the sign of $`S_h`$ gives the eventual outcome. Positive means N, negative means that only a complete star can be optimal. Here “away” means a fixed positive separation along the sequence considered.

**Derivation.** With $`\alpha=(k-1)/s`$ the [cost expansions (29)–(30)](zh/proofs/star_fixed_second.md) give

```math
 \delta_n=\frac{2n^2}{\alpha^2}r\log\frac{Q_m}{T_{h-1}}
 =b(x-1)-e+Gz+O_k(n^{-1}).
```

Up to $`O_k(n^{-1})`$, this lies in both $`[0,G]`$ and $`[j_*-1,j_*]`$. The term $`-e`$ comes from the cubic terms of the log costs. Reducing modulo $`G`$ eliminates the integer $`m`$. Away from the jumps the penalty in (5) is exactly the minimum in (6). Also

```math
 \begin{aligned}
 D_h/B&=q^k-\frac{kq^{k-1}}n\left(x+\frac{(k-1)y_k}{2}\right)+O_k(n^{-2}),\\
 A_m/B&=1-s^k+\frac{ks^{k-1}}n(z+Y)+O_k(n^{-2}).
 \end{aligned}
```

Since $`q^k=1-s^k`$, eliminating $`z`$ yields $`(\Omega_h-D_h)/(kBq^{k-1}/n)=S_h+O_k(1/n)`$ off the jumps. At a discontinuity either one-sided limit may be needed. The exact prices decide the outcome there.

**Example with two omissions.** Here $`C_2\simeq1.64206248`$, $`y_2\simeq0.45086060`$ and $`\lambda\simeq0.16426923`$. Take a sequence with $`(\{ny_2\},\{n\lambda\})\to(0.4,0.2)`$. Such sequences exist by the independence result below. For $`h=\lfloor ny_2\rfloor+i`$, substitution in (6) gives the following limiting values.

| Offset $`i`$ | Phase $`u`$ | Comparison $`S_h`$ | Winner |
|---|---|---|---|
| $`-2`$ | 10.506 | −0.832 | S |
| $`-1`$ | 19.770 | +0.168 | N |
| $`0`$ | 4.152 | −0.328 | S |
| $`1`$ | 13.416 | +0.646 | N |

All four signs persist in a neighborhood of the indicated phases. The star loses, returns for one layer and loses again.

## 5. Four possible first layers and at most one return

**Return theorem.** Along every sequence $`n\to\infty`$ with $`2\le k=o(n)`$, eventually

```math
 h_0,h_1\in\lfloor ny_k\rfloor+\{-2,-1,0,1\}.
 \tag{7}
```

Every layer $`h_1+3\le h<r`$ is N. For $`2\le k\le5`$ this already holds from $`h_1+2`$. Thus the only possible returns, written from the first N through the first permanent N, are **NSN**, **NNSN** and **NSSN**.

**Proof of the local bound.** Extend $`\mathcal H`$ periodically with period $`G`$. It rises with slope $`X/G`$ between jumps. Place mass $`X/R`$ at each of $`0,1,\ldots,J-1`$ and mass $`X(1-J/R)`$ at $`J`$, repeating every period. Call this measure $`\nu`$. The masses are precisely the downward jumps and total $`X`$ per period. Each layer advances $`u`$ by $`b`$. Since $`A+Xb/G=1`$,

```math
 S_{h-j}-S_h=\nu((u-jb,u])-j.
 \tag{8}
```

For $`k\ge3`$, $`3b<G`$ and $`X<3`$, so three steps gain at least $`3-X>0`$. For $`k\le5`$, $`2b<G`$ and $`X<2`$, so two steps suffice. When $`k=2`$ three steps span more than a period, but the excess covers at most three more jumps. The [pair estimate (22)](zh/proofs/star_pair_second.md) gives a strictly positive gain in this case too. These bounds still hold when both end jumps are counted against the gain.

To control the first loss, define

```math
 d_j(u)=(\nu((u-jb,u])-j)_+,\qquad
 \widehat{\mathcal H}(u)=\mathcal H(u)+\max(d_1(u),d_2(u)).
```

By (8), $`Ax+\widehat{\mathcal H}(u)`$ is the largest of the current and previous two comparisons. Looking back this far suffices. Indeed the [uniform bounds in §§3–4 and 8](zh/proofs/star_return.md) exclude a tie at $`x<-2.62`$ and give a strict N at $`x\ge1.38`$ within the bounded window. Hence every step four or more layers after a tie is already covered. The three-step gain closes the gap.

More precisely, taking the one-sided extremes between jumps gives for $`j=0,1`$

```math
 -2.6139347368\ldots-o(1)\le h_j-ny_k
 \le 0.9946007333\ldots+o(1).
```

The lower bound uses $`\sup\widehat{\mathcal H}/A`$, and the upper bound uses $`1-\inf\widehat{\mathcal H}/A`$ by testing the layer immediately before the first loss. The [rational bounds in §8](zh/proofs/star_return.md) verify the extremes at the jumps and their translates by $`b,2b`$. They treat $`2\le k\le31`$ individually and bound the tail by differentiation in $`1/k`$. Rounding gives (7).

**Beyond the bounded window.** The fixed-$`k`$ rigidity theorem controls the approach to the crossing. For $`k\to\infty`$, $`\beta=k/n\to0`$, the [transition for growing omissions, §§1–3](zh/proofs/dense_edge.md) and the [transfer theorem, §§3–8](zh/proofs/star_transfer.md) give $`\beta h_j\to C_*=1.22596900235\ldots`$. The limiting probabilities in this regime are $`e^{-C}`$ and $`1-e^{-M_* (C)}`$, where $`M_* (C)\in(0,1)`$ solves $`(1-M_* (C))^2=C M_* (C)`$. Their unique positive crossing is $`C_*`$ by the [infinitely divisible tail theorem, §7](zh/proofs/id_variation.md). The [second-order estimates (19)–(22)](zh/proofs/star_secondary.md) recover bounded offsets and the same sign test with limiting coefficients. One must keep the exact phases $`ny_k,n\lambda`$ before reducing modulo a period. The fixed-$`k`$ collision estimate need not tend to zero here.

For completeness, when $`x\to+\infty`$ the [outer estimates in §3](zh/proofs/star_return.md) handle even layers very close to $`r`$. Put $`l=n-h`$. If $`l/k`$ stays bounded, enough unit entries fit below $`T_{h-1}`$ to beat $`D_h`$. For example, with fixed $`k,l`$, $`T_{h-1}-r\ge2\log(1+k/2)>1`$, and $`r+1`$ ones score $`r+1`$ against bounded $`D_h`$. In the remaining far range $`l/k\to\infty`$ with $`l/n\to0`$ for fixed $`k`$, or $`\beta h\to\infty`$ for growing $`k`$, write $`\Delta=r\log(n/T_{h-1})\sim k^2h/(2nl)`$. If $`\Delta\to0`$, taking $`\lfloor1/(4\Delta)\rfloor`$ small centers beats the star. If $`\Delta`$ stays bounded below, $`\lceil T_{h-1}\rceil-1`$ ones suffice. These comparisons extend the no-return conclusion through the final layer.

## 6. Frequencies and the three changes at 6, 8 and 10

Fix $`k`$ and choose $`n`$ uniformly in any interval of consecutive positive integers whose length tends to infinity. By [the arithmetic independence theorem, §7](zh/proofs/quadratic_edges.md), $`1,y_k,\lambda`$ are linearly independent over the rationals. Consequently $`(\{ny_k\},\{n\lambda\})`$ becomes uniform on the unit square. Indeed every nonconstant Fourier mode averages to zero by summing a geometric progression, uniformly in the starting integer. For each fixed integer offset the jumps and zero comparisons occupy sets of area zero. Ties therefore have limiting frequency zero.

For a periodic function let $`\langle f\rangle=G^{-1}\int_0^G f(u)\,du`$. Denote the three return frequencies in the order NSN, NNSN, NSSN by $`p_1,p_2,p_3`$ and their sum by $`p`$. Then

```math
 p=\frac{\langle d_1\rangle}{A},\qquad
 p_2=\frac{\langle\min(d_1,d_2)\rangle}{A},\qquad
 p_3=\frac{\langle(d_2-d_1)_+\rangle}{A},\qquad
 p_1=p-p_2-p_3 .
 \tag{9}
```

**Proof.** A return has exactly one adjacent N-to-S change. At its S layer put $`v=Ax+\mathcal H(u)`$. Equation (8) says exactly $`-d_1(u)<v<0`$ off the boundaries. Summing over integer offsets $`i`$ makes $`x=i-\{ny_k\}`$ range over consecutive intervals covering the line. Conditional on $`x`$, the phase $`u`$ is uniform. Integrating the interval length with $`dv=A\,dx`$ proves the first formula. Requiring both preceding layers to be N gives length $`\min(d_1,d_2)`$. Requiring S immediately before and N two layers before gives $`(d_2-d_1)_+`$, now counting the last S of NSSN.

The same argument gives the first-loss distribution from [§4, equation (6)](zh/proofs/star_return.md). For independent uniforms $`U`$ on $`[0,1]`$ and $`V`$ on $`[0,G]`$,

```math
 h_j-ny_k\ \Longrightarrow\ U-\widehat{\mathcal H}(V)/A,\qquad j=0,1.
```

Indeed the last integer layer at offset at most $`t`$ has actual offset $`t-\{t+ny_k\}`$. Test that layer and its two predecessors. Each of the four integer offsets in (7) has positive frequency.

### Counting the jumps

For $`k\le5`$, $`X<2`$ gives $`d_2=0`$. For $`k\ge6`$ put

```math
 Z=X/R,\qquad W=X\min(1,3/R),\qquad E=(W-2)_+,\qquad K=G-Xb=GA.
```

Here $`1<b<2`$ and $`J`$ is two or three. A single step can collect mass greater than one only by covering the pair $`0,1`$ or $`1,2`$. The masses are $`2Z`$ and $`W-Z`$, each collected on an interval of length $`b-1`$. Two steps need at least three points to exceed mass two. The first three points have mass $`W`$, and all four, when present, have mass $`X`$. Substitution in (9) gives

```math
 \begin{aligned}
 Kp&=(b-1)(Z+W-2),\\
 Kp_2&=(b-1)E,\\
 Kp_3&=
 \begin{cases}
 (2-b)E+(2b-3)(X-2),&6\le k\le9,\\
 (b-1)E,&k\ge10 .
 \end{cases}
 \end{aligned}
```

The [interval counts and sign checks, §§6 and 8](zh/proofs/star_return.md) explain all three transitions.

- At **6** the total mass $`X`$ first exceeds two. Two steps can collect all four points, allowing NSSN.
- At **8** the first three points alone have $`W>2`$. This permits NNSN as well.
- At **10** the two-step length $`2b`$ drops below three. The interval $`2<u<2b`$ splits at $`1+b`$ into equal halves. On one half $`d_1\ge d_2`$, on the other $`d_1=0`$. This proves $`p_2=p_3`$ exactly.

The entries below are percentages rounded independently.

| $`k`$ | NSN | NNSN | NSSN | Any return |
|---|---|---|---|---|
| 2 | 29.1246 | 0 | 0 | 29.1246 |
| 3 | 17.8595 | 0 | 0 | 17.8595 |
| 4 | 11.2829 | 0 | 0 | 11.2829 |
| 5 | 8.3981 | 0 | 0 | 8.3981 |
| 6 | 6.5221 | 0 | 0.7924 | 7.3145 |
| 7 | 6.6787 | 0 | 0.8584 | 7.5371 |
| 8 | 6.6403 | 0.1106 | 0.6627 | 7.4137 |
| 9 | 5.8369 | 0.5903 | 0.7228 | 7.1500 |
| 10 | 5.0720 | 0.8817 | 0.8817 | 6.8353 |
| 20 | 1.9024 | 1.1918 | 1.1918 | 4.2860 |
| 100 | 0.3400 | 0.2988 | 0.2988 | 0.9377 |

The increase from six to seven is the only exception to strict decrease. Taking the frequency limit first for each $`k`$ and then letting $`k`$ grow gives

```math
 p=\frac{0.9578657193\ldots}{k}+O(k^{-2}),\qquad
 p_2=p_3=\frac{0.3137933335\ldots}{k}+O(k^{-2}).
```

In fact $`b-1=2T_*/k+O(k^{-2})`$, where $`T_*=\lim T`$. A step approaches the distance between adjacent jumps, so the intervals on which one step catches two jumps shrink to zero. For simultaneous growth the [sampling theorem in §7](zh/proofs/star_return.md) gives a separate condition. If the starting integer divided by $`k`$ tends to infinity, the limiting first-loss distribution is recovered exactly when the interval length divided by $`k`$ tends to infinity. Under this condition the probability of a return tends to zero.

## 7. The next integer threshold

The preceding analysis uses a window in which all successful products earn one point. The [fixed-window theorem, §§1–5 and 8](zh/proofs/fixed_window.md) shows how the next threshold changes the answer. For fixed $`k`$, set $`t=2^{1/r}(n-kC/(2n))`$. Then, uniformly on compact positive $`C`$-intervals,

```math
 \frac{F_r(t)}B=1+P_k(C)+O_k(n^{-1}).
```

The same estimate holds with a strict budget. Scaling the first-window construction by $`2^{1/r}`$ keeps one point on every product of the retained list and earns a second whenever the original product reached one. The upper bound compares this option with the [two adjustable thresholds](probability.md). For $`C>0`$ the guaranteed first point gives a strictly larger limit.
