# How a power moment controls the upper tail of an i.i.d. sum

[Higher products](README.md) · [The centered problem](probability.md) · [Chinese overview](zh/discovery.md)

A sample of $`k`$ nonnegative observations must reach a total of $`k`$. One strategy gives each observation a chance to contribute exactly one. Every draw must then succeed. A second strategy pays for a small contribution on every draw and counts on one large contribution to make up the difference. Could a law designed to require exactly two or three large contributions do better? Could a law with many support points improve on both strategies?

No intermediate hit count can improve on the two strategies for any power moment considered here. For arbitrary support, the question remains open in part of the range between the first and second moments.

## 1. The two laws and the scope of the bound

Let $`k\ge2`$ be an integer, $`1\le p\lt\infty`$ and $`0\lt v\lt1`$. For independent copies of a common nonnegative random variable $`W`$, put

```math
M_{k,p}(v)=\max_{\mathbb E W^p\le v}
  \Pr\left(\sum_{i=1}^k W_i\ge k\right).
```

Write $`M^{(2)}_{k,p}`$ for the maximum over laws supported on at most two points. The **clique** law is $`(1-v)\delta_0+v\delta_1`$. Its success probability is $`P_-=v^k`$.

For the **one-hit** law, first suppose $`p\gt1`$ and put $`q=p-1`$ and $`\alpha=1/q`$. Choose $`0\lt r\lt1/k`$ by solving

```math
 v^{-\alpha}
 =\frac1k\left(\frac1{kr}\right)^\alpha+
  \left(1-\frac1k\right)
  \left(\frac{1-1/k}{1-r}\right)^\alpha .
 \tag{1}
```

The law assigns probabilities $`1-r,r`$ to the respective values

```math
 \ell=\left(\frac{v(1-1/k)}{1-r}\right)^\alpha,\qquad
 H=\left(\frac{v}{kr}\right)^\alpha .
```

Indeed $`H+(k-1)\ell=k`$ and $`\mathbb E W^p=\mathbb E W^q=v`$. For $`p=1`$ use $`r=v/k`$, $`\ell=0`$ and $`H=k`$. In both cases the success probability is $`P_+=1-(1-r)^k`$.

**Theorem 1 (two support points).** For the entire parameter range above,

```math
 M^{(2)}_{k,p}(v)=\max\{P_-,P_+\}.
 \tag{2}
```

There is exactly one crossing $`v_*(k,p)\in(0,1)`$. The one-hit law wins below it and the clique wins above it. In the restricted problem the winning law is unique off the crossing, and precisely the two displayed laws maximize at the crossing.

**Theorem 2 (arbitrary support).** There are absolute constants $`\epsilon_1,\epsilon_2\gt0`$ such that

```math
 M_{k,p}(v)=\max\{P_-,P_+\}
 \tag{3}
```

with the same equality cases in each of the following ranges.

| Sample size | Exponents | Proof |
| --- | --- | --- |
| $`k\ge2`$ | $`p=1`$ | [Chi, Sun and Wang, Theorem 1.2, preprint v2](https://arxiv.org/pdf/2610.16203v2#page=4) |
| $`k=2`$ | $`p\gt1`$ | [Pair problem, §§2–3](zh/proofs/power_pair.md) |
| $`k\ge3`$ | $`1\lt p\lt1+\epsilon_1`$ | [Near the mean, §§1–6](zh/proofs/power_near_one.md) |
| $`k\ge3`$ | $`2-\epsilon_2\le p\lt2`$ | [Variation at the crossing, §§2–5](zh/proofs/power_tail.md) |
| $`k\ge3`$ | $`p\ge2`$ | [Crossing argument, §12](zh/proofs/power_tail.md), [negative tilt](zh/proofs/power_low.md) and [small sample sizes](zh/proofs/power_high.md) |

The first row follows by taking $`X_i=W_i/k`$ and mean bound $`v/k`$ in the cited preprint. The proof near one also uses estimates from §§3–4 of that paper. The two uniform neighborhoods are existence results. In particular the numerical cutoff $`1.99`$ in one of the crossing reductions does **not** specify the lower endpoint of the neighborhood of two.

At $`p=2`$, (1) gives $`k(v^{-1}-1)=(1-kr)^2/[kr(1-r)]`$. This is the parameter $`C`$ of the [centered variance problem](probability.md). For example, at $`k=2`$ the equation reduces to $`v=4r(1-r)`$.

## 2. Why an intermediate number of hits loses

Suppose the high value occurs with probability $`s`$ and at least $`j`$ high values are needed. Put $`x=j/k`$. Since $`\mathbb E W\le v^{1/p}\lt1`$ while $`xH+(1-x)\ell\ge1`$, we have $`s\lt x`$. For $`p\gt1`$, Hölder's inequality gives the smallest possible cost

```math
 V_{k,j}(s)=
 \left[x(x/s)^\alpha+(1-x)((1-x)/(1-s))^\alpha\right]^{-1/\alpha}.
 \tag{4}
```

Equality forces $`H=(V_{k,j}x/s)^\alpha`$ and $`\ell=(V_{k,j}(1-x)/(1-s))^\alpha`$. For $`p=1`$ the cheapest choice is $`H=1/x`$ and $`\ell=0`$, of cost $`s/x`$. These choices require exactly $`j`$ hits as a minimum. For $`j=k`$ the cost is simply $`s`$.

As $`s`$ increases from zero to $`x`$, the cost increases strictly from zero to one. This proves uniqueness in (1). The binomial tail is also strictly increasing in $`s`$. At a given budget we can compare the $`k`$ tails evaluated at the corresponding solutions of $`V_{k,j}(s)=v`$.

Here is the binomial comparison used in this step. Set $`h=-k\log v`$ and let $`U_{k,j}(h)`$ be the tail $`\Pr(\operatorname{Bin}(k,s)\ge j)`$ with cost $`e^{-h/k}`$. At fixed $`h\gt0`$ and $`p`$, [the binomial comparison, §3](zh/proofs/power_binomial.md), proves two inequalities.

* For each $`d\ge1`$, $`U_{j+d,j}(h)`$ decreases strictly with $`j`$.
* For $`2\le j\le k-4`$, $`U_{k,j}(h)\lt U_{k,1}(h)`$.

The choice of $`h`$ keeps the clique probability equal to $`e^{-h}`$ across sample sizes. To see how the comparison separates the exponent from the tail, write $`s=xe^{-u}/(1-x+xe^{-u})`$. With $`j\lt k`$ define

```math
 I(u)=k[\log(1-x+xe^{-u})+xu],\qquad
 K(u)=k[\log(1-x+xe^u)-xu].
```

Then $`h=I(u)+K(\alpha u)/\alpha`$, with the second term interpreted as $`(k-j)u`$ at $`p=1`$. The mass at exactly $`j`$ hits is $`B e^{-I}`$, where $`B=\binom kj x^j(1-x)^{k-j}`$. Differentiating the tail gives $`-dU/dI=B e^{-I}/(1-e^{-u})`$. The comparison first orders the tails at equal $`I`$ by comparing the ratios of these derivatives. The second term in $`h`$ preserves the order when one returns to equal budgets on the logarithmic scale.

For $`d=k-j\in\{1,2,3\}`$ and $`j\ge2`$ the first inequality bounds the tail by $`U_{d+2,2}(h)`$. The last step in [§§4–5 of the binomial proof](zh/proofs/power_binomial.md) compares the costs at a fixed target probability $`y`$. For $`y\ge3/5`$ the clique achieves the target at a strictly larger $`h`$ than each of these three competitors can achieve, even at $`p=1`$. For smaller $`y`$ the proof finds an exponent parameter $`\alpha_0`$ at which the one-hit law beats the clique and the clique beats all three competitors. The power mean in (4) gives the clique comparison for $`\alpha\le\alpha_0`$.

For larger $`\alpha`$, compare the one-hit law and the original $`j`$-hit law at the same $`k`$. At fixed $`y`$ their binomial parameters $`s_i`$ are fixed. Put $`x_i=i/k`$, $`R_i=x_i/s_i`$ and $`B_i=(1-x_i)/(1-s_i)`$. For attainable targets the difference

```math
 x_1R_1^a+(1-x_1)B_1^a-x_jR_j^a-(1-x_j)B_j^a
```

vanishes at $`a=-1,0`$ and is positive at $`a=\alpha_0`$. This forces $`R_1\gt R_j`$. Otherwise the mean-one pair $`1/R_1,1/B_1`$ would lie inside the interval spanned by the second pair, contradicting convexity of $`z^{-\alpha_0}`$. Hence the difference is also positive for large $`a`$. Repeated application of Rolle's theorem bounds its number of real zeros by three counting multiplicity. It stays positive to the right of $`\alpha_0`$. The uniform bounds and rational checks for choosing $`\alpha_0`$ are given in the cited sections. This excludes every intermediate hit count strictly.

To locate the crossing for $`p\gt1`$, put $`T=H/\ell-1`$, $`z=(1+T)^{-q}`$ and $`g=1-(1-z)/k`$. Then $`r=z/(kg)`$, $`\ell=(1+T/k)^{-1}`$, and $`v=\ell^q/g`$ decreases as $`T`$ grows. The ratio

```math
 \frac{P_+}{P_-}=[g^k-(1-1/k)^k](1+T/k)^{qk}
```

starts below one and tends to infinity. Its logarithmic derivative has the sign of $`P_+/(kr)-(1+T/k)/(1+T)`$. The first term increases, since it is the average of $`(1-r)^i`$ for $`0\le i\lt k`$, and the second decreases. This gives exactly one crossing. At $`p=1`$, $`P_+/v`$ decreases strictly by concavity and $`P_-/v=v^{k-1}`$ increases, with the opposite order at the two ends. This completes Theorem 1.

## 3. Two draws with arbitrary support

For any $`k`$ we may cap $`W`$ at $`k`$ without losing a single success. Weak compactness and the closed success event give a maximizer. Its budget is tight, since mixing in a small mass at $`k`$ strictly improves any law with slack. Consequently every maximizer is supported on $`[0,k]`$.

Take $`k=2`$ and $`p\gt1`$. For a maximizing law let $`D=|W-1|`$ and $`\sigma=\operatorname{sgn}(W-1)`$. Replacing $`W`$ by $`1+\sigma\psi(D)`$ for a strictly increasing map of $`[0,1]`$ into itself fixing zero preserves the entire success event. When distances differ the sign at the larger distance decides. Opposite signs at equal distances give equality.

The budget must therefore be minimal under these perturbations. Varying $`\psi`$ around the identity by smooth functions supported inside $`(0,1)`$ gives the measure identity

```math
 (1+t)^{p-1}\,d\nu_+(t)=(1-t)^{p-1}\,d\nu_-(t),
```

where $`\nu_\pm`$ record distance on the two sides of one. Contracting all distances slightly now excludes mass at $`W=2`$, since the cost derivative at zero vanishes. Thus each interior distance has a conditional high probability $`x\in(0,1/2)`$ and its conditional cost is

```math
 b(x)=\min_{0\le a\le1}\{(1-x)a^p+x(2-a)^p\}
 =\frac{2^p x}{(1+(x/(1-x))^\alpha)^{1/\alpha}} .
```

Assign label zero to $`W=0`$ and label one to $`W=1`$, with $`b(1)=1`$. Let $`\lambda`$ be the law of the label. Smaller labels correspond to larger distances. The success probability is therefore the quadratic form with kernel

```math
 K(x,y)=\min(x,y)+\mathbf1_{\{x=y\}}x(1-x),\qquad
 \int b\,d\lambda=v .
```

This form is strictly convex on probability measures. On a signed difference $`\xi`$ of two such measures it equals
$`\int_0^1\xi((s,1])^2\,ds+\sum_x x(1-x)\xi(\{x\})^2`$,
which vanishes only for $`\xi=0`$. Pairing the mass below and above cost $`v`$ decomposes $`\lambda`$ into a mixture of laws on at most two labels at the same budget. Strict convexity rules out any nontrivial such mixture at a maximum.

For a fixed larger label $`y`$, let $`a`$ denote the mass on the smaller label $`x`$. Write $`G`$ for the inverse of $`b`$ on $`[0,1/2]`$ and $`F(y)=2y-y^2`$. Then

```math
 Y=ax=aG\left(b(y)-\frac{b(y)-v}{a}\right),\qquad
 P(a)=F(y)(1-a)^2+2Y-Y^2 .
```

Concavity of $`b`$ gives $`Y''\ge0`$ and $`0\le Y'\le G(b(y))`$. Hence $`P''/2\ge F(y)-G(b(y))^2\gt0`$. The maximum occurs at $`a=1`$ or $`a=1-v/b(y)`$. The former gives the one-hit law. The latter leaves mass at zero and uses label $`y`$ with probability $`v/b(y)`$.

For $`y=1`$ this is the clique. Otherwise its success probability is $`v^2F(y)/b(y)^2`$. With $`t=y/(1-y)`$, the derivative of the ratio with respect to $`t`$ has the sign of $`1+1/t-1/t^{\alpha+1}`$, strictly increasing on $`(0,1]`$. Only the endpoints can win. The lower endpoint $`y=G(v)`$ gives the one-hit law and the limit at $`1/2`$ is $`3v^2/4`$. This proves (3) and the equality classification for two draws. The [pair proof, §§2–3](zh/proofs/power_pair.md) gives the measure decomposition explicitly.

## 4. Reducing arbitrary support to one budget

Fix $`k\ge3`$ and $`p\gt1`$. For a maximizer $`\mu`$, write $`P=M_{k,p}(v)`$ and $`F(x)=\Pr(x+W_2+\cdots+W_k\ge k)`$. Two variations yield

```math
 \mathbb E W^q=\mathbb E W^p=v,\qquad
 F(x)\le P+\beta(x^p-v)\quad(x\ge0),
 \tag{5}
```

with $`0\lt\beta\le P/v`$ and equality on the whole support. Indeed $`W\mapsto(1+s(W-1))_+`$ preserves successes for positive $`s`$. Differentiating its cost at the minimum $`s=1`$ proves the moment identity. Mixing $`\mu`$ with any feasible law $`\rho`$ gives $`\int F\,d\rho\le P`$ at first order. Taking two-point mixtures with costs on opposite sides of $`v`$ supplies a common supporting slope $`\beta`$. Integration and upper semicontinuity give equality on the support.

**Crossing reduction.** If (3) holds at $`v_*=v_*(k,p)`$, then it holds at every budget and the optimizer is unique on both open sides. Extra equality cases at the crossing must still be checked separately.

For $`v\gt v_*`$ independently replace each draw by zero with probability $`1-v_*/v`$. The resulting bound $`M_{k,p}(v_*)\ge(v_*/v)^kP`$ proves the claim about the value. Differentiating the bound at an interior optimizer by mixing with a point mass gives $`\beta=P/v`$. Conditional on success each marginal then has law $`x^p\,d\mu(x)/v`$. Jensen's inequality conditional on success gives

```math
 v^k=\mathbb E\prod_i W_i^p
 \ge P\exp\left(\frac{kp}v\mathbb E[W^p\log W]\right)\ge P .
```

The last step uses $`x^p\log x\ge x^p-x^q`$ and (5), with continuous extension at zero. Equality forces support in $`\{0,1\}`$.

Below the crossing minimize $`(1-M_{k,p}(v))/(1-P_+(v))`$. This lower semicontinuous ratio tends to one at zero by $`M_{k,p}(v)\le kv`$. A strict improvement would yield an interior minimum below one. If the ratio is identically one, each interior point is a minimum. Since $`dP_+/dv=k(1-P_+)/(H^p-v)`$, the same mixture variation at a minimum permits the slope

```math
 \beta=\frac{1-P}{H^p-v}.
 \tag{6}
```

Two technical lemmas finish the argument.

* For $`1\lt p\le2`$, [the support bound, §§7–10, equation (28)](zh/proofs/power_near_one.md), gives $`(v+(1-P)/\beta)^{1/p}\le H`$ for every admissible slope whenever $`P_+\ge v^k`$. Equality forces the one-hit law. The proof retains the failures among the largest quantiles removed from the sample. Their contribution gives the correction in equation (29).
* For $`p\ge2`$, (6) puts all the support in $`[0,H]`$. [The secant comparison, §3.2](zh/proofs/power_tail.md), bounds the mean excess above threshold by truncating the highest quantiles. With $`D(x)=x^p-\ell^p-(H^p-\ell^p)(x^q-\ell^q)/(H^q-\ell^q)`$ it yields $`\mathbb E[(W-\ell)D(W)]\ge0`$. Strict convexity of $`u^{p/q}`$ makes the integrand negative on $`[0,H]`$ except at $`\ell,H`$. Again the law is forced.

Thus every interior minimum has value one and comes from the one-hit law. This proves the reduction.

## 5. Excluding further maximizers at the crossing

**Near two.** Suppose a sequence of additional maximizers exists as $`p\to2`$, allowing $`k`$ to vary. Denote the quadratic crossing budget by $`v_2`$. The support estimate and moment expansion in [§§2 and 5 of the crossing proof](zh/proofs/power_tail.md) give

```math
 \mathbb E W=v_2+o(1/k),\qquad
 \mathbb E W^2=v_2+o(1/k).
```

The [uniform stability bound for the centered problem](zh/proofs/iid_uniform.md) then couples $`W`$ to one of the current candidates $`W_*`$ with $`k\mathbb E(W-W_*)^2\to0`$ and $`k\mathbb E(W-W_*)\to0`$. The coupled sums differ by a quantity tending to zero in mean square. Candidate failures miss the threshold by a uniformly positive gap, so the two success events agree with probability tending to one. The contact identity (5) excludes even support points of vanishing mass away from the two candidate values. The local estimates in §4 of the crossing proof force exact equality.

**Near one.** For bounded $`k`$, weak limits of crossing maximizers as $`p\downarrow1`$ are classified by the mean theorem. When $`k\to\infty`$ and $`p\downarrow1`$, the crossing has $`kr\to1`$, $`v\to1`$ and $`P\to1-e^{-1}`$. The [proof near one, §§3–6](zh/proofs/power_near_one.md), separates sequences according to the size of $`A_0=(v+(1-P)/\beta)^{1/p}`$. When $`A_0\to\infty`$, reweighting the draws shows that conditional on failure the shortfall divided by $`A_0`$ tends to one in mean square. Equation (5) then separates the support into two groups near zero and one on that scale. For bounded $`A_0`$ the proof extracts mass near zero and constructs an auxiliary law with an actual atom at zero. Applying the mean estimates to a reweighted lower group eliminates the remaining case. The local estimates in §2 conclude the argument without requiring curvature bounded away from zero as $`p\downarrow1`$.

**All exponents at least two.** The key extra variation is in $`p`$ itself. Fix $`k`$. The preceding result near two and the [large exponent argument, §§6–9](zh/proofs/power_tail.md), settle both ends. If the conclusion fails in between, maximize

```math
 \frac{M_{k,p}(v_*(k,p))}{v_*(k,p)^k}
```

over the intervening compact interval. If only uniqueness fails, choose an interior crossing with an extra maximizer. Write $`v=v_*`$, $`P_*=v^k`$, $`\eta=-d\log v_*/dp`$ and $`\mathcal L=\mathbb E W^p\log W/v`$. A star on a moment denotes its one-hit value. Mix in mass $`s`$ at $`x`$ and adjust $`p`$ to stay at the crossing. Differentiating the budget gives $`p'(0)=(v-x^p)/(v(\mathcal L+\eta))`$. The derivative of the log ratio is nonpositive, so (5) holds with a specified slope. Together with the support and logarithmic moment comparisons in [§§11–12, equation (35)](zh/proofs/power_tail.md), this gives, for $`A=\max\operatorname{supp}\mu`$,

```math
 \frac{\beta v}{P}=\frac{\eta}{\eta+\mathcal L},\qquad
 0\lt\mathcal L\lt\mathcal L_*,\qquad
 H^p-A^p\ge
 \frac{v(1-P_*)}{P_*\eta}(\mathcal L_*-\mathcal L).
 \tag{7}
```

To see the role of the tilt, put $`d\nu=x^q\,d\mu/v`$ and $`V=\operatorname{Var}_\nu W`$. This law has mean one by (5). Let $`M_s=\mathbb E_\mu e^{-s(W-1)}`$ and define

```math
 R_s=\frac1v\iint_{x\gt y}(x-y)y^p
 (e^{-s(y-1)}-e^{-s(x-1)})\,d\mu(x)d\mu(y).
```

Under the law proportional to $`e^{-s(W-1)}d\mu`$ the success probability tends to zero as $`s\to\infty`$. Differentiating it and symmetrizing over $`x\gt y`$ singles out samples whose outcome changes on replacing $`y`$ by $`x`$. Their untilted probability is $`F(x)-F(y)=\beta(x^p-y^p)`$. Bounding the exponential on this event and integrating the derivative gives [the tilt inequality, §2](zh/proofs/power_low.md),

```math
 \frac{\mathcal L}{V}\le k\eta\int_0^\infty
 M_s^{-k}\left(1-\frac{R_s}{VM_s}\right)\,ds .
```

It is sharp for the one-hit law. For an additional maximizer the moment comparisons give $`0\lt V\lt V_*`$. The [negative tilt estimates, §§3–8, equations (11), (14) and (16)](zh/proofs/power_low.md), bound the integral using the variance deficit and exclude (7) for $`k\ge6,\ p\ge2`$ and for $`k=3,4,5,\ p\ge4`$. For $`k=3,4,5,\ 2\le p\le4`$ the [supplement, §§2–5](zh/proofs/power_high.md), moves the expansion points with the bound on $`A`$ and verifies the remaining inequalities by interval arithmetic. These exclusions apply at the maximizing exponent chosen above. Together they rule out any failure on the entire interval, proving Theorem 2. The linked proofs contain the rational and interval checks used in these comparisons.

## 6. A strictly convex cost that requires three values

The last derivative test in §3 is specific to powers. Replace $`W^p`$ by $`\Phi(W)`$ with $`\Phi(0)=\Phi'(0)=0`$, $`\Phi(1)=1`$, $`\Phi`$ continuously differentiable on $`[0,\infty)`$ and twice continuously differentiable with positive second derivative on $`(0,\infty)`$. Define $`b_\Phi`$ by the same minimum as $`b`$, using $`\Phi`$ in place of the power, and put $`x_v=b_\Phi^{-1}(v)`$ on $`[0,1/2]`$. The label argument through the two endpoints in $`a`$ still works. The [general cost formula, §8](zh/proofs/power_pair.md), is

```math
 M_\Phi(v)=v^2\max\left\{1,\
   \max_{x_v\le x\le1/2}\frac{2x-x^2}{b_\Phi(x)^2}\right\}.
```

Every optimizer is a clique or uses a minimizing pair for $`b_\Phi(x)`$ with probability $`v/b_\Phi(x)`$ and zero otherwise. Take

```math
 \Phi(w)=\frac{w^2+(25w/41)^{300}}{1+(25/41)^{300}},
 \qquad v=\frac1{10}.
```

With probability $`3/10`$ use the pair $`2/5,8/5`$ with conditional high probability $`1/16`$. Otherwise take zero. The conditional second moment is $`0.31`$ and $`(40/41)^{300}\lt0.001`$, so the cost is below budget. The success probability is

```math
 \left(\frac3{10}\right)^2\frac{31}{256}
 =\frac{279}{25600}\gt\frac1{100}.
```

A two-point law requiring two high draws has success probability at most $`1/100`$, since the high value costs at least one. If a mixed pair succeeds, the lower value must be below $`0.32`$ by the budget, so the higher value exceeds $`1.68`$. Its cost exceeds $`100`$ since $`(42/41)^{300}\gt128`$. Its probability is below $`0.001`$ and the success probability below $`0.002`$. Thus **every** optimizer requires exactly three values. The displayed feasible law suffices for the strict comparison, independently of which pair maximizes the general formula.

## 7. The remaining question

For $`k\ge3`$ and the part of $`1\lt p\lt2`$ outside the two uniform neighborhoods, the issue is the unrestricted maximum at $`v_*(k,p)`$. Some budgets already follow from [propagation in the exponent, §11.3](zh/proofs/power_tail.md). For instance, let $`r_2`$ be the high probability at the quadratic crossing. The one-hit law is uniquely optimal for $`0\lt v\le V_{k,1}(r_2)`$, with (4) evaluated at the current exponent.

At the crossing any counterexample must use more than two support points. Moreover [the reduction in §9.2](zh/proofs/power_near_one.md) shows that a failure anywhere in this interval would give an additional maximizer satisfying (7) at some interior exponent. In [§3 of the tilt proof](zh/proofs/power_low.md), the ratio of the second derivatives of $`e^{-s(w-\ell)}`$ and $`w^p`$ in the variable $`w^q`$ is proportional to $`e^{-s(w-\ell)}w^{-q}(q-1+sw)`$. The term $`q-1`$ changes sign below two, so the same monotonicity argument no longer applies. Excluding such a maximizer in that range, or exhibiting one, remains open in these proofs.
