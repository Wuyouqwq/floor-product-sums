# Almost all finite repetitions come from two targets with the same deficit

Fix a positive integer $M$. In unrestricted dimension write $g(M)$ for the least sum of the coordinates of a nonnegative vector satisfying $\sum_{i\lt j}\lfloor x_ix_j\rfloor\ge M$. Let $N(M)$ count vectors attaining that sum with equality in the product constraint, up to permutation and zeros. For each positive integer $r$ write
```math
\mu(r)=\#\{M\ge1:N(M)=r\}.
```

The count 97 occurs at 1,859 and 1,984. The two minimum sums are 62 and 64. Subtract each target from the triangular number corresponding to its minimum sum. **Both differences are 32.** The same pattern accounts for almost every positive count occurring more than once but only finitely often.

To see why this is surprising, take 99,723. It occurs only at 23,286 and 32,230. The corresponding deficits are 150 and 155. Even [three different deficits](two-square-roots-and-five-triples.md) can give one count. We will estimate all these exceptions together.

## 1. Statements

Let $P(h)$ count partitions into $1,3,6,10,\ldots$, with $P(0)=1$. A **standard pair** at $h\ge7$ consists of the two targets
```math
M_z(h)=\binom{2h+z}{2}-h,\qquad z=0,-2,
\qquad g(M_z(h))=2h+z .
```
Both minimum-sum conditions are part of the definition. Both counts are $P(h)+5$.

Put
```math
C=3\left(\frac{\sqrt\pi\,\zeta(3/2)}4\right)^{2/3},
\qquad T=(\log Y/C)^3,\qquad
\rho=(\sqrt2-1)(4-2\sqrt3).
```

**Theorem 1. Sampling counts.** There is an absolute $\sigma>0$ such that
```math
\boxed{\begin{aligned}
\#\{1\le r\le Y:\mu(r)=2\}
   &=\frac{\rho}2 T+O(T^{1-\sigma}),\\[0pt]
\#\{1\le r\le Y:3\le\mu(r)\lt\infty\}
   &=O(T^{1-\sigma}),\\[0pt]
\#\{1\le r\le Y:\mu(r)\ge2\}
   &=(3+\rho/2)T+O(T^{1-\sigma}).
\end{aligned}} \tag{1}
```
In the first line, only $O(T^{1-\sigma})$ counts have two targets that are not a standard pair. In particular, if we sample only the counts with $2\le\mu(r)\lt\infty$, the proportion explained by one standard pair and nothing else tends to 1. If we include counts occurring infinitely often, the limiting fraction explained by just a pair is $\rho/(6+\rho)\approx0.03568$.

**Theorem 2. Sampling targets.** With a possibly smaller $\sigma>0$,
```math
\boxed{\#\{M\le X:2\le\mu(N(M))\lt\infty\}
  =\rho\sqrt{2X}+O(X^{1/2-\sigma}).} \tag{2}
```
Here the multiplicity always refers to **all** positive targets. We set $\mu(0)=\infty$, since there are infinitely many targets with [no exact optimizer](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md). The same leading term holds if we require multiplicity exactly two. In particular, the middle row of the [two sampling schemes](sparsity-of-attainable-counts.md) has a limiting proportion of zero but grows like $0.313922\ldots\sqrt X$ in absolute number.

**Theorem 3. A window around almost every triangular partition number.** There exists $\sigma>0$ such that, apart from $O(H^{1/3-\sigma})$ exceptional $h$ among $1\le h\le H$, the following formula holds simultaneously for every integer $a$ with $`0\lt|a|\le P(h)\exp(-(\log h)^2)`$,
```math
\mu(P(h)+a)=
\#\left\{L\ge-1:
\begin{array}{l}
 Q(L)=a,\quad k=2h-L\ge12,\\[0pt]
 M=\binom k2-h\ge1,\quad g(M)=k
\end{array}\right\}. \tag{3}
```
Here $Q$ is defined below. We exclude the finitely many indices where the window can contain a nonpositive count. This sharpens the [earlier simultaneous exclusion estimate](counts-that-occur-twice.md). In particular only $O(H^{1/3-\sigma})$ indices can have $\mu(P(h)+5)\ge3$, including infinite multiplicities.

The constants in these statements are asymptotic. The results leave open whether a finite multiplicity can exceed three or whether [every triple uses correction 5](two-square-roots-and-five-triples.md).

## 2. Which equalities must be counted?

The [inverse theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) and the [reduction for finite multiplicities](upper-bounds-on-finite-multiplicities.md) give three sources for all sufficiently large positive counts.

1. Each value in 24 stable columns occurs infinitely often. These include $P(h)$.
2. On an integer plateau with $k=g(M)\ge12$ write $h=\binom{k}{2}-M$ and $L=2h-k$. The count is $P(h)+Q(L)$. The correction $Q$ equals the number of solutions involving half-integers minus the number of triangular partitions excluded by the sum bound. It vanishes for $L\lt-1$. The remaining pairs have $-1\le L\le h-2$. Each pair specifies at most one target.
3. On the lattice with denominator $\sqrt2$ one extra column has values $A_{2,0}(h)+2$ for even $h\ge6$, where $A_{2,0}$ is the stable count with even numerator. There is [at most one target](two-extra-optimizers.md) for each such value, by strict increase on the even subsequence and the requirement that the numerator be $2h+8$.

In the second source the [only equal corrections at different indices](../02-counts-on-a-plateau/the-only-repeated-correction.md) are $Q(0)=Q(2)=5$. Thus two integer targets with the same $h$ form a standard pair. We must estimate coincidences at **different** deficits, and then compare with the other two sources.

In all three sources a count at most $Y$ has column indices $O(T)$, by the [logarithmic expansions](sparsity-of-attainable-counts.md). In the second source this applies to $h,L$ when $L\ge-1$. The stable columns can give arbitrarily large targets at one fixed index.

## 3. Different deficits give fewer than order T coincidences

**Lemma.** Among $0\le h,h'\le T$ and $-1\le l,l'\le T$, there are $O(T^{1-\sigma})$ solutions of
```math
P(h)-P(h')=Q(l)-Q(l'),\qquad h>h',\qquad P(h)>P(h'). \tag{4}
```
The strict inequality in $P$ avoids its initial repeated values. For actual pairs with $L\le h-2$ these affect only boundedly many targets.

**Proof.** Write $`n=2h,\ m=4l`$ and work on $H\le n\lt2H$. From the expansions, for $Z=P,Q$ at a sufficiently large index $a$,
```math
Z(a)-Z(a-1)\asymp a^{-2/3}Z(a).
```
Both columns are eventually strictly increasing. Thus the difference on the left is at least a constant times $P(h)H^{-2/3}$. The right must tend to infinity, so $l$ is large and $l>l'$. Its difference is at least a constant times $Q(l)l^{-2/3}$. Comparing logarithms gives $m\sim n$, since the two leading terms are $Cn^{1/3}$ and $Cm^{1/3}$. If $h$ is bounded, a positive fixed difference on the right has only finitely many representations by the same spacing estimate.

Set $S=H^{2/3}$ and take $K$ sufficiently large and fixed. Call a shift $u=2(h-h')$ or $v=4(l-l')$ short if it is at most $KS\log H$. For every longer shift the lower term is at most $H^{-2000}$ times the upper one. This follows by summing the logarithmic step lower bound near the upper index, then using eventual monotonicity. Bounded early indices also satisfy this estimate for large $H$.

We use the [integer-point estimates for differences](integer-points-near-partition-differences.md). For a short shift, take the smooth logarithmic expansions to sufficient fixed accuracy before taking the logarithm of a difference. This loses at most $O(H^{2/3})$ in the error, by the lower bounds just proved. Hence the error can be made $O(H^{-B-1})$ with the fixed $B$ of that proposition. For a long shift we use the upper term alone and need only accuracy $H^{-900}$.

**Both shifts short.** Fix $u$. Estimate (3) of the integer-point article leaves $O(H^{1/3-\eta})$ triples $(n,v,m)$. There are $O(S\log H)$ choices of $u$. The total is $O(H^{1-\eta}\log H)$.

**One shift short.** Fix it and apply estimate (2) of that article, using zero shift on the other side. There are $O(H^\gamma)$ choices of $(n,m)$ with $\gamma=505/4041\lt1/6$. The missing lower term is then determined and has boundedly many indices. This costs $O(H^{2/3+\gamma}\log H)$.

**Both shifts long.** The same comparison with both shifts zero gives $O(H^\gamma)$ choices of the upper pair. For each, the lower terms have a prescribed signed difference
```math
P(h')-Q(l')=\Delta=P(h)-Q(l).
```
Put $Z=\max(P(h'),Q(l'))$. If $`Z\ge H^{1500}|\Delta|`$, both lower terms have logarithms within $O(H^{-1500})$, including when $\Delta=0$. Applying the zero-shift comparison on dyadic scales up to $O(H)$ gives $O(H^\gamma)$ lower pairs. Indeed on a lower scale $G$ the error is smaller than $G^{-900}$ for large $G$, after approximating the two logarithms to sufficient accuracy. Bounded values add $O(1)$ pairs.

Otherwise $`|\Delta|\le Z\lt H^{1500}|\Delta|`$. The larger term lies in a logarithmic interval of length $1500\log H$. Up to index $O(H)$ the logarithmic steps in either column are bounded below by a constant times $H^{-2/3}$ beyond finitely many exceptions. Hence there are $O(H^{2/3}\log H)$ choices for the larger term. Its partner then has boundedly many choices. Both long shifts together cost $O(H^{2\gamma}+H^{2/3+\gamma}\log H)$.

All three bounds save a fixed power of $H$. Summing over the dyadic intervals, decreasing the saving to absorb logarithms, proves (4). We did not impose either minimum-sum test.

## 4. Excluding other sources near P

We prove Theorem 3. Fix $H\le 2h\lt2H$ and allow all the offsets $a$ in (3). Their size relative to $P(h)$ is smaller than $H^{-D}$ for every fixed $D$ once $H$ is large. The proof of [the earlier exclusion estimate](counts-that-occur-twice.md) reduces the possibilities as follows.

A different $P(h')$ alone is excluded by the step size and $a\ne0$. A noninteger source has a column logarithm within $O_D(H^{-D})$ of $\log P(h)$, since its possible additive correction is bounded. The zero-shift comparison of Section 3 leaves $O(H^\gamma)$ indices in total.

For an integer plateau with another deficit $h'$ we must have $h'\lt h$ and
```math
Q(l)=P(h)-P(h')+a,\qquad 4l\sim2h .
```
The estimate $4l\sim2h$ follows from the step lower bound just as in Section 3. For a long shift $2(h-h')$ the zero-shift comparison costs $O(H^\gamma)$ **upper** indices. No count of the smaller indices is needed here.

For a short shift use estimate (3) of [the integer-point article](integer-points-near-partition-differences.md) in the opposite order. Fix the shift on type 4 at zero and let the shift on type 1 vary. The relative error after subtraction remains smaller than any fixed power of $H^{-1}$. We obtain $O(H^{1/3-\eta})$ possible triples $(4l,2(h-h'),2h)$. To use $4l$ as the first argument, split its range into a bounded number of dyadic intervals, enlarging the fixed $K$ if necessary.

All these estimates already allow every $a$ in the window. Summation gives (3), with a possibly smaller positive saving. In particular the exceptional indices have the claimed bound also for each of the fixed offsets considered in the [gap theorems](gaps-after-triangular-partition-counts.md).

## 5. Counting repetitions and targets

For integer sources up to $Y$, the lemma bounds all coincidences between different deficits by $O(T^{1-\sigma})$. If an occurrence comes from the extra $\sqrt2$ column and another from an integer plateau, then
```math
A_{2,0}(h)+2=P(s)+Q(L).
```
The [simultaneous exclusion estimate for five denominators](two-extra-optimizers.md) gives $O_\epsilon(T^{8/9+\epsilon})$ possible extra-column indices, since the constant 2 is inside its window for all large indices. Two different occurrences cannot both come from the extra column. A value in a stable column has infinite multiplicity. Consequently, among counts of finite multiplicity at least two, all but $O(T^{1-\sigma})$ have just one standard pair, after decreasing $\sigma$ if necessary.

The [density of standard pairs](counts-that-occur-twice.md) is $\rho$. More precisely, the number among $1\le h\le H$ for which the two targets give exactly two occurrences is $\rho H+O_\epsilon(H^{7/9+\epsilon})$. Equivalently one can now use (3) together with [the rotation description](a-gap-of-eight.md). The cutoff $P(h)+5\le Y$ is $2h\le T+O(T^{2/3}\log T)$ by the expansion for type 1. Since distinct large $h$ give distinct $P(h)$, the first two lines of (1) follow. The [stable columns](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts) give $3T+O(T^{8/9})$ distinct counts of infinite multiplicity, proving the third line.

**Counting the affected targets.** Up to target $X$ we have $\log N(M)=O(X^{1/6})$ whenever $N(M)>0$, so the relevant range of indices is $O(\sqrt X)$. The [pointwise bound on finite multiplicity](upper-bounds-on-finite-multiplicities.md) is $O_\epsilon((\log(2r))^\epsilon)$ for every fixed $\epsilon>0$. Thus the nonstandard finite repetitions account for $O(X^{1/2-\sigma})$ targets, shrinking $\sigma$ once more. For standard pairs both targets are $2h^2+O(h)$. Except for $O(1)$ boundary indices, each pair contributes two targets precisely for $h\le\sqrt{X/2}$. This gives $2\rho\sqrt{X/2}$ as the main term in (2).

**A consequence for the total number of distinct counts.** Among the actual integer pairs $(h,L)$ with $L\ge-1$ and count at most $Y$, deleting $O(T)$ pairs suffices to leave counts that occur nowhere else. Indeed (4) requires only $O(T^{1-\sigma})$ deletions, and equalities at fixed $h$ cost at most $O(T)$ more. Now all remaining values are distinct. Each deleted pair, stable value or extra-column value can remove at most one of these remaining pairs, and together they have only $O(T)$ distinct values. This justifies retaining the [curved cutoff correction](gaps-and-the-curved-cutoff.md) of order $T^{4/3}$.

Finally, applying the same argument with index cutoff $O(\sqrt X)$ to [Part I, Section 5 of the sampling proof](sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes) improves the errors in the proportions of single and infinite multiplicity to $O_\epsilon(X^{-1/2+\epsilon})$. The middle proportion is given more precisely by (2).
