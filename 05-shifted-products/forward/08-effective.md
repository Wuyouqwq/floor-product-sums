# VIII. An explicit uniform threshold for the joint rule

**Theorem.** In [Part II](02-transition.md), Section 1 one can take
```math
\boxed{k_*=10^{100}.}
```
For an enlarged rule, [Section 5 below](#5-a-smaller-cutoff-for-the-evaluator) gives the smaller threshold $10^{12}$. Both are sufficient bounds. No claim of sharpness is made. Neither the tail classification nor the results on the last exception use this threshold. The proof uses the [finite concentration lemma](../inverse/scaling/finite-concentration.md) and the [integer case](../inverse/maxgain/integer-catalogue.md) in the inverse proofs, together with the ordinary-floor local results cited in Part II. The main point below is to replace a limiting equality argument by a projection that preserves every integer edge demand.

## 1. The two finite inputs

[Part IV](04-last.md) covers $ck\ge\Lambda=6-2\sqrt2$, so assume $`ck<\Lambda`$. Choose a minimum-mass maximizer, omit zeros, and use the tight-edge multipliers of the concentration lemma. They exist by strict feasibility in logarithmic coordinates for the finite graph of its positive edge demands. The comparisons needed there follow from Part II, (6).

Use $\epsilon=10^{-17}$ in the finite concentration theorem. In its integer alternative, $k^{-2/3}\le10^{-8}/\sqrt k$ and the outside mass is at most $10^{-15}k$. Hence the proposition on the integer case applies, including its hypothesis $`ck<24/7`$. Its comparisons in the mixed case use [Part I](01-stable.md) at zero shift, and its row at 2 is exactly Part II, Section 1.3.

In the other alternative $`d\in\{2,3,5,6,7\}`$, $`ck<4`$, $`\delta<5/k`$, $`z=\sqrt{a_d}<3`$. In the notation of Part II, Section 3,
```math
m\gt 0.37k,\quad V\le5\cdot10^{-15}k,\quad S\le3V,\quad
E\le(3k+1)/(2m)\lt 5.
```
All copies of $z$ have been removed from the tail. Directly from the budget and the pair bound,
```math
\frac{a_d}{d}(P-\theta)+E\le\frac{d-1}{d}\delta S,
\qquad B\le H_d(P)+\frac{2SE+E^2+dS}{2d}\le H_d(P)+6(S+2).
\tag{1}
```
Thus $P\le p+1$. If $`P<p`$, the reference $H_d(p)$ gains at least $m$ above $H_d(P)$, contradicting (1).

For the listed constructions we may freely use the scores in Part II. To make the small-shift check explicit, the low-label integer products use its exact identity for $`a_ba_j-a_da_{bj/d}`$. Other tight demands in $A,M,X$ follow from $h(1/h)=1$, $`z_e^2=a_e`$, $`z_5(a_2/z_5)=a_2`$ and the five tight edges of $X$. Main labels at their lower threshold are exact. All comparisons strict at zero shift have margin at least $10^{-3}$ by substitution. On $0\le\delta\le10^{-8}$ all these product differences and all prices $\pi_d$ have absolute derivative below $10^5$ by the product rule, using $1\le z_i\le3$, $`|z_i'|\le3`$, and at most nine entries in a price. This also gives $`|\pi_d(\delta)-\pi_d(0)|\le10^5\delta`$.

## 2. The extra numerator

If $P=p+1$, (1) gives $`E\le\delta S<10^{-12}`$. Use $N$ for the number of low labels $1,\ldots,d-1$. By Part II, (17), $W\le(d-1)N$ and the sum of labels above $d$ is at most $(d+1)(d-1)N$. Each equal-label pair in any low class has loss at least $1/10$, since $b^2/d$ is nonintegral and the actual product differs from it by less than $10^{-9}$. The total defect is at most $3k+1$, so each multiplicity is at most $7\sqrt k$, and $N\le42\sqrt k$.

The remaining entries of label $d$ are strictly above $z$. They have no tight edge to each other or the main copies since $`e_i<1/4`$, so their mass is at most that of the other tail entries. Thus $S\le108N+E\le110N$. The excess above the integer-label comparison in Part II, Section 4 is at most
```math
SE+E^2/2\le2\delta S^2\lt 10^9.
```
The comparison using $n$ labels 1 is feasible since $`n\le N+d<P`$. After residue reduction, (18) there gives $M^2-2dM\le n^2-dn+2d\cdot10^9$, so $M\le n+2\cdot10^5$. The new weight $w$ satisfies $`w-W<(d-1)(d+2\cdot10^5)<2\cdot10^6`$. Each original label above $d$ increased the weight by at least $b-d$, so every label is below $3\cdot10^6$. It follows that
```math
(b_i+e_i)(b_j+e_j)-b_i b_j\lt 1
```
on every pair. This removes the entire comparison error and proves the extra-numerator rule.

## 3. An absolute bound on the ordinary tail

Suppose $P=p$. Now $`E\le v+5(S+1)/k<1+10^{-12}`$. Since $B\ge H_d(P)$, Part II, (15) gives
```math
\sum b_i^2+2dL\le10S+2.
```
We claim $`S<10^{10}`$. Otherwise the entries of label $d$ with $e_i\le1/4$ have at most half the tail mass by the same tight-edge argument. At most four more have that label. The label sum on this class is at most $S/2+30$, while labels at least 50 have sum at most $(10S+2)/50$. Thus some $1\le b\le49$, $b\ne d$, occurs at least $S/10^4$ times.

If $d\nmid b^2$, all but at most 200 of those errors are at most $1/(4b)$. Each pair among the remaining $r$ contributes at least $1/d$ to $L$. This contradicts $r(r-1)\le10S+2$. Otherwise $b=ld$, $l\ge2$, since $d$ is squarefree. Pick an entry with $e_i\le1.01\cdot10^4/S$ and replace it by $l$ main copies, strictly saving mass as in Part II. For the old row to be indispensable it needs $J=d\binom l2+1$ positive units above $l b_j$. Use at most $J$ partners providing them. Since $`b_j+e_j\le4\sqrt S`$, we obtain
```math
J\le lE+J\frac{1.01\cdot10^4\cdot4}{d\sqrt S}
\le lE+0.21J,
```
impossible since $J\ge3l/2$.

If $E\ge1$, (1) would give $1-v\le\delta(S+1)$ and hence $W\le8(S+1)$ for the next numerator. Fewer than $10^{11}$ labels 1 would then give at least $H_d(p+1)-10^{22}$, beating (1). Thus $`E<1`$. For $`d>2`$, compare (1) with the $d=2$ reference using (7) of the finite concentration proof. Its notation gives
```math
L_d-(6(S+2)+25)/k\le I\le L_2+1/k,\qquad b_d\ge b_2.
```
Here $`|p/\sqrt d-k|<4`$ suffices for the constant 25. Hence $v\le\sqrt{2d}-d/2+10^{-80}$ and $E$ lies strictly inside the four old cutoffs $19/20,2/3,7/15,1/4$.

## 4. Quantitative recovery of the old equality cases

Use the ordinary scaled tail $`t_i=zy_i=b_i+e_i`$, scoring $`\lfloor t_i t_j/d\rfloor`$. Its integer parts persist and its increment is at least the required $J=B-H_d(p)$, since $`H_d(p)-H_d(S)=d\binom m2+mS`$. The local results quoted in Part II apply. They include the enlarged checks in the positive-offset classification. Appending arbitrary copies of $d$ preserves the increment, so only the residue of $S$ matters for a lower bound.

Suppose $J$ needs positive price and $v$ is below its proposed price, using the price for 3 also for an even target 2 at $d=2$. For its old minimum offset $`E_0=\pi_d(0)`$ we have
```math
E_0\le E\le E_0+\tau,\qquad \tau=10^{-84}
```
by (1) and the derivative bound. We prove that the original labels and all required edge scores can be realized at the exact old offset.

**First merge, then reduce.** Merge pairs with product below $d$ in the ordinary scaled tail until none remain. The labels add, $E$ stays fixed, and the score cannot decrease. Apply the respective local deletions afterwards. Deletion never creates a new merge. The following checks show that one can move the merged vector coordinatewise by at most $10^{-39}$ to reach total offset $E_0$ while keeping its integer labels. In the checks with deletions the reduced vector already needs $E_0$, so the deleted errors total at most $\tau$. Set all these errors to zero.

* **The $M$ rows.** For $d=2$ the finite checks at $0.752,0.812,1$ and the hand calculation in the local proof leave the required three to six entries of class 3, with the specified optional low entry. For $d=5$ use the checks at $1/2$ and $2/3$ for the two $M$ prices. Put $r=\sqrt{10}$, and let $R$ be the sum of the $a$ high entries. Their pair products are at least 10, except for at most one missing edge when $a=6$. Thus $R\ge ar$, using a perfect matching avoiding that edge in the last case. The low entry when present costs at least 2 for $d=5$, and at least $4a/R$ for $d=2$. The derivative of $R+4a/R$ exceeds $1/2$ in this range. Consequently $R-ar\le2\tau$. The sum of the pair slacks $`t_i+t_j-2r`$ over the clique, or over the matching for six vertices, is at most $10\tau$. On each such pair $`(t_i-t_j)^2\le(2r+10\tau)^2-40`$. Every high entry is within $20\sqrt\tau$ of $r$, and the low entry within $3\tau$ of its old value.
* **The $X$ row.** The $d=3$ check at $19/20$ and its hand calculation give the four labels $1,2,2,4$. Write $q=(2,3,3,6)$. On the five tight edges of that proof $`s_i=t_i/q_i`$ satisfy $`s_i s_j\ge1/2`$. The weighted sum of $`(s_i+s_j)/2-1/\sqrt2`$ with weights $1,1,2,5,5$ equals $\sum t_i-7\sqrt2\le\tau$. Each slack is nonnegative, giving $`|t_i-q_i/\sqrt2|\le30\sqrt\tau`$ by squaring the sum on each edge.
* **The $A$ rows.** In each case we claim that a pair of classes $(l,d-1)$ has product at least $ld$, where $l=1$ or 2 and $E_0=l/(d-1)$. For $d=3$ the enlarged check in the endpoint classification has strict cutoff $1/2+1/10240$ and leaves $(1,2)$ or $(1,2,2)$. The large-entry exclusion still holds throughout the needed strip. In the notation of (1) of the local root-3 proof, a label $\ge6$ contributes less than $-11.99$ in brackets and all other large terms are negative. If $C\ge1$, use $`S_A+2CX<18-2C(0.95-E)<17.11`$ from its first check. If $C=0$, then $S_A=0$. Both cases give $`S_{\rm local}<6`$. The enlarged check therefore applies, and the required edge exists by merging.

  For $d=5$ use the enlarged checks at $22/84,43/84$. For target 1, merging forces the required edge in $`(1,4^{[a]})`$. For target 2 we need residues $0,2,3$ only. The patterns with three threes have different residues. In $`(2,4^{[a]})`$ at least one carry against a four is necessary by substitution. In $`(2,4^{[4]},7)`$, without that carry the score is at most $`44+5<52`$.

  For $d=6$ take $e=2/5+2\tau$ to ensure the strict hypothesis $`E<e`$. If the claimed carry is absent, the two applicable rows of the quadratic bound in the local proof give $`C_{\rm local}\le28+64\tau+(2/5+2\tau)^2<29`$. Indeed interpolate the affine endpoint $Q(2(e-u))$ between $e=2/5$ and $7/15$ for each multiplicity vector, using the table maxima at most 28 and $452/15$ (slope 32). Here $u$ denotes the carry cost in that proof. This contradicts the required nonzero-residue increment 2.

  On the claimed pair write $t_i=l+x$, $t_j=d-1+y$. Then
  $`\displaystyle (d-1)(x+y)-(d-1-l-x)y\ge l,\qquad x+y\le E_0+\tau.`$
  In all rows this implies $y\le5\tau$, $`|x-E_0|\le5\tau`$, and the remaining errors total at most $\tau$. Put the entire offset on the entry of class $l$.

**The projection preserves all demands.** Every projected value has the same integer label. The projected pair products have the form $(a+b\sqrt r)/D$ with integers $a,b$, $1\le D\le25$, $r=2$ or 10. They and their conjugates have absolute value below $4\cdot10^{20}$ since $`S<10^{10}`$. Thus a nonzero distance to an integer of that size is at least $`(625\cdot8\cdot10^{20})^{-1}>10^{-24}`$ by the quadratic norm. The changes in products are below $10^{-27}$. In particular each merged edge still meets its old integer demand after projection. The projected merged vector is now classified by the old equality cases. Apart from possible zeros and copies of $d$ it has precisely the indicated $A,M$ or $X$ form. In the $A$ rows with $l=2$ it has one merged low entry, since the projection concentrated the offset there.

**Undoing merges.** Every original vertex has a positive edge. A child with label zero is impossible, since its value would be at most $0.51$ by the merged error bound, and the largest merged value is below $3.2,4.3,5.1,6.1$ for $d=2,3,5,6$ respectively. Its products with all tail entries would be below $d$, and its score against every main copy would be zero. Thus each group consists of children with positive labels summing to its own. Within a group the original scores are zero by the merge rule. On each pair of groups, the sum of the original demands is at most the projected merged score by superadditivity of the ordinary floor. These comparisons must all be equalities, except for a possible one-point deficit at the even target 2 for $d=2$, by the old local maxima at $E_0$.

Children of a projected integer have errors below $10^{-39}$, so project them to their integer labels. For fractional parents the only cases to check are as follows.

* A class 1 cannot split. A class 3 at $d=2$ and a class 4 at $d=3$ cannot have a last merge, by the products of their positive integer parts.
* A class 2 in $X$ split into two ones would have both children below $1.13$ and lose its point against the class 1. A class 3 in $M$ at $d=5$ split into positive labels would have at least one child of class 1 scoring zero against another high group, and at most a single class 2 child, scoring at most one. This loses a point.
* For $A$ a split low of class 2 must have two children of class 1. Both must score one against each high group, since neither can score two. Thus each is at least $d/(d-1+10^{-39})$. Their sum differs from $2d/(d-1)$ by at most $10^{-39}$, so both are within $10^{-38}$ of $d/(d-1)$.

Project unsplit fractional parents to their prescribed values and use the indicated equal halves for a split low. We now have a projection of the **original** scaled tail at offset $E_0$ with the same labels and coordinate errors at most $10^{-38}$. The norm estimate again preserves every original integer edge demand. This proves the desired quantitative replacement for passage to a limiting tail.

Apply the old equality classifications to this projection, allowing a single missing point among the six high entries in the stated exception. The exact product and price inequalities for $A,M,X$ in Part II, Section 3 now apply to the actual demands. For $A$ the function $ax+l/x$ increases on $`x\ge a_{d-1}/z_d`$ by $`a(a_{d-1}/z_d)^2>l`$. For $X$ the three distinct weights there are positive already at zero shift with margin above $0.1$ and remain positive by the same derivative bounds as before. Thus $v$ must meet the proposed price, a contradiction. This completes the finite proof.

## 5. A smaller cutoff for the evaluator

The [evaluator](shifted.py) also implements a slightly enlarged version of the list. Allow each fixed tail of Part II to choose its own largest affordable number of copies of $z_d$, in addition to the prescribed tests. The **enlarged rule is exact for $k\ge10^{12}$**. This statement uses two independent quantitative lemmas in the same run directory. Here is the precise reduction, separating these inputs from the proof above.

Use the stable candidate alone when $ck\ge6-2\sqrt2$, by Part IV. Otherwise $`0<ck<24/7`$. By the [first exact block](../inverse/maxgain/first-anchor.md) a least-mass maximizer has an exact $z_d$ block of mass at least $k/10$ for $d=2,3,5,6,7$, or its value is already attainable by the stable term or the four fixed $d=4$ tails. In the block case the [mixed rescaling lemma](../inverse/maxgain/mixed-rescaling.md) places the value in the [bounded catalogue](../inverse/stability/uniform-catalogue.md). Those results use the ordinary local classifications listed there. The catalogue contains the following terms.

* The stable term is included.
* The 24 alternatives of Part II, Section 1.1, and the four tails $z_4$ can accompany in Section 1.3 are precisely the 28 fixed tails of the catalogue. Adding copies never reduces any score. For $d=4$ the low count is 1 for even high count and 2 for odd high count. The catalogue and the evaluator thus agree on this enlarged set.
* The 38 integer profiles, each at the ordinary and next numerators, are covered as follows. Put $p=\lfloor dT/z_d\rfloor$, with $T=k+u$. At $P=p+1$ every profile is one of the integer lists in Part II, (2). Its cost is exactly the constraint there. Section 4 of that part computes the maximum over these lists, including the restriction on available main entries. The proof of this discrete calculation needs no lower bound on $k$. At $P=p$ let $S$ be the sum of the non-unit digits in a profile, and $l$ the number of unit digits. The least residue $l\equiv p-S\pmod d$ is affordable. Increasing $l$ by $d$, removing one main entry, changes the score by $-(S+l)$. Thus the least residue suffices. The excess over $H_d(p)$ is unchanged by $p\mapsto p+d$, since both scores increase by $p$. The evaluator's check of all 236 profile and residue pairs at $p=100d+j$ therefore proves that the basic ordinary bonuses from Part II cover their scores. The bonus witnesses fit for these large $p$. Equivalently one may compare the [integer menu](../inverse/cert/integer-menu.md) at the two numerators.

Every computed value is the actual score of a feasible list. This proves equality, even when the enlarged list contains additional tied witnesses. For $k\ge10^{100}$ the unmodified rule already suffices by the preceding sections.

## 6. What the same list certifies in finite rows

For $`12\le k<10^{12}`$ and $`0<c<1/8`$ we can also use the [two-index lemma](../inverse/sharp/one-table.md), Section 2. Its conclusion for integer profiles is unconditional. It suffices to test $p,p+1$ at each $d$ for any such list beating $C(k)$. Pair scores on the label set $1,\ldots,d$ are exactly $\lfloor ij/d\rfloor$, by
```math
(1-c)a_i a_j/a_d+c
=ij/d+c(d-i)(d-j)/(d(d-c)),\qquad 0\le c(d-i)(d-j)/(d-c)\lt 1 .
```
The discrete proof at $P=p+1$ still applies. At $P=p$, every feasible profile has the least-residue bound just checked, and each basic witness fits since $p\ge\lfloor 12d\sqrt{7/(8d-1)}\rfloor$ and the largest required label sum is 14. The [fixed-index reduction](../inverse/stability/uniform-catalogue.md#6-the-integer-profiles-and-their-pruning) covers all partitions. Thus the evaluator attains at least the maximum of all the integer lists and all 28 padded tails, in addition to the four stable witnesses, the baseline and the exceptional continuation at 213. This conclusion alone does not classify the optimum among arbitrary real lists.

The following optional tests in this range certify further answers. Write $B$ for the best value found and $M=B+1$. Only exclusion of the next target is needed.

1. When $10^{42}c(k+2)^8\le1$, use the [uniform continuation](../inverse/closure.md), equation (1) and its proof. All required lists for these rows are already included by the preceding paragraph. The five early exceptions have $`k<12`$. In particular the evaluator now works at **every budget** for $`0<c\le10^{-140}`$.
2. If $M=213$ or $381$ and $c\le1/1000$, compare with the [minimum for that target](../inverse/tailopt/small-shift-continuation.md). The respective lists have multiplicities $(7,4,1)$ in the three-group construction and $(15,3,1)$ at $`z_2,z_5,a_2/z_5`$. Both are covered, the latter by padding. Failure to reach $M$ certifies $B$.
3. The [finite lattice test](../inverse/stability/finite-reduction.md), Sections 1 and 4, can certify that $M$ has an integer-label minimizer or costs $k+1$. We use only its direct test without deleting groups. With $p_d$ least such that $`H_d(p_d)\ge M`$, put $`Y=\min(k+1,\min_d p_d z_d/d)`$, $D=Y^2-2M$. Require $k\ge50$, $M\ge C(k)+3$, $cY\le1/4$, $`D+15.1<\sqrt8\,Y`$, and $`M-H_d(p_d-1)>3`$ in every row. If $`cY>1/100`$, also require for each $`p_d\le\sqrt d\,Y`$
   $`\displaystyle aK_d dD\le1.9(1-aL_d),\quad a=(d-1)c/(d(1-c)),\quad K_d^2=\sum_{i=1}^{d-1}\frac{i^2}{i^2\bmod d},\quad L_d=1+2d(d-1).`$
   These comparisons involve rational squares only.

A program that merely attained $B$ cannot treat the candidate formula as proved. The optional independent tests also use inequalities from Parts XIII and XIV. Section 8 below gives full coverage by a different argument. The [finite demand-graph method](../inverse/finite-method.md) gives a general finite decision procedure, potentially much larger.

## 7. Subsequent improvements to the finite ranges

A second proof in the same run, [Seven prices suffice above 499,500 points](../inverse/thousand.md), now gives the classification for $k\ge1000$. Its proof establishes the reduction to the same padded tails and integer partitions. The comparison in Sections 5 and 6 therefore applies without changing a single candidate on these rows. The same argument uses [the proved ranges of the candidate rule](../inverse/sharp/one-table.md) for $`1/20\le c<1/8`$ and $k\ge12$. These are additional computer-assisted inputs. Only coverage by at least one minimizer is needed here.

In particular the uniform small-shift conclusion strengthens to $`0<c\le10^{-67}`$, since $`10^{42}(1001)^8\,10^{-67}<1`$ for the remaining rows. [Parts XVII](17-rounding.md) and [XVIII](18-fourth.md) give further independent upper bounds. The second of these parts also yields the three slopes in the [limiting two-pair boundary](18-sharp.md) up to an explicit $18/k$ error.

## 8. Every row, including the finite transition

**Value theorem.** With the small lists in the [evaluator](shifted.py) for $k\le11$, the enlarged forward rule gives $\widehat F_c(k+u)$ for every $`0<c<1,\ k\ge0,\ 0\le u<1`$. In particular a query does not require a search over target scores. The implementation also treats $c=0$ by the separate ordinary theorem.

This conclusion uses the computer-assisted [all-target theorem in the companion directory](../inverse/all-targets.md). We give the precise correspondence because the minimum for a target can overshoot that target. On rows through eleven the small tables and integer endpoints are covered by the [finite-row proof](14-small.md) and the tables linked in Section 3 of the all-target theorem. A list first attaining its score at the next integer budget can be replaced by the next row of ones. For $c\ge1/8$ and $k\ge12$ the [moderate-shift comparison](14-small.md) leaves the first stable price and the listed reciprocal pairs in rows $12,13,15,16,18,20$. They are included explicitly.

Consider $`k\ge12,\ 0<c<1/8`$. We can assume the answer $B$ exceeds $C(k)$, which is attained by $k$ ones. The elementary diagonal bound gives $B\le C(k+1)$. Set the inverse target to $B$. Its minimum normalized mass is at most $k+u$. The all-target theorem supplies at least one of the following affordable lists.

* Label 1 is the baseline at the next integer or one of the four stable witnesses. Label 4 has exactly the two counts used in Part II, Section 1.3, once the row parity is fixed.
* The nonintegral tails $`A_s,B_s,D_s,E_{s,v},G`$ are respectively the second-root mixed tails, the single reciprocal tails, the double reciprocal tails, the fifth-root mixed tails and $X$ of Part II. Maximal padding at the same root preserves all old pairs.
* An integer test, including the substitutions at $67,93,213,1894,1895$, is covered by Sections 5 and 6. These tests may need the next numerator. For example at $c=3/500$ the list with 38 copies of $z_2$ and 13 of $1/z_2$ has squared mass $1966656409/495509$. The score goes from 1893 to 1900 at this price. Looking only for exact hits of 1894 or 1895 would lose the jump.
* The special list at 213 has $k=21$ and is included directly.

Thus the implementation attains at least $B$. All proposed lists are tested against the actual budget and priced again pair by pair, so the reverse bound is automatic. This argument needs one witness. Other optimizers on a plateau need not have this form, and the statement about all minimizers in the inverse theorem concerns a different question.

The proof above is independent of the arithmetic cross-checks. The [forward and inverse checks](crosscheck.py) compare 28 fixed tails on 448 budgets, 60,143 integer-profile budgets and 1,218 inverse thresholds on both sides. The two tiny standalone ordinary bonuses that require more labels than fit at $(d,P)=(6,6),(7,7)$ are outside the integer-profile reduction in Section 6. Their attainable one point is already supplied by two ones. The [evaluator](shifted.py) retains the earlier analytic tests as `independent_bounds` for comparisons without this final theorem.
